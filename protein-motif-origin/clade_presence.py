"""Clade presence test: which clades of the time tree carry a site in more species than chance predicts?

Reads the scanner's outputs (per_sequence.tsv, manifest.json); nothing is rescanned.

species_table(chance='decoy') also carries one yes/no column per scanner decoy (dec__<word>:
p_S_decoy_<word> < threshold, any paralog), and merge_strains keeps them (any member). They are read
only by target_clade_screen.py's decoy check; every other result is unchanged.

Pipeline used by run_clade_nodes.py
    species_table    One row per (gene, species). A species has a site if its per-sequence statistic
                     passes the threshold (as run: p_S < 0.05, chance rate c = 0.05). Paralogs are
                     merged: the best copy is kept, with one chance rate per species.
    merge_strains    Tips that split less than cutoff_myr ago (default 2 Myr) become one unit per gene,
                     present if any member is present.
    node_tests       Every internal node is a candidate clade, restricted to the species in the gene's
                     file (identical sets tested once, at the youngest node). Species that split less
                     than tau Myr ago share one vote. With vote_scoring='any' a vote has a site if any
                     member does, and its chance rate is the members' mean.
                         u_v = (x_v - c_v) / sqrt(c_v (1 - c_v)),   Z = sum_v u_v / sqrt(V)
                         p_subgroup = exact P(Z >= observed), votes independent
                                      (conservative grid fallback for very many combinations)
                         p_indep    = the same with every unit as its own vote (optimistic bound)
                     Testable with >= min_votes votes. Single-step BH per tau gives q_subgroup,
                     significant, is_peak and oldest_enriched (reference columns).
    collapse_chains  Nested clades that add few votes (rule 'adds2': <= 2) form one chain, tested once
                     through its oldest clade.
    two_step_q       Per tau: Simes p per gene over its chains, BH across genes, then adaptive BH within
                     the selected genes at alpha*R/G -> q_two_step, significant_two_step (final call).
    oldest_enriched  Significant chains not contained in another significant chain of the same gene/tau.

clade_tests (fixed-cut groups with crown age <= T and subgroups at T_sub) is the earlier version of the
test, kept for reference; run_clade_nodes.py does not use it.

Dependencies: numpy, pandas, scipy, biopython (Bio.Phylo).
"""
import itertools
import json

import numpy as np
import pandas as pd
from Bio import Phylo

TREE_UNIT_MYR = 100.0          # newick branch lengths are in units of 100 Myr


# ----------------------------------------------------------------------------- inputs

def _site_kmers(manifest_path, score_cut):
    """All L-mers whose both-strand score is >= score_cut, plus the manifest background."""
    with open(manifest_path) as fh:
        man = json.load(fh)
    probs = np.array(man["motif_smoothed"], dtype=float)
    if probs.ndim == 2 and probs.shape[0] == 4 and probs.shape[1] != 4:
        probs = probs.T                                   # -> L x 4
    bg = np.array([man["background"][b] for b in "ACGT"])
    lo = np.log2(probs / bg)
    L = lo.shape[0]
    idx = np.array(list(itertools.product(range(4), repeat=L)))
    fwd = lo[np.arange(L), idx].sum(1)
    rc = lo[::-1][:, [3, 2, 1, 0]]
    rev = rc[np.arange(L), idx].sum(1)
    s = np.maximum(fwd, rev)
    return idx[s >= score_cut - 1e-9], bg, float(s.max())


def window_p_at_cut(manifest_path, score_cut):
    """Exact both-strand P(window score >= score_cut), independent-base (manifest) background."""
    kmers, bg, top = _site_kmers(manifest_path, score_cut)
    return float(np.prod(bg[kmers], axis=1).sum()), top


def _is_protein(manifest_path):
    with open(manifest_path) as fh:
        return json.load(fh).get("alphabet") == "protein"


def _protein_window_p(manifest_path, score_cut):
    """Protein manifests (protein_to_per_sequence.py): exact P(window score >= score_cut) read from the
    stored window-score null, plus the matrix ceiling. -> (p_window, top). No word enumeration."""
    with open(manifest_path) as fh:
        man = json.load(fh)
    nt = man["null_tail"]
    k = int(np.ceil(score_cut * nt["score_scale"] - 1e-6)) - int(nt["offset"])
    tail = nt["tail"]
    p = 1.0 if k <= 0 else (0.0 if k >= len(tail) else float(tail[k]))
    return p, float(man["top_score"])


def dinuc_counts(fasta_paths, entry_to_key):
    """4x4 dinucleotide counts per key (e.g. species), pooled over all entries in the FASTAs.
    Lower-case (soft-masked) bases are counted; pairs touching non-ACGT characters are skipped."""
    enc = np.full(256, 4, dtype=np.int64)
    for i, b in enumerate("ACGT"):
        enc[ord(b)] = i
        enc[ord(b.lower())] = i
    counts = {}
    for path in fasta_paths:
        rid, chunks = None, []
        with open(path) as fh:
            lines = fh.read().splitlines() + [">"]
        for line in lines:
            if line.startswith(">"):
                if rid is not None and rid in entry_to_key:
                    x = enc[np.frombuffer("".join(chunks).encode(), dtype=np.uint8)]
                    ok = (x[:-1] < 4) & (x[1:] < 4)
                    c = np.bincount(x[:-1][ok] * 4 + x[1:][ok], minlength=16).reshape(4, 4)
                    k = entry_to_key[rid]
                    counts[k] = counts.get(k, 0) + c
                rid, chunks = (line[1:].split()[0] if len(line) > 1 else None), []
            else:
                chunks.append(line.strip())
    return counts


def window_p_dinuc(kmers, counts, pseudo, global_counts):
    """P(a window is a site) under a first-order Markov background from `counts`, shrunk toward
    the global dinucleotide frequencies with `pseudo` pseudo-pairs."""
    C = counts + pseudo * global_counts / global_counts.sum()
    T = C / C.sum(1, keepdims=True)
    pi = C.sum(1) / C.sum()
    p = pi[kmers[:, 0]]
    for i in range(1, kmers.shape[1]):
        p = p * T[kmers[:, i - 1], kmers[:, i]]
    return float(p.sum())


def species_table(per_sequence_tsv, metadata_csv, manifest_path, score_cut=8.0, p_cut=0.05,
                  presence="score_or_p", stat_col=None, stat_threshold=None, chance="fixed", decoy_cols=None, paralogs="merge", overlap="max", background="zero", fasta_paths=None,
                  dinuc_pseudo=200, seed=20261007):
    """One row per (gene, species).

    presence   'score_or_p'  a site if best_score_bits >= score_cut OR p_S <= p_cut.
               'p_only'      same as presence='stat', stat_col='p_S', stat_threshold=p_cut.
               'stat'        a site if the per-sequence column `stat_col` passes `stat_threshold`:
                               p_S, p_S_tailfit (falls back to p_S where empty)  ->  value < threshold;
                                   chance rate = threshold (shuffle p-values are calibrated).
                               q_pooled_adaptive, q_pooled_bh, q_two_level  ->  value < threshold;
                                   chance rate = the p_S cut-off that threshold implies (largest
                                   p_S passing, per gene for q_two_level). Empty q_two_level (gene
                                   not selected by the scanner) counts as no site.
                               best_score_bits  ->  value >= threshold; chance rate = exact chance of
                                   >= 1 window at that score (the independent-base window null).

    paralogs   'merge'       one chance per species: keep the best copy (a present copy first, then
                             highest best_score_bits, lowest p_S, random with `seed`) and use that copy's chance rate.
               'independent' every copy is an extra chance, c = 1 - prod(1 - c_entry).
    overlap    'max'         the two routes counted once: c_entry = max(P_A, p_cut). This is the
                             smallest value the true chance can take (a lower bound).
               'independent' routes treated as independent: 1 - (1 - P_A)(1 - p_cut) (upper bound).
    background 'zero'        P_A from the manifest's independent-base background.
               'dinuc'       P_A from a per-species first-order Markov (letter-pair) background,
                             pooled over all entries of that species in `fasta_paths` and shrunk
                             toward the global letter-pair frequencies by `dinuc_pseudo` pairs.
    P_A = 1 - (1 - p_window)^n_windows_scorable is the chance of >= 1 site at >= score_cut."""
    if presence == "p_only":
        presence, stat_col, stat_threshold = "stat", "p_S", p_cut
    for arg, ok in [(presence, ("score_or_p", "stat")),
                    (paralogs, ("merge", "independent")), (overlap, ("max", "independent")),
                    (background, ("zero", "dinuc"))]:
        if arg not in ok:
            raise ValueError(f"{arg!r} must be one of {ok}")
    ps = pd.read_csv(per_sequence_tsv, sep="\t")
    meta = pd.read_csv(metadata_csv)
    name = dict(zip(meta["Locus_indicator"], meta["species_names_fig2"]))
    protein = _is_protein(manifest_path)
    if protein:                                         # protein scan: no word enumeration, no strands
        if background == "dinuc":
            raise ValueError("background='dinuc' is DNA-only; use background='zero' for a protein scan")
        p_zero, top = _protein_window_p(manifest_path, score_cut)
    else:
        kmers, bg, top = _site_kmers(manifest_path, score_cut)
        p_zero = float(np.prod(bg[kmers], axis=1).sum())
    if score_cut > top + 1e-9:
        raise ValueError(f"SCORE_CUT {score_cut} exceeds the best possible score {top:.3f}")
    ps = ps[(ps["status"] == "ok") & (ps["n_windows_scorable"] > 0)].copy()
    ps["tip"] = ps["locus_indicator"].map(name)
    unmapped = ps["tip"].isna().sum()
    ps = ps.dropna(subset=["tip"])
    by_score = ps["best_score_bits"].fillna(-np.inf) >= score_cut - 1e-9
    by_p = ps["p_S"] <= p_cut
    if presence == "stat":
        P_COLS = ("p_S", "p_S_tailfit")
        Q_COLS = ("q_pooled_adaptive", "q_pooled_bh", "q_two_level")
        if stat_col not in P_COLS + Q_COLS + ("best_score_bits",):
            raise ValueError(f"stat_col must be one of {P_COLS + Q_COLS + ('best_score_bits',)}")
        if stat_col not in ps.columns:
            raise KeyError(f"{stat_col!r} is not a column of {per_sequence_tsv}")
        t = float(stat_threshold)
        v = ps[stat_col].copy()
        if stat_col == "p_S_tailfit":
            v = v.fillna(ps["p_S"])
        if stat_col == "best_score_bits":
            ps["present"] = v.fillna(-np.inf) >= t - 1e-9
            if protein:
                pw_t, _ = _protein_window_p(manifest_path, t)
            else:
                kmers_t, _, _ = _site_kmers(manifest_path, t)
                pw_t = float(np.prod(bg[kmers_t], axis=1).sum())
            ps["c_stat"] = 1.0 - (1.0 - pw_t) ** ps["n_windows_scorable"]
        elif stat_col in P_COLS:
            ps["present"] = v < t
            ps["c_stat"] = t
        else:
            ps["present"] = v.fillna(np.inf) < t
            fam = ps["gene"] if stat_col == "q_two_level" else pd.Series("all", index=ps.index)
            cut = {}
            for f, idx in ps.groupby(fam).groups.items():
                passing = ps.loc[idx].loc[ps.loc[idx, "present"], "p_S"]
                cut[f] = float(passing.max()) if len(passing) else float(ps.loc[idx, "p_S"].min())
            ps["c_stat"] = fam.map(cut).astype(float)
        ps["route"] = np.where(ps["present"], stat_col, "")
    else:
        ps["present"] = by_score | by_p
        ps["route"] = np.select([by_score & by_p, by_score, by_p], ["both", "score", "p_S"], "")
    dnames = []
    if chance == "decoy":
        if presence != "stat" or stat_col not in ("p_S", "p_S_tailfit"):
            raise ValueError("chance='decoy' needs presence='stat' with stat_col 'p_S' or 'p_S_tailfit'")
        cols = [d if d.startswith("p_S_decoy_") else f"p_S_decoy_{d}" for d in decoy_cols] if decoy_cols \
            else sorted(x for x in ps.columns if x.startswith("p_S_decoy_"))
        missing_d = [x for x in cols if x not in ps.columns]
        if not cols or missing_d:
            raise KeyError(f"decoy columns not found in {per_sequence_tsv}: {missing_d or 'p_S_decoy_*'}")
        for x in cols:
            nm = "dec__" + x[len("p_S_decoy_"):]
            ps[nm] = ps[x] < float(stat_threshold)
            dnames.append(nm)
    elif chance != "fixed":
        raise ValueError("chance must be 'fixed' or 'decoy'")
    if background == "dinuc":
        if not fasta_paths:
            raise ValueError("background='dinuc' needs fasta_paths")
        cnt = dinuc_counts(fasta_paths, dict(zip(ps["entry_id"], ps["tip"])))
        missing = set(ps["tip"]) - set(cnt)
        if missing:
            raise ValueError(f"no sequence found in fasta_paths for {len(missing)} species, e.g. {sorted(missing)[:3]}")
        glob = sum(cnt.values()).astype(float)
        pw_sp = {k: window_p_dinuc(kmers, v, dinuc_pseudo, glob) for k, v in cnt.items()}
        ps["p_window"] = ps["tip"].map(pw_sp)
    else:
        ps["p_window"] = p_zero
    pa = 1.0 - (1.0 - ps["p_window"]) ** ps["n_windows_scorable"]
    ps["P_A"] = pa
    if presence == "stat":
        ps["c_entry"] = ps["c_stat"]
    else:
        ps["c_entry"] = np.maximum(pa, p_cut) if overlap == "max" else 1.0 - (1.0 - pa) * (1.0 - p_cut)
    rng = np.random.default_rng(seed)
    ps["_tie"] = rng.random(len(ps))
    ps = ps.sort_values(["gene", "tip", "present", "best_score_bits", "p_S", "_tie"],
                        ascending=[True, True, False, False, True, True], na_position="last")
    g = ps.groupby(["gene", "tip"], sort=False)
    sp = g.agg(n_entries=("entry_id", "size"), best_entry=("entry_id", "first"),
               present=("present", "first" if paralogs == "merge" else "any"),
               best_score_bits=("best_score_bits", "first" if paralogs == "merge" else "max"),
               min_p_S=("p_S", "first" if paralogs == "merge" else "min"),
               route=("route", "first" if paralogs == "merge" else
                      (lambda r: ",".join(sorted({x for x in r if x})))),
               P_A=("P_A", "first"),
               c_first=("c_entry", "first"),
               log1m_c=("c_entry", lambda c: np.log1p(-c).sum()),
               **{d: (d, "any") for d in dnames}).reset_index()
    c_first, log1m_c = sp.pop("c_first"), sp.pop("log1m_c")
    sp["c"] = c_first if paralogs == "merge" else -np.expm1(log1m_c)
    sd = np.sqrt(sp["c"] * (1 - sp["c"]))
    sp["z"] = (sp["present"].astype(float) - sp["c"]) / sd
    sp["z_hi"], sp["z_lo"] = (1 - sp["c"]) / sd, -sp["c"] / sd
    info = dict(alphabet="protein" if protein else "dna", presence=presence, stat_col=stat_col, stat_threshold=stat_threshold, p_window_zero_order=p_zero, top_score=top, n_entries_unmapped=int(unmapped),
                paralogs=paralogs, overlap=overlap, background=background,
                chance=chance, n_decoys=len(dnames), decoys=[d[5:] for d in dnames])
    if background == "dinuc":
        v = np.array(list(pw_sp.values()))
        info["p_window_dinuc_range"] = (float(v.min()), float(np.median(v)), float(v.max()))
    return sp, info


def merge_strains(sp, tree, age, cutoff_myr=2.0, seed=20261007):
    """Collapse near-identical species (tips that split less than cutoff_myr ago) into one unit
    per gene, BEFORE the clade test, in the same way as paralogs: the unit is present if any
    member is present; it keeps one member (a present member first, then highest
    best_score_bits, lowest min_p_S, random with `seed`) as its tip and that member's chance rate.
    Units are defined from the tree alone, never from sites."""
    unit = {t: g for t, (g, _) in cut_tree(tree, age, cutoff_myr).items()}
    d = sp.copy()
    d["_unit"] = d["tip"].map(unit)
    d["_tie"] = np.random.default_rng(seed).random(len(d))
    d = d.sort_values(["gene", "_unit", "present", "best_score_bits", "min_p_S", "_tie"],
                      ascending=[True, True, False, False, True, True], na_position="last")
    g = d.groupby(["gene", "_unit"], sort=False)
    members = g["tip"].agg(lambda s: ";".join(s)).rename("strain_unit")
    n = g["tip"].size().rename("n_strains")
    out = g.head(1).set_index(["gene", "_unit"]).join(members).join(n).reset_index()
    out["present"] = g["present"].any().values
    for col in [x for x in d.columns if x.startswith("dec__")]:   # decoy calls: unit called if any member is
        out[col] = g[col].any().values
    return out.drop(columns=["_unit", "_tie"]).reset_index(drop=True)


# ----------------------------------------------------------------------------- tree

def load_tree(newick_path):
    tree = Phylo.read(newick_path, "newick")
    depth = tree.depths()
    H = max(depth[t] for t in tree.get_terminals())
    age = {cl: (H - depth[cl]) * TREE_UNIT_MYR for cl in tree.find_clades()}
    return tree, age


def cut_tree(tree, age, T_myr):
    """tip -> (group_id, crown_age_myr): maximal clades with crown age <= T_myr."""
    out, gid = {}, 0
    stack = [tree.root]
    while stack:
        cl = stack.pop()
        if age[cl] <= T_myr + 1e-9:
            for t in cl.get_terminals():
                out[t.name] = (gid, age[cl])
            gid += 1
        else:
            stack.extend(reversed(cl.clades))
    return out


# ----------------------------------------------------------------------------- exact null

def _exact_upper_tail(lo, hi, prob, obs, max_combos=2_000_000):
    """P(sum_s U_s >= obs), U_s = hi_s w.p. prob_s else lo_s, independent.
    Exact: items with identical (increment, prob) are pooled into binomial types and all
    count combinations are enumerated. Falls back to the conservative grid version when
    there are too many combinations."""
    from scipy.stats import binom
    lo, hi, prob = map(np.asarray, (lo, hi, prob))
    d = hi - lo
    thr = obs - lo.sum() - 1e-9 * max(1.0, abs(obs))
    if thr <= 0:
        return 1.0
    key = pd.DataFrame({"d": np.round(d, 10), "p": np.round(prob, 12)})
    types = key.groupby(["d", "p"]).size().reset_index(name="n").sort_values("n")
    if np.prod(types["n"].values[:-1] + 1.0) > max_combos:
        return _grid_upper_tail(lo, hi, prob, obs)
    part_s, part_p = np.zeros(1), np.ones(1)
    for _, t in types.iloc[:-1].iterrows():
        k = np.arange(t["n"] + 1)
        part_s = (part_s[:, None] + k[None, :] * t["d"]).ravel()
        part_p = (part_p[:, None] * binom.pmf(k, t["n"], t["p"])[None, :]).ravel()
    last = types.iloc[-1]
    k_need = np.ceil((thr - part_s) / last["d"]).clip(0, None)
    tail = binom.sf(k_need - 1, last["n"], last["p"])
    return float(min(1.0, (part_p * tail).sum()))


def _grid_upper_tail(lo, hi, prob, obs, grid=1e-3):
    """Conservative grid version: increments rounded UP, threshold rounded DOWN."""
    lo, hi, prob = map(np.asarray, (lo, hi, prob))
    d = np.ceil((hi - lo) / grid).astype(np.int64)
    need = int(np.floor((obs - lo.sum()) / grid + 1e-9))
    if need <= 0:
        return 1.0
    if need > d.sum():
        return 0.0
    dist = np.zeros(d.sum() + 1)
    dist[0] = 1.0
    top = 0
    for di, pi in zip(d, prob):
        new = dist[: top + di + 1] * 0.0
        new[: top + 1] += dist[: top + 1] * (1 - pi)
        new[di: di + top + 1] += dist[: top + 1] * pi
        top += di
        dist[: top + 1] = new
    return float(min(1.0, dist[need: top + 1].sum()))


def _bh(p):
    p = np.asarray(p, float)
    n = len(p)
    if n == 0:
        return p
    o = np.argsort(p)
    q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(q, 1.0)
    return out


# ----------------------------------------------------------------------------- tests

def clade_tests(sp, tree, age, levels, metadata_csv=None, min_species=3, min_subgroups=2):
    clade_of = {}
    if metadata_csv is not None:
        meta = pd.read_csv(metadata_csv)
        clade_of = dict(zip(meta["species_names_fig2"], meta["Major clade"]))
        genus_of = dict(zip(meta["species_names_fig2"], meta["Genus"]))
    rows = []
    for T, Tsub in levels:
        grp, sub = cut_tree(tree, age, T), cut_tree(tree, age, Tsub)
        for gene, d in sp.groupby("gene"):
            d = d.assign(group=d["tip"].map(lambda t: grp[t][0]),
                         sub=d["tip"].map(lambda t: sub[t][0]))
            for gid, dg in d.groupby("group"):
                s = dg.groupby("sub")
                u = s["z"].mean().values
                cs = s["c"].mean().values
                hi = s["z_hi"].mean().values
                lo = s["z_lo"].mean().values
                nsub = len(u)
                Zs = u.sum() / np.sqrt(nsub)
                p_sub = _exact_upper_tail(lo, hi, cs, u.sum())
                c = dg["c"].values
                zi_hi, zi_lo = dg["z_hi"].values, dg["z_lo"].values
                Zi = dg["z"].sum() / np.sqrt(len(dg))
                p_ind = _exact_upper_tail(zi_lo, zi_hi, c, dg["z"].sum())
                pres = dg.loc[dg["present"], "tip"].tolist()
                members = dg["tip"].tolist()
                mc = pd.Series([clade_of.get(t, "") for t in members]).value_counts()
                gen = pd.Series([genus_of.get(t, "") for t in members]).value_counts() if clade_of else pd.Series(dtype=int)
                rows.append(dict(
                    gene=gene, T_myr=T, Tsub_myr=Tsub, group_id=gid,
                    crown_age_myr=round(grp[members[0]][1], 2),
                    major_clade=mc.index[0] if len(mc) else "",
                    genera=";".join(gen.index[:4]),
                    n_species_tree=sum(1 for v in grp.values() if v[0] == gid),
                    n_species_file=len(dg), n_present=len(pres),
                    expected_present=round(float(c.sum()), 3),
                    n_subgroups=nsub, n_subgroups_with_site=int((s["present"].any()).sum()),
                    Z_subgroup=Zs, p_subgroup=p_sub, Z_indep=Zi, p_indep=p_ind,
                    testable=(len(dg) >= min_species) and (nsub >= min_subgroups),
                    present_species=";".join(pres)))
    res = pd.DataFrame(rows)
    res["q_subgroup"] = np.nan
    for T, idx in res[res["testable"]].groupby("T_myr").groups.items():
        res.loc[idx, "q_subgroup"] = _bh(res.loc[idx, "p_subgroup"].values)
    cols = ["gene", "T_myr", "Tsub_myr", "group_id", "crown_age_myr", "major_clade", "genera",
            "n_species_tree", "n_species_file", "n_present", "expected_present", "n_subgroups",
            "n_subgroups_with_site", "Z_subgroup", "p_subgroup", "q_subgroup", "Z_indep",
            "p_indep", "testable", "present_species"]
    return res[cols].sort_values(["T_myr", "p_subgroup"]).reset_index(drop=True)


# ============================================================================= node-based tests
# Every clade of the time tree is a candidate group (no fixed cut times).
#   * The tree is trimmed to the species in each gene's file. Full-tree nodes whose in-file
#     species are identical are one trimmed clade and are tested once (at the youngest node).
#   * Votes: species that split less than tau Myr ago count as one vote (clades of the tree
#     cut at tau). The same tau is used at every node.
#   * Testable: >= min_votes votes in the file (depends only on structure, never on sites).
#   * q: BH over all testable (gene, clade) pairs, separately for each tau.
#   * Three views of the nested results:
#       significant      q <= alpha
#       is_peak          significant and p_subgroup lower than the clade directly above it
#       oldest_enriched  significant and no clade above it on the lineage is significant

def _tree_index(tree):
    parent, tips, order = {}, {}, {}
    for i, t in enumerate(tree.get_terminals()):
        order[t.name] = i
    for cl in tree.find_clades(order="postorder"):
        if cl.is_terminal():
            tips[cl] = frozenset([cl.name])
        else:
            tips[cl] = frozenset().union(*(tips[c] for c in cl.clades))
            for c in cl.clades:
                parent[c] = cl
    return parent, tips, order


def _group_stats(dg, vote_scoring="any"):
    """vote_scoring='any': a vote counts as present if ANY member has a site; its chance rate is
    the members' mean chance rate (members share one chance state under the null).
    vote_scoring='mean': a vote scores the average of its members' z (fractional presence)."""
    s = dg.groupby("vote")
    cs = s["c"].mean().values
    if vote_scoring == "any":
        x = s["present"].any().values.astype(float)
        sd = np.sqrt(cs * (1 - cs))
        u, hi, lo = (x - cs) / sd, (1 - cs) / sd, -cs / sd
    elif vote_scoring == "mean":
        u = s["z"].mean().values
        hi, lo = s["z_hi"].mean().values, s["z_lo"].mean().values
    else:
        raise ValueError("vote_scoring must be 'any' or 'mean'")
    nv = len(u)
    return dict(n_votes=nv, n_votes_with_site=int(s["present"].any().sum()),
                Z_subgroup=u.sum() / np.sqrt(nv),
                p_subgroup=_exact_upper_tail(lo, hi, cs, u.sum()),
                Z_indep=dg["z"].sum() / np.sqrt(len(dg)),
                p_indep=_exact_upper_tail(dg["z_lo"].values, dg["z_hi"].values,
                                          dg["c"].values, dg["z"].sum()))


def node_tests(sp, tree, age, taus, metadata_csv=None, min_votes=2, alpha=0.05,
               vote_scoring="any", keep_sets=False):
    parent, tips, order = _tree_index(tree)
    clade_of, genus_of = {}, {}
    if metadata_csv is not None:
        meta = pd.read_csv(metadata_csv)
        clade_of = dict(zip(meta["species_names_fig2"], meta["Major clade"]))
        genus_of = dict(zip(meta["species_names_fig2"], meta["Genus"]))
    internal = [cl for cl in tree.find_clades(order="postorder") if not cl.is_terminal()]
    rows = []
    for tau in taus:
        vote = {t: g for t, (g, _) in cut_tree(tree, age, tau).items()}
        for gene, d in sp.groupby("gene"):
            d = d.set_index("tip")
            F = frozenset(d.index)
            seen = {}
            for cl in internal:                       # postorder: youngest node of each set first
                S = tips[cl] & F
                if len(S) < 2 or S in seen:
                    continue
                anc = parent.get(cl)
                while anc is not None and (tips[anc] & F) == S:
                    anc = parent.get(anc)
                seen[S] = dict(node=cl, parent_set=(tips[anc] & F) if anc is not None else None,
                               stem=age[anc] if anc is not None else np.nan)
            for S, info in seen.items():
                members = sorted(S, key=order.get)
                dg = d.loc[members].assign(vote=[vote[t] for t in members])
                st = _group_stats(dg, vote_scoring)
                pres = [t for t in members if d.at[t, "present"]]
                mc = pd.Series([clade_of.get(t, "") for t in members]).value_counts()
                gen = pd.Series([genus_of.get(t, "") for t in members]).value_counts()
                cl = info["node"]
                rows.append(dict(
                    gene=gene, tau_myr=tau, clade=f"{members[0]}..{members[-1]}",
                    crown_age_myr=round(age[cl], 2), stem_age_myr=round(info["stem"], 2),
                    major_clade=mc.index[0] if len(mc) else "",
                    genera=";".join(gen.index[:4]),
                    n_species_tree=len(tips[cl]), n_species_file=len(S),
                    n_present=len(pres), expected_present=round(float(dg["c"].sum()), 3),
                    **st, testable=st["n_votes"] >= min_votes,
                    present_species=";".join(pres),
                    _set=S, _parent=info["parent_set"]))
    res = pd.DataFrame(rows)
    res["q_subgroup"] = np.nan
    for tau, idx in res[res["testable"]].groupby("tau_myr").groups.items():
        res.loc[idx, "q_subgroup"] = _bh(res.loc[idx, "p_subgroup"].values)
    res["significant"] = res["q_subgroup"] <= alpha
    res["is_peak"] = False
    res["oldest_enriched"] = False
    for _, g in res.groupby(["gene", "tau_myr"]):
        by_set = dict(zip(g["_set"], g.index))
        for i in g.index[g["significant"].values]:
            j = by_set.get(res.at[i, "_parent"]) if res.at[i, "_parent"] is not None else None
            res.at[i, "is_peak"] = (j is None) or (res.at[i, "p_subgroup"] < res.at[j, "p_subgroup"])
            anc_sig = False
            while j is not None:
                if res.at[j, "significant"]:
                    anc_sig = True
                    break
                pj = res.at[j, "_parent"]
                j = by_set.get(pj) if pj is not None else None
            res.at[i, "oldest_enriched"] = not anc_sig
    cols = ["gene", "tau_myr", "clade", "crown_age_myr", "stem_age_myr", "major_clade", "genera",
            "n_species_tree", "n_species_file", "n_present", "expected_present", "n_votes",
            "n_votes_with_site", "Z_subgroup", "p_subgroup", "q_subgroup", "Z_indep", "p_indep",
            "testable", "significant", "is_peak", "oldest_enriched", "present_species"]
    if keep_sets:
        cols = cols + ["_set", "_parent"]
    return res[cols].sort_values(["tau_myr", "gene", "crown_age_myr"]).reset_index(drop=True)


# ============================================================================= chains + two-step correction
# collapse_chains: a testable clade joins the chain of its larger child (by votes) when it adds
#   'adds1'   <= 1 new vote      'adds2'   <= 2 new votes      'lt10pct'  < 10% more votes
#   'none'    no collapsing (every testable clade is its own unit).
#   The rule uses only the tree and the file (votes), never sites. The OLDEST clade of each chain
#   is the one tested; the chain is reported as an age range (young..old).
# two_step_q: Benjamini-Bogomolov two-level FDR, the same method as the scanner's q_two_level:
#   per-gene Simes p over its units, BH across genes; inside each selected gene adaptive BKY at
#   alpha*R/G, reported on the alpha scale (x G/R).

def _bky_q(p, alpha=0.05):
    p = np.asarray(p, float)
    m = p.size
    if m == 0:
        return p.copy()
    q = _bh(p)
    r1 = int((q <= alpha / (1 + alpha)).sum())
    if r1 == m:
        return np.minimum(q, alpha)
    m0 = m - r1 if r1 > 0 else m
    return np.clip(q * (m0 / m) * (1 + alpha), 0, 1)


def _simes(p):
    p = np.sort(np.asarray(p, float))
    return float(np.min(p.size * p / np.arange(1, p.size + 1))) if p.size else np.nan


def collapse_chains(res, rule="adds1"):
    """res: node_tests(..., keep_sets=True). Returns one row per chain (its oldest clade), with
    chain_young_myr / chain_old_myr / n_clades_in_chain."""
    if rule not in ("none", "adds1", "adds2", "lt10pct"):
        raise ValueError("rule must be 'none', 'adds1', 'adds2' or 'lt10pct'")
    res = res.copy()
    res["chain"] = -1
    cid = 0
    for _, g in res.groupby(["gene", "tau_myr"]):
        kids = {}
        for i, pset in zip(g.index, g["_parent"]):
            kids.setdefault(pset, []).append(i)
        for i in g.sort_values("crown_age_myr").index:
            if not res.at[i, "testable"]:
                continue
            join = False
            ch = kids.get(res.at[i, "_set"], [])
            if rule != "none" and ch:
                base = max(ch, key=lambda j: res.at[j, "n_votes"])
                if res.at[base, "testable"]:
                    add, nb = res.at[i, "n_votes"] - res.at[base, "n_votes"], res.at[base, "n_votes"]
                    join = add <= 1 if rule == "adds1" else add <= 2 if rule == "adds2" else add / nb < 0.10
            if join:
                res.at[i, "chain"] = res.at[base, "chain"]
            else:
                res.at[i, "chain"] = cid
                cid += 1
    t = res[res["testable"]]
    g = t.groupby(["tau_myr", "chain"])
    top = t.loc[g["crown_age_myr"].idxmax().values].copy()
    span = g["crown_age_myr"].agg(["min", "max", "size"]).reset_index()
    span.columns = ["tau_myr", "chain", "chain_young_myr", "chain_old_myr", "n_clades_in_chain"]
    return top.merge(span, on=["tau_myr", "chain"]).assign(collapse_rule=rule)


def two_step_q(units, alpha=0.05):
    """Adds gene_simes_p, gene_q, gene_selected and q_two_step to one-row-per-unit results."""
    u = units.copy()
    for col in ("gene_simes_p", "gene_q", "q_two_step"):
        u[col] = np.nan
    u["gene_selected"] = False
    for tau, d in u.groupby("tau_myr"):
        genes = sorted(d["gene"].unique())
        gp = np.array([_simes(d.loc[d["gene"] == g, "p_subgroup"].values) for g in genes])
        gq = _bh(gp)
        sel = gq <= alpha
        R, G = int(sel.sum()), len(genes)
        for g, p_, q_, s in zip(genes, gp, gq, sel):
            ix = d.index[d["gene"] == g]
            u.loc[ix, "gene_simes_p"], u.loc[ix, "gene_q"], u.loc[ix, "gene_selected"] = p_, q_, bool(s)
            if s:
                u.loc[ix, "q_two_step"] = np.clip(_bky_q(u.loc[ix, "p_subgroup"].values, alpha * R / G) * G / R, 0, 1)
    u["significant_two_step"] = u["q_two_step"] <= alpha
    return u


def oldest_enriched(units):
    """Significant units (q_two_step <= alpha) not contained in any other significant unit of the
    same gene and tau: the deepest enriched clade on each lineage."""
    out = []
    for _, d in units[units["significant_two_step"]].groupby(["gene", "tau_myr"]):
        sets = list(d["_set"])
        for i, s in zip(d.index, sets):
            if not any(s < o for o in sets):
                out.append(i)
    return units.loc[out]
