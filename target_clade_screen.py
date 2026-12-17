"""Target-clade screen: which genes have the site concentrated inside ONE user-named clade?

Reads only the scanner's per_sequence.tsv + manifest.json (same inputs as sister_test.py).
For every gene and every TARGET clade it counts tau-votes with a site inside the clade and in the
rest of the gene's tree, and asks
  (1) inside vs chance    binomial  P(Bin(V_in, CHANCE) >= k_in)
  (2) inside vs outside   Fisher's exact test, one-sided (inside rate > outside rate)
  (3) outside vs chance   binomial  -> label 'restricted' (outside at chance) or 'restricted_broad_background'
Level 2 (decoy check; DECOY_CHECK = True): every gene x target that PASSES the screen above is
re-tested on (1) with the chance rate measured from the scanner's decoy columns instead of CHANCE:
  decoy_chance_in = (decoy calls among the clade's votes + 0.5) / (K * V_in + 1)
where a vote counts as called by a decoy if any member is called by it (same rule as the real motif).
A row is flagged only if TGASTCA is still not unusual after the single most frequent decoy in that
clade is dropped, so one decoy that happens to be a real element there cannot flag a hit on its own.
Presence always comes from the real motif. Rows that do not pass are not checked. Result columns:
decoy_check = kept / flagged / not_checked, and passes_two_level = passes and kept.
No multiple-testing correction is applied.
It also writes a lineage 'ring' profile: walking from each target's anchor (first species) to the root, each node adds a
ring of species; the site rate per ring shows WHEN along the lineage the site is common.
"""
# ----------------------------------------------------------------------------- settings
OUT_DIR        = "full_out"              # scanner output folder (per_sequence.tsv, manifest.json) = INPUT
RESULT_DIR     = "full_out/target_clade" # where this script writes
METADATA_CSV   = "data/332_genomes_metadata_w_subclades.csv"
TREE_NWK       = "data/332_2408OGs_time-calibrated_phylogeny_species-names_updated.newick"
STAT_COLUMN    = "p_S"                   # a species has a site if p_S < STAT_THRESHOLD
STAT_THRESHOLD = 0.05
CHANCE         = 0.05                    # per-vote chance rate; equals STAT_THRESHOLD for p_S
SCORE_CUT      = 8.0                     # only checked against the matrix, not used for presence
PARALOGS       = "merge"                 # best copy, one chance per species
STRAIN_MYR     = 2.0                     # tips that split less than this are merged into one unit
TAU_VOTES      = 5                       # species that split less than tau Myr ago share one vote

# Each target clade = the most recent common ancestor (MRCA) of the species listed.
# The script prints the MRCA age and membership of each, so you can check it is the clade you mean.
# The FIRST species of each list is that target's anchor: its lineage (anchor -> root) is used for the
# ring profile and the rings_<target>.png heatmap.
_CORE = ["Candida_albicans", "Candida_dubliniensis", "Candida_tropicalis", "Candida_sojae",
         "Candida_parapsilosis", "Lodderomyces_elongisporus", "Spathaspora_passalidarum"]
TARGETS = {
    # --- the C. albicans windows (CUG-Ser1) ------------------------------------------- crown, species
    "alb_to_Spathaspora":      _CORE,                                                 #  73.4 Myr, 13
    "alb_to_Scheffersomyces":  _CORE + ["Scheffersomyces_stipitis"],                  # 102.0 Myr, 15
    "alb_to_Teunomyces":       _CORE + ["Scheffersomyces_stipitis", "Teunomyces_kruisii"],  # 112.0 Myr, 27
    # --- comparison windows, crown ~90-115 Myr, each inside ONE major clade, none overlapping ------
    "CUG_Metschnikowia_Cauris": ["Candida_auris", "Metschnikowia_dekortorum"],        # 105.4 Myr, 33
    "Sacch_postWGD":           ["Saccharomyces_cerevisiae", "Yueomyces_sinensis",
                                "Naumovozyma_dairenensis"],                           #  92.9 Myr, 39
    "Sacch_KLE":               ["Lachancea_kluyveri", "Eremothecium_coryli"],          # 105.5 Myr, 21
    "Phaff_Wickerhamomyces_Barnettozyma": ["Wickerhamomyces_bovis",
                                "Wickerhamomyces_canadensis"],                        # 100.2 Myr, 14
    "Phaff_Cyberlindnera":     ["Cyberlindnera_americana", "Wickerhamomyces_hampshirensis"],  # 96.7 Myr, 14
    "Pichia_Pichia_Ambrosiozyma": ["Brettanomyces_custersianus", "Ambrosiozyma_philentoma"],  # 105.4 Myr, 30
    "Pichia_Ogataea":          ["Ogataea_polymorpha", "Candida_arabinofermentans"],   # 102.5 Myr, 17
    "Dipod_Trichomonascaceae": ["Blastobotrys_muscicola", "Diddensiella_caesifluorescens"],  # 110.1 Myr, 15
    "Lipomyces":               ["Lipomyces_lipofer", "Lipomyces_mesembrius"],         #  96.1 Myr, 7
    "Hanseniaspora":           ["Hanseniaspora_vineae", "Hanseniaspora_singularis"],  #  98.1 Myr, 8
}
# Left out (no clade of >= 5 species in this time window): Trigonopsidaceae (6 spp, crown 334.9),
# CUG-Ala (5 spp, crown 140.2), CUG-Ser2 (4 spp), Sporopachydermia (2 spp), Alloascoideaceae (1 sp).

# Pass rule (a lenient screen; no multiple-testing correction)
P_IN_VS_OUT_MAX = 0.05                   # Fisher p, inside vs outside
P_IN_CHANCE_MAX = 0.05                   # binomial p, inside vs chance
MIN_SITES_IN    = 1                      # votes with a site inside the clade
KEEP_BROAD_BACKGROUND = False            # True: also pass genes whose outside is above chance (dense genes)
CLADE_ONLY_PASS = True                   # genes with no ortholog outside the clade: pass on (1) alone

# Level 2: decoy check of passing genes (needs the scanner's p_S_decoy_* columns)
DECOY_CHECK     = True
P_IN_DECOY_MAX  = 0.05                   # inside vs decoy-measured chance; above this a pass is flagged
DECOY_COLUMNS   = None                   # None = every p_S_decoy_* column; or a list of decoy names

GENES      = None                        # None = all genes; or e.g. ["CR_02060W_A"]
PLOT_TOP_N = 40                          # genes per ring heatmap (top passing genes by Fisher p)
WATCH      = ["CR_02060W_A", "C2_04460W_A", "C1_00340W_A"]
# -----------------------------------------------------------------------------
import os, sys, time
import numpy as np, pandas as pd
from scipy.stats import binom, fisher_exact
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import clade_presence as cpt


def resolve_targets(tree, age, targets):
    names = {t.name for t in tree.get_terminals()}
    out = {}
    for lab, spp in targets.items():
        bad = [s for s in spp if s not in names]
        if bad:
            import difflib
            raise ValueError(f"{lab}: not in tree {[(b, difflib.get_close_matches(b, names, 3)) for b in bad]}")
        m = tree.common_ancestor(spp)
        par = tree.get_path(m)
        parent = par[-2] if len(par) >= 2 else tree.root
        tips = frozenset(t.name for t in m.get_terminals())
        sis = frozenset(t.name for t in parent.get_terminals()) - tips
        out[lab] = dict(tips=tips, sister=sis, crown=age[m], stem=age[parent])
    return out


def lineage_rings(tree, age, anchor, tau):
    """[(ring_age_myr, frozenset of tips added at that node)], youngest first. Nodes younger than
    tau are pooled into ring 0 so that a tau-vote never spans two rings."""
    path = [tree.root] + tree.get_path(anchor)            # root ... anchor tip
    path = path[::-1]                                     # anchor tip ... root
    i0 = max(i for i, n in enumerate(path) if age[n] <= tau + 1e-9)
    rings, prev = [], frozenset()
    for n in path[i0:]:
        t = frozenset(x.name for x in n.get_terminals())
        rings.append((round(age[n], 1), t - prev))
        prev = t
    return rings


def vote_counts(tips, present, vote):
    """(votes, votes with a site) among `tips`; a vote has a site if any member does."""
    v = {}
    for t in tips:
        v[vote[t]] = v.get(vote[t], False) or bool(present[t])
    return len(v), sum(v.values())


def screen(sp, tree, age, targets, vote, order):
    rows = []
    for gene, d in sp.groupby("gene"):
        present = dict(zip(d["tip"], d["present"]))
        F = frozenset(present)
        Vall, Kall = vote_counts(F, present, vote)
        for lab, T in targets.items():
            IN, SIS = F & T["tips"], F & T["sister"]
            OUT = F - IN
            Vi, Ki = vote_counts(IN, present, vote)
            Vo, Ko = vote_counts(OUT, present, vote)
            Vs, Ks = vote_counts(SIS, present, vote)
            p_in = binom.sf(Ki - 1, Vi, CHANCE) if Vi else np.nan
            p_out = binom.sf(Ko - 1, Vo, CHANCE) if Vo else np.nan
            if Vi and Vo:
                orr, p_f = fisher_exact([[Ki, Vi - Ki], [Ko, Vo - Ko]], alternative="greater")
            else:
                orr, p_f = np.nan, np.nan
            rows.append(dict(
                gene=gene, target=lab, crown_age_myr=round(T["crown"], 1), stem_age_myr=round(T["stem"], 1),
                n_units_file=len(F), votes_file=Vall, sites_file=Kall,
                units_in=len(IN), votes_in=Vi, sites_in=Ki, rate_in=Ki / Vi if Vi else np.nan,
                votes_out=Vo, sites_out=Ko, rate_out=Ko / Vo if Vo else np.nan,
                votes_sister=Vs, sites_sister=Ks, rate_sister=Ks / Vs if Vs else np.nan,
                p_in_chance=p_in, p_in_vs_out=p_f, odds_ratio=orr, p_out_chance=p_out,
                present_in=";".join(sorted((t for t in IN if present[t]), key=order.get)),
                absent_in=";".join(sorted((t for t in IN if not present[t]), key=order.get)),
                present_out=";".join(sorted((t for t in OUT if present[t]), key=order.get))))
    res = pd.DataFrame(rows)
    # labels and pass rule
    lab = np.full(len(res), "", dtype=object)
    no_in, clade_only = res["votes_in"] == 0, (res["votes_in"] > 0) & (res["votes_out"] == 0)
    enr = (res["sites_in"] >= MIN_SITES_IN) & (res["p_in_chance"] <= P_IN_CHANCE_MAX)
    spec = res["p_in_vs_out"] <= P_IN_VS_OUT_MAX
    bg = res["p_out_chance"] < 0.05
    lab[no_in] = "not_in_clade"
    lab[clade_only & enr] = "clade_only_enriched"
    lab[clade_only & ~enr] = "clade_only_not_enriched"
    two = ~no_in & ~clade_only
    lab[two & enr & spec & ~bg] = "restricted"
    lab[two & enr & spec & bg] = "restricted_broad_background"
    lab[two & ~(enr & spec)] = "not_specific"
    res["label"] = lab
    ok = {"restricted"} | ({"restricted_broad_background"} if KEEP_BROAD_BACKGROUND else set()) \
        | ({"clade_only_enriched"} if CLADE_ONLY_PASS else set())
    res["passes"] = res["label"].isin(ok)
    return res.sort_values(["target", "passes", "p_in_vs_out", "p_in_chance"],
                           ascending=[True, False, True, True]).reset_index(drop=True)


def decoy_check(res, sp, targets, vote):
    """Level 2: re-test (1) for passing rows at the chance rate measured from the decoys."""
    dcols = [c for c in sp.columns if c.startswith("dec__")]
    if not dcols:
        raise ValueError("DECOY_CHECK needs the scanner's p_S_decoy_* columns in per_sequence.tsv")
    K = len(dcols)
    out = {c: np.full(len(res), np.nan) for c in ("decoy_chance_in", "decoy_expected_sites_in", "p_in_decoy",
                                                    "decoy_chance_in_drop_top", "p_in_decoy_drop_top")}
    rng_ = np.full(len(res), "", dtype=object)
    top_ = np.full(len(res), "", dtype=object)
    by_top = np.zeros(len(res), bool)
    chk = np.full(len(res), "not_checked", dtype=object)
    dv = {g: d.assign(_vote=d["tip"].map(vote)).groupby("_vote")[dcols].any() for g, d in sp.groupby("gene")}
    tips_of = {g: frozenset(d["tip"]) for g, d in sp.groupby("gene")}
    for i in np.flatnonzero(res["passes"].values):
        g, lab = res.at[i, "gene"], res.at[i, "target"]
        IN = tips_of[g] & targets[lab]["tips"]
        votes = sorted({vote[t] for t in IN})
        Vi, Ki = len(votes), int(res.at[i, "sites_in"])
        per_decoy = dv[g].loc[votes].values.sum(0)
        c = (per_decoy.sum() + 0.5) / (K * Vi + 1)
        p = binom.sf(Ki - 1, Vi, c)
        j = int(np.argmax(per_decoy))                      # most frequent decoy in this clade
        rest = np.delete(per_decoy, j)
        c1 = (rest.sum() + 0.5) / ((K - 1) * Vi + 1)
        p1 = binom.sf(Ki - 1, Vi, c1)
        out["decoy_chance_in"][i], out["decoy_expected_sites_in"][i], out["p_in_decoy"][i] = c, c * Vi, p
        out["decoy_chance_in_drop_top"][i], out["p_in_decoy_drop_top"][i] = c1, p1
        rng_[i] = f"{int(per_decoy.min())}-{int(per_decoy.max())}"
        top_[i] = f"{dcols[j][5:]}={int(per_decoy[j])}"
        flagged = (p > P_IN_DECOY_MAX) and (p1 > P_IN_DECOY_MAX)
        by_top[i] = (p > P_IN_DECOY_MAX) and not flagged
        chk[i] = "flagged" if flagged else "kept"
    res = res.copy()
    for k, v in out.items():
        res[k] = v
    res["decoy_sites_in_range"] = rng_
    res["decoy_top"] = top_
    res["kept_by_drop_top"] = by_top
    res["decoy_check"] = chk
    res["passes_two_level"] = res["passes"] & (res["decoy_check"] == "kept")
    return res


def ring_table(sp, rings, vote, anchor=""):
    rows = []
    for gene, d in sp.groupby("gene"):
        present = dict(zip(d["tip"], d["present"]))
        F = frozenset(present)
        for i, (a, R) in enumerate(rings):
            V, K = vote_counts(F & R, present, vote)
            rows.append(dict(anchor=anchor, gene=gene, ring=i, ring_age_myr=a, ring_species_tree=len(R),
                             units=len(F & R), votes=V, sites=K, rate=K / V if V else np.nan))
    return pd.DataFrame(rows)


def plot_rings(rt, genes, title, crown, path, anchor, max_age=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    if not len(genes):
        return False
    d = rt[rt["gene"].isin(genes)]
    if max_age is not None:
        d = d[d["ring_age_myr"] <= max_age]
    ages = sorted(d["ring_age_myr"].unique())
    R = d.pivot(index="gene", columns="ring_age_myr", values="rate").reindex(index=genes, columns=ages)
    K = d.pivot(index="gene", columns="ring_age_myr", values="sites").reindex(index=genes, columns=ages)
    V = d.pivot(index="gene", columns="ring_age_myr", values="votes").reindex(index=genes, columns=ages)
    fig, ax = plt.subplots(figsize=(0.55 * len(ages) + 2.6, max(0.26 * len(genes) + 1.6, 2.6)))
    cmap = matplotlib.colormaps["viridis"].copy()
    cmap.set_bad("#e6e6e6")
    im = ax.imshow(R.values.astype(float), aspect="auto", cmap=cmap, vmin=0, vmax=1)
    for i in range(len(genes)):
        for j in range(len(ages)):
            v = V.values[i, j]
            if v == v and v > 0:
                r = R.values[i, j]
                ax.text(j, i, f"{int(K.values[i, j])}/{int(v)}", ha="center", va="center", fontsize=6,
                        color="white" if r < 0.55 else "black")
    ax.set_xticks(range(len(ages)))
    ax.set_xticklabels([f"{a:g}" for a in ages], rotation=90, fontsize=7)
    ax.set_yticks(range(len(genes)))
    ax.set_yticklabels(genes, fontsize=7)
    jc = max(j for j, a in enumerate(ages) if a <= round(crown, 1) + 1e-6)   # ring ages are rounded to 0.1
    ax.axvline(jc + 0.5, color="red", lw=1.5)
    sp_ = anchor.split("_")
    ax.set_xticklabels([f"{sp_[0][0]}. {sp_[1]}" if j == 0 else f"{a:g}" for j, a in enumerate(ages)], rotation=90, fontsize=7)
    ax.set_xlabel(f"node on the {sp_[0][0]}. {sp_[1]} lineage that adds each ring of species (Myr)", fontsize=8)
    ax.set_title(title, fontsize=9)
    cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.01)
    cb.set_label("share of votes with a site\n(grey: no ortholog)", fontsize=7)
    cb.ax.tick_params(labelsize=7)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)
    return True


if __name__ == "__main__":
    t0 = time.time()
    os.makedirs(RESULT_DIR, exist_ok=True)
    sp, info = cpt.species_table(f"{OUT_DIR}/per_sequence.tsv", METADATA_CSV, f"{OUT_DIR}/manifest.json",
                                 presence="stat", stat_col=STAT_COLUMN, stat_threshold=STAT_THRESHOLD,
                                 chance="decoy" if DECOY_CHECK else "fixed", decoy_cols=DECOY_COLUMNS,
                                 paralogs=PARALOGS, score_cut=SCORE_CUT, overlap="max", background="zero")
    tree, age = cpt.load_tree(TREE_NWK)
    sp = cpt.merge_strains(sp, tree, age, cutoff_myr=STRAIN_MYR)
    if GENES:
        sp = sp[sp["gene"].isin(GENES)]
    order = {t.name: i for i, t in enumerate(tree.get_terminals())}
    vote = {t: g for t, (g, _) in cpt.cut_tree(tree, age, TAU_VOTES).items()}
    T = resolve_targets(tree, age, TARGETS)
    for lab, t in T.items():
        print(f"target {lab}: crown {t['crown']:.1f} Myr, stem {t['stem']:.1f} Myr, {len(t['tips'])} species; "
              f"sister lineage {len(t['sister'])} species")
        print("   members:", ", ".join(sorted(t["tips"], key=order.get)))
    res = screen(sp, tree, age, T, vote, order)
    if DECOY_CHECK:
        res = decoy_check(res, sp, T, vote)
    anchors = list(dict.fromkeys(spp[0] for spp in TARGETS.values()))
    rt = pd.concat([ring_table(sp, lineage_rings(tree, age, a, TAU_VOTES), vote, a) for a in anchors],
                   ignore_index=True)
    res.to_csv(f"{RESULT_DIR}/target_clade_screen.tsv", sep="\t", index=False)
    rt.to_csv(f"{RESULT_DIR}/target_clade_rings.tsv", sep="\t", index=False)
    print(f"\n{sp['gene'].nunique()} genes; {time.time() - t0:.0f} s")
    print(res.groupby(["target", "label"]).size().unstack(fill_value=0).to_string())
    if DECOY_CHECK:
        print("\ndecoy check of passing rows:")
        print(res[res["passes"]].groupby(["target", "decoy_check"]).size().unstack(fill_value=0).to_string())
    cols = ["gene", "label", "sites_in", "votes_in", "sites_out", "votes_out", "sites_sister", "votes_sister",
            "p_in_chance", "p_in_vs_out"] + (["decoy_chance_in", "p_in_decoy", "decoy_check"] if DECOY_CHECK else [])
    for lab, t in T.items():
        r = res[res["target"] == lab]
        print(f"\n== {lab} ({t['crown']:.1f} Myr): {int(r['passes'].sum())} genes pass. Top 15:")
        print(r[r["passes"]][cols].head(15).to_string(index=False, float_format=lambda x: f"{x:.2g}"))
        w = r[r["gene"].isin(WATCH)]
        if len(w):
            print("   watch genes:")
            print(w[cols].to_string(index=False, float_format=lambda x: f"{x:.2g}"))
        top = r[r["passes"] & (r["votes_out"] > 0)]["gene"].head(PLOT_TOP_N).tolist()
        a = TARGETS[lab][0]
        plot_rings(rt[rt["anchor"] == a], top,
                   f"Top {len(top)} gene(s) restricted to {lab} ({t['crown']:.1f} Myr; red line = clade crown)",
                   t["crown"], f"{RESULT_DIR}/rings_{lab}.png", a, max_age=250)
    print(f"\noutputs in {RESULT_DIR}/: target_clade_screen.tsv, target_clade_rings.tsv, rings_<target>.png")
