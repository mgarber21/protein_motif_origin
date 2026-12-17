"""origin_scan.py - in which clade did a protein motif arise?  Batch over FASTA x PWM x w.

For every FASTA (one protein family, one ortholog per species) and every position weight matrix (PWM)
listed for it, and for each chemical-class weight w in W_VALUES:
  1. scan     PROTEIN_SCANNER = "fimo" (default): the (w-smoothed) PWM is written as a MEME motif and scanned
              with FIMO (MEME Suite; its default --motif-pseudo 0.1, background = the FASTA composition).
              Per protein: best site by FIMO p; per-protein p = 1-(1-p_best)^n_positions (Sidak); BH q
              across proteins. A protein carries the motif if q < FDR_ALPHA (CALL_RULE = "fdr") or best-site
              p < FIMO_SITE_P (CALL_RULE = "tool_default"). No shuffles and no score cutoff; in this mode the
              p_S column holds the FIMO per-protein p.
              PROTEIN_SCANNER = "pwm": built-in PWM scanner. Best-window score per protein; p_S = per-protein
              residue-shuffle p (1,000 shuffles, +10,000 when <= 1 shuffle reaches the real score).
  2. cutoff   ("pwm" scanner only) a protein carries the motif if p_S < P_S_MAX AND best-window score >= the
              score cutoff. CUTOFF_METHOD = "fdr" (default): tree-free FDR - the lowest cutoff s at which
                  sum_proteins P(shuffle best >= s) / #proteins with best >= s  <=  FDR_ALPHA
                  at s and at every stricter cutoff (0.05-bit grid).
              CUTOFF_METHOD = "estimated": the estimated score cutoff - where the ranked best-window
                  scores flatten (point furthest below the line from the top score to the median).
              Both are always computed and reported; only CUTOFF_METHOD is used for calls.
  2b. deep-origin pre-check (before the walks): along the tree backbone (root, then the larger daughter, for
              PRECHECK_N_SPLITS splits) test the carriers on each side of every split against CHANCE (binomial,
              votes as in the clade test). The deepest split with BOTH sides at p <= PRECHECK_ALPHA is taken as
              the origin ("arose at or before that split"; a lower bound, because the early-branching clades are
              small) and the walks are skipped. Written to deep_origin_precheck.tsv.
  3. walks    (only when the pre-check flags no split) from every carrier species, walk its lineage to the root;
              each node defines a nested group tested with target_clade_screen.py's level-1 test. A walk stops
              at STOP_RULE (A2 = two consecutive added rings with no carrier). Its call = the passing group with
              the smallest Fisher p before the stop. Nested calls are merged (smaller Fisher p kept).
              The motif arose on the stem of each called clade (crown age .. parent age).
              Flag: carriers outside all called clades still above chance (binomial vs CHANCE) -> the
              screen may have merged separate blocks into one call (two-block case).
Steps 2b-3 and the figures are the same for both scanners.

Outputs (per FASTA/matrix/w): per_sequence.tsv, manifest.json, cutoff_plot.png, deep_origin_precheck.tsv,
carrier_walks.tsv + carrier_walks.png (only when the walks run), origins.tsv, species_calls.tsv, origin_tree.png;
FIMO mode adds <matrix>_w<w>.meme; the "pwm" scanner adds cutoff.tsv and fdr_curve.tsv.
Per FASTA/matrix: pwm_w0.png + pwm_w0.tsv (one panel per w in W_VALUES, e.g. pwm_w0_vs_w1.png for both) and
position_vs_score.png (best-site score vs relative position, one panel per w).
With both scanners: OUT_ROOT/<scanner>/... plus scanner_comparison/<fasta>/<matrix>_fimo_vs_custom.png and
scanner_comparison.tsv. At the top: summary.tsv and <OUT_ROOT>.zip.

Usage (from the repository folder):   python -u origin_scan.py                 # FIMO, w = 0, data/combos.tsv
                                      python -u origin_scan.py --help          # all options
"""
# ============================================================================= settings
# Defaults reproduce the published analysis (FIMO, w = 0). Every setting can be changed on the command line.
COMBOS_TSV = "data/combos.tsv"   # table of FASTA x PWM pairs (columns: fasta, matrix); paths relative to the table
COMBOS = None                    # or a dict {fasta: [pwm, ...]} set programmatically; overrides COMBOS_TSV
PROTEIN_SCANNERS = ("fimo",)     # scanners to run, each on every combo: "fimo" = MEME Suite FIMO, "pwm" = built-in PWM
                                 # scanner (residue shuffles, p_S, shuffle FDR cutoff). With both, outputs go to
                                 # OUT_ROOT/<scanner>/ and OUT_ROOT/scanner_comparison/ holds FIMO-vs-custom plots.
PROTEIN_SCANNER = "fimo"         # scanner of the run in progress (set by main from PROTEIN_SCANNERS)
FIMO_BIN       = "fimo"          # FIMO executable (MEME Suite >= 5); only used when PROTEIN_SCANNER = "fimo"
MOTIF_PSEUDO   = 0.1             # FIMO --motif-pseudo (its default)
CALL_RULE      = "fdr"           # FIMO mode: "fdr" = BH q < FDR_ALPHA on per-protein p | "tool_default" = best site p < FIMO_SITE_P
FIMO_SITE_P    = 1e-4            # FIMO's default reporting threshold, used by CALL_RULE = "tool_default"
W_VALUES       = (0.0,)          # chemical-class smoothing: 0 = matrix as given, 1 = class members score equally
CUTOFF_METHOD  = "fdr"           # "pwm" scanner: "fdr" (default) or "estimated"
FDR_ALPHA      = 0.10            # FDR level (FIMO: BH q threshold; "pwm" scanner: tree-free FDR cutoff)
P_S_MAX        = 0.05            # "pwm" scanner: a protein needs p_S < P_S_MAX as well as score >= cutoff
PRECHECK_ALPHA = 0.01            # deep-origin pre-check: binomial p vs chance required on BOTH sides of a backbone split
PRECHECK_N_SPLITS = 5            # backbone splits tested, from the root (404.2, 383.5, 326.0, 277.2, 235.1 Myr on the 332-species tree)
STOP_RULE      = "A2"            # "A2" (two empty rings in a row), "A" (first empty ring), "B" (Fisher p gets worse)
OUT_ROOT       = "origin_scan"
METADATA_CSV   = "data/tree/332_genomes_metadata_w_subclades.csv"
TREE_NWK       = "data/tree/332_2408OGs_time-calibrated_phylogeny_species-names_updated.newick"
N_SHUFFLES, STAGE2_SHUFFLES, STAGE2_MAX_EXCEED, SEED = 1000, 10000, 1, 20261027
GRID_STEP      = 0.05            # bits, cutoff grid for the FDR rule
MAX_WALK_PANELS     = 60         # carrier-walk figure: at most this many panels (origin callers first)
MAX_OUTSIDE_LABELS  = 15         # tree panel a: label at most this many carriers outside the zoom
ZOOM_MIN_TIPS, ZOOM_MAX_TIPS = 40, 130
CHEM_CLASSES   = ("AVLIMG", "FWY", "KRH", "DE", "ST", "NQ", "P", "C")   # w = 1 classes (G with the hydrophobics)
MIN_GROUP_VOTES = 2              # a group on a walk needs at least this many votes to pass the clade test
CHECK_ONLY     = False           # True (--check-inputs): validate inputs and FIMO, write nothing, exit
# screen settings (TAU_VOTES, STRAIN_MYR, PARALOGS, CHANCE, pass rule) come from target_clade_screen.py
# =============================================================================
import io, json, os, re, subprocess, sys, tempfile, time, zipfile, zlib
import numpy as np, pandas as pd
from scipy.stats import binom
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import pwm_scan as pws
import protein_to_per_sequence as PT
import clade_presence as cpt
import target_clade_screen as tcs
import matplotlib; matplotlib.use("Agg")
import matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

VERSION = "1.0.0"
AA = list(pws.AA20); ORD = [a for cl in pws.CHEM_CLASSES for a in cl]
FOC, AMB, GREY = "#1f5fa8", "#c77c02", "0.35"
LAB = {}                          # figure labels, set per run in run_one
LAB_BY_SCANNER = {"pwm": dict(score="best-window score (bits)"), "fimo": dict(score="FIMO best-site score (bits)")}
ORIGIN_COLS = [FOC, AMB, "#2a9d8f", "#7b4ea3", "#b5651d", "#4d4d4d"]
AA_COLORS = {"P": "#000000",                                                     # logo colours (user scheme)
             "G": "#666666", "A": "#666666", "V": "#666666", "L": "#666666", "I": "#666666", "M": "#666666",
             "C": "#ffd103", "S": "#ff9203", "T": "#ff9203", "N": "#c2c0c0", "Q": "#c2c0c0",
             "F": "#db1414", "Y": "#db1414", "W": "#db1414", "E": "#326adb", "D": "#326adb",
             "K": "#008000", "R": "#008000", "H": "#008000", "B": "#666666", "Z": "#666666", "X": "#666666"}
mpl.rcParams.update({"font.size": 7, "axes.titlesize": 8, "axes.labelsize": 8, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
                     "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False, "savefig.dpi": 300})


MODEL_SPECIES = ("Saccharomyces_cerevisiae", "Candida_albicans", "Kluyveromyces_lactis", "Candida_glabrata", "Komagataella_phaffii",
                 "Yarrowia_lipolytica", "Lachancea_kluyveri", "Debaryomyces_hansenii", "Scheffersomyces_stipitis", "Lipomyces_starkeyi")


def describe_origin(o, tree_tips, majc, state, order, n_examples=4):
    """-> (major clades in the origin clade, a few carrier species). Partly covered major clades carry 'n/N spp.'."""
    tips = set(o["tips"])
    if o.get("is_root") or parent_free(o, tree_tips):
        clades = "all major clades (root)"
    else:
        tot = pd.Series([majc.get(t, "?") for t in tree_tips]).value_counts()
        ins = pd.Series([majc.get(t, "?") for t in tips]).value_counts()
        clades = "; ".join(f"{k} (all {v})" if v == tot.get(k, v) else f"{k} ({v}/{tot.get(k, v)} spp.)" for k, v in ins.items())
    car = sorted([t for t in tips if state.get(t) == "motif"], key=lambda t: order.get(t, 0))
    pick = [t for t in MODEL_SPECIES if t in car]
    seen = {t.split("_")[0] for t in pick}
    by_gen = [t for t in car if t.split("_")[0] not in seen and not seen.add(t.split("_")[0])]
    k = max(0, n_examples - len(pick))
    if k and by_gen:
        idx = np.unique(np.linspace(0, len(by_gen) - 1, min(k, len(by_gen))).round().astype(int))
        pick += [by_gen[i] for i in idx]
    rest = [t for t in car if t not in pick]                       # few genera: top up from the remaining carriers
    if len(pick) < n_examples and rest:
        idx = np.unique(np.linspace(0, len(rest) - 1, min(n_examples - len(pick), len(rest))).round().astype(int))
        pick += [rest[i] for i in idx]
    pick = sorted(pick[:n_examples], key=lambda t: order.get(t, 0))
    ex = ", ".join(abbr(t) for t in pick) + (f" (+{len(car) - len(pick)} more carriers)" if len(car) > len(pick) else "")
    return clades, ex


def parent_free(o, tree_tips):
    return len(o["tips"]) >= len(tree_tips)


def abbr(s):
    p = s.split("_"); b = p[0][0] + ". " + (p[1] if len(p) > 1 else "")
    return b + (" v. " + p[p.index("var.") + 1] if "var." in p else "")


def stem(path):
    return os.path.splitext(os.path.basename(path))[0]


# ----------------------------------------------------------------------------- 1. scan
def build_logodds(mpath, recs_bg, w):
    probs, ic, kept = pws.read_information_matrix(mpath)
    if w:
        probs = pws.smooth_chemical(probs, recs_bg, w=w)
    return probs, ic, kept, pws.probs_to_logodds(probs, pws.depth_from_ic(ic), recs_bg)


def scan(recs, bg, mpath, w, gene):
    """Same statistic, shuffles and seeds as protein_to_per_sequence.py; also returns the shuffle maxima."""
    probs, ic, kept, lo = build_logodds(mpath, bg, w)
    wi = np.rint(lo * pws.SCORE_SCALE).astype(np.int64); L = wi.shape[0]
    pmf, off = pws.null_score_pmf(lo, bg); tail = np.cumsum(pmf[::-1])[::-1]
    PT.GENE = gene; PT.CHUNK = 1000
    rows, nulls = [], {}
    for header, seq in recs.items():
        entry_id, loc, g, species = PT.parse_header(header)
        code = np.array([PT._IDX.get(c, -1) for c in seq], dtype=np.int64)
        base = dict(gene=g, entry_id=entry_id, entry_gene=entry_id, locus_indicator=loc, species=species, length=len(seq))
        nwin = len(seq) - L + 1
        std = code >= 0
        valid = np.array([std[k:k + L].all() for k in range(max(nwin, 0))], dtype=bool)
        if nwin <= 0 or not valid.any():
            rows.append(dict(base, n_windows_scorable=0, status="no_scorable_windows")); continue
        s = PT.window_scores(code, wi); sv = np.where(valid, s, np.iinfo(np.int64).min)
        j = int(np.argmax(sv)); obs = int(sv[j]); n = int(valid.sum())
        rng = np.random.default_rng([SEED, zlib.crc32(entry_id.encode())]); sp_ = np.flatnonzero(std)
        R = PT.best_after_shuffle(code, sp_, valid, wi, N_SHUFFLES, rng)
        if int((R >= obs).sum()) <= STAGE2_MAX_EXCEED and STAGE2_SHUFFLES > 0:
            R = np.concatenate([R, PT.best_after_shuffle(code, sp_, valid, wi, STAGE2_SHUFFLES, rng)])
        n_ex, B = int((R >= obs).sum()), len(R)
        k = obs - off; pw = float(tail[k]) if 0 <= k < tail.size else (1.0 if k < 0 else 0.0)
        rows.append(dict(base, n_windows_scorable=n, n_windows_skipped=nwin - n, best_start=j + 1,
                         best_rel_position=round((j + L / 2) / len(seq), 4), best_site=seq[j:j + L],
                         best_score_bits=obs / pws.SCORE_SCALE, best_p_window=pw, p_S=(1 + n_ex) / (B + 1),
                         p_S_sidak=1.0 - (1.0 - pw) ** n, n_exceed=n_ex, n_shuffles=B, status="ok"))
        nulls[entry_id] = R / pws.SCORE_SCALE
    t = pd.DataFrame(rows)
    man = dict(scanner="origin_scan.py", version=VERSION, alphabet="protein", matrix=os.path.basename(mpath), w=w,
               width=int(L), kept_matrix_rows=[int(i) for i in np.flatnonzero(kept)], background=dict(zip(AA, map(float, bg))),
               top_score=float(wi.max(1).sum() / pws.SCORE_SCALE),
               null_tail=dict(score_scale=pws.SCORE_SCALE, offset=int(off), tail=[float(x) for x in tail]),
               n_shuffles=N_SHUFFLES, stage2_shuffles=STAGE2_SHUFFLES, seed=SEED)
    return t, nulls, man


# ----------------------------------------------------------------------------- 1b. FIMO scanner (PROTEIN_SCANNER = "fimo")
MEME_AA = "ACDEFGHIKLMNPQRSTVWY"


def write_meme(probs, ic, bg, name, path):
    """MEME-format letter-probability motif. Same probabilities the custom scanner uses (after w smoothing);
    nsites = median implied column depth; background = the FASTA composition (read by FIMO via --bfile --motif--)."""
    nsites = max(1, int(round(float(np.median(pws.depth_from_ic(ic))))))
    col = [AA.index(a) for a in MEME_AA]; b = np.asarray(bg)[col]; P = np.asarray(probs)[:, col]
    with open(path, "w") as f:
        f.write(f"MEME version 4\n\nALPHABET= {MEME_AA}\n\nBackground letter frequencies\n")
        f.write(" ".join(f"{a} {x:.6f}" for a, x in zip(MEME_AA, b / b.sum())) + "\n\n")
        f.write(f"MOTIF {name}\nletter-probability matrix: alength= 20 w= {P.shape[0]} nsites= {nsites} E= 0\n")
        for row in P: f.write(" ".join(f"{x:.6f}" for x in row / row.sum()) + "\n")
    return nsites


def fimo_logodds(probs, ic, bg):
    """FIMO's scoring matrix as documented: counts = p * nsites, pseudocount MOTIF_PSEUDO spread by background,
    score = log2(p' / background). For reporting only; FIMO computes its own."""
    N = max(1, int(round(float(np.median(pws.depth_from_ic(ic)))))); b = np.asarray(bg)[None, :]
    pp = (np.asarray(probs) * N + MOTIF_PSEUDO * b) / (N + MOTIF_PSEUDO)
    return np.log2(pp / b), N


def bh(p):
    p = np.asarray(p, float); n = len(p)
    if n == 0: return p
    o = np.argsort(p); q = p[o] * n / np.arange(1, n + 1); q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n); out[o] = np.minimum(q, 1.0); return out


def scan_fimo(recs, bg, mpath, w, gene, outdir):
    """Scan with FIMO -> per_sequence table in the same layout as scan(), plus FIMO columns."""
    probs, ic, kept, lo = build_logodds(mpath, bg, w); L = probs.shape[0]
    name = f"{stem(mpath)}_w{w:g}"; meme = os.path.join(outdir, f"{name}.meme"); nsites = write_meme(probs, ic, bg, name, meme)
    fl, _ = fimo_logodds(probs, ic, bg)
    PT.GENE = gene; ids = {}
    with tempfile.TemporaryDirectory() as td:
        fa = os.path.join(td, "in.fasta")
        with open(fa, "w") as f:
            for i, (h, seq) in enumerate(recs.items()):
                ids[f"s{i}"] = h; f.write(f">s{i}\n{seq}\n")
        cmd = [FIMO_BIN, "--text", "--thresh", "1", "--bfile", "--motif--", "--motif-pseudo", str(MOTIF_PSEUDO), "--verbosity", "1", meme, fa]
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode != 0: raise RuntimeError(f"FIMO failed: {res.stderr[-500:]}")
    F = pd.read_csv(io.StringIO(res.stdout), sep="\t")
    npos = F.groupby("sequence_name").size()
    best = F.sort_values(["p-value", "score"], ascending=[True, False]).drop_duplicates("sequence_name").set_index("sequence_name")
    rows = []
    for sid, h in ids.items():
        entry_id, loc, g, species = PT.parse_header(h); seq = recs[h]
        base = dict(gene=g, entry_id=entry_id, entry_gene=entry_id, locus_indicator=loc, species=species, length=len(seq))
        if sid not in best.index:
            rows.append(dict(base, n_windows_scorable=0, status="no_scorable_windows")); continue
        b = best.loc[sid]; n = int(npos[sid]); pb = float(b["p-value"])
        pp = 1.0 if pb >= 1 else float(-np.expm1(n * np.log1p(-pb)))
        rows.append(dict(base, n_windows_scorable=n, n_windows_skipped=max(len(seq) - L + 1 - n, 0), best_start=int(b["start"]),
                         best_rel_position=round((int(b["start"]) - 1 + L / 2) / len(seq), 4), best_site=b["matched_sequence"],
                         best_score_bits=float(b["score"]), p_site_best=pb, p_protein=pp, p_S=pp, status="ok"))
    t = pd.DataFrame(rows); okm = t.status == "ok"
    t.loc[okm, "q_protein"] = bh(t.loc[okm, "p_protein"].values)
    t.loc[okm, "call_fimo_default"] = t.loc[okm, "p_site_best"] < FIMO_SITE_P
    ver = subprocess.run([FIMO_BIN, "--version"], capture_output=True, text=True).stdout.strip()
    pmf, off = pws.null_score_pmf(fl, bg); tail = np.cumsum(pmf[::-1])[::-1]       # exact window null of FIMO's matrix (used by clade_presence)
    man = dict(scanner="fimo", fimo_version=ver, fimo_command=" ".join(cmd[:-2] + [os.path.basename(meme), "<fasta>"]), version=VERSION,
               alphabet="protein", matrix=os.path.basename(mpath), w=w, width=int(L), kept_matrix_rows=[int(i) for i in np.flatnonzero(kept)],
               background=dict(zip(AA, map(float, bg))), nsites=nsites, motif_pseudo=MOTIF_PSEUDO, top_score=float(fl.max(1).sum()),
               unseen_residue_floor_bits=float(fl.min()), call_rule=CALL_RULE,
               null_tail=dict(score_scale=pws.SCORE_SCALE, offset=int(off), tail=[float(x) for x in tail]), fimo_site_p=FIMO_SITE_P,
               p_S_note="FIMO mode: p_S = per-protein p = 1-(1-p_best)^n_positions (Sidak of FIMO's best-site p), not a shuffle p")
    return t, man


def plot_fimo_calls(t, title, out_png):
    ok = t[t.status == "ok"].sort_values("best_score_bits", ascending=False).reset_index(drop=True)
    called = (ok.q_protein < FDR_ALPHA) if CALL_RULE == "fdr" else (ok.p_site_best < FIMO_SITE_P)
    below = (ok.p_protein < P_S_MAX) & ~called
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 3.8), gridspec_kw=dict(wspace=0.3))
    N = int(min(len(ok), max(60, called.sum() + below.sum() + 20)))
    x = np.arange(1, len(ok) + 1)
    a1.plot(x[:N], ok.best_score_bits[:N], color="0.7", lw=0.8, zorder=1)
    for m, (fc, ec, lab) in [(~called & ~below, ("#d2d2d2", "#d2d2d2", f"per-protein p ≥ {P_S_MAX:g}")), (below, ("white", "0.3", f"per-protein p < {P_S_MAX:g}, not called")), (called, ("k", "k", "motif called"))]:
        mm = m.values[:N]; a1.scatter(x[:N][mm], ok.best_score_bits[:N][mm], s=14, facecolor=fc, edgecolor=ec, lw=0.7, zorder=3, label=f"{lab} ({int(m.sum())})")
    a1.set_xlabel(f"rank of the protein's FIMO best-site score (top {N} of {len(ok)})"); a1.set_ylabel("FIMO best-site score (bits)")
    a1.set_title("Ranked FIMO best-site scores", loc="left"); a1.legend(fontsize=6.5, loc="lower left")
    qs = np.sort(ok.q_protein.values); a2.plot(np.arange(1, len(qs) + 1), -np.log10(np.clip(qs, 1e-300, 1)), color=FOC, lw=1.2)
    a2.axhline(-np.log10(FDR_ALPHA), color="0.3", ls="--", lw=0.8); a2.text(len(qs) * 0.98, -np.log10(FDR_ALPHA) + 0.15, f"q = {FDR_ALPHA:g}", ha="right", fontsize=6.5)
    a2.set_xlabel("proteins ranked by q"); a2.set_ylabel("-log10 q (BH on per-protein p)"); a2.set_title("Per-protein FIMO q-values", loc="left")
    fig.suptitle(title, x=0.01, ha="left", y=1.02, fontsize=8.5); fig.savefig(out_png, bbox_inches="tight"); plt.close(fig)


# ----------------------------------------------------------------------------- 2. cutoffs
def fdr_curve(t, nulls):
    ok = t[t.status == "ok"]; obs = ok.best_score_bits.values; nl = [nulls[e] for e in ok.entry_id]
    grid = np.round(np.arange(np.floor(obs.min()), obs.max() + GRID_STEP, GRID_STEP), 2)
    srt = [np.sort(x) for x in nl]
    O = np.array([(obs >= g - 1e-9).sum() for g in grid])
    E0 = np.array([sum(1.0 - np.searchsorted(x, g - 1e-9) / len(x) for x in srt) for g in grid])
    m = O > 0
    df = pd.DataFrame(dict(cutoff_bits=grid[m], proteins_at_or_above=O[m], expected_by_chance=E0[m], FDR=E0[m] / O[m]))
    df["FDR_worst_at_or_above"] = np.maximum.accumulate(df.FDR.values[::-1])[::-1]
    return df


def fdr_cutoff(curve, alpha):
    ok = curve[curve.FDR_worst_at_or_above <= alpha]
    return float(ok.cutoff_bits.min()) if len(ok) else float("inf")


def estimated_cutoff(scores):
    y = np.sort(np.asarray(scores))[::-1]; y = y[: max(3, int(np.ceil(len(y) / 2)))]
    x = np.arange(len(y)) / (len(y) - 1); yn = (y - y.min()) / (y.max() - y.min())
    return float(np.round(y[int(np.argmax((1 - x) - yn))], 2))


# ----------------------------------------------------------------------------- 3. walks
class Walker:
    def __init__(self, tree, age, sp_gene, order, vote):
        self.tree, self.age, self.d, self.order, self.vote = tree, age, sp_gene, order, vote
        self.present = dict(zip(sp_gene.tip, sp_gene.present))
        self.by_name = {t.name: t for t in tree.get_terminals()}
        self.parent = {id(ch): n for n in tree.find_clades(order="preorder") for ch in n.clades}
        self.cache = {}

    def nodes(self, tip):
        path = ([self.tree.root] + self.tree.get_path(self.by_name[tip]))[::-1]
        i0 = max(i for i, n in enumerate(path) if self.age[n] <= tcs.TAU_VOTES + 1e-9)
        return path[i0:]

    def groups(self, nodes):
        T = {}
        for k, n in enumerate(nodes):
            p = self.parent.get(id(n))
            tips = frozenset(t.name for t in n.get_terminals())
            T[f"N{k:03d}"] = dict(tips=tips, sister=(frozenset(t.name for t in p.get_terminals()) - tips) if p else frozenset(),
                                  crown=self.age[n], stem=self.age[p] if p else np.nan)
        return T

    def walk(self, tip):
        if tip in self.cache: return self.cache[tip]
        nodes = self.nodes(tip)
        R = tcs.screen(self.d, self.tree, self.age, self.groups(nodes), self.vote, self.order).sort_values("target").reset_index(drop=True)
        rings = tcs.lineage_rings(self.tree, self.age, tip, tcs.TAU_VOTES)
        R["ring_sites"] = [sum(1 for t in tips if self.present.get(t)) for _, tips in rings]
        one = R.votes_in < MIN_GROUP_VOTES          # a single vote cannot beat chance (1/1 gives binomial p = CHANCE)
        R.loc[one & R.passes, "label"] = "single_vote"; R.loc[one, "passes"] = False
        self.cache[tip] = (R, nodes); return R, nodes

    def stop(self, R):
        p = R.p_in_vs_out.values; e = R.ring_sites.values == 0; n = len(R)
        if STOP_RULE == "A2": return next((k - 2 for k in range(2, n) if e[k] and e[k - 1]), n - 1)
        if STOP_RULE == "A": return next((k - 1 for k in range(1, n) if e[k]), n - 1)
        if STOP_RULE == "B": return next((k - 1 for k in range(1, n) if not (p[k] < p[k - 1])), n - 1)
        raise ValueError(STOP_RULE)

    def call(self, tip):
        R, nodes = self.walk(tip); s = self.stop(R)
        sub = R.iloc[:s + 1]; ok = sub[sub.passes & sub.p_in_vs_out.notna()]
        return s, (int(ok.p_in_vs_out.idxmin()) if len(ok) else None)

    def origins(self, carriers):
        cs = {}
        for c in carriers:
            s, b = self.call(c)
            if b is None: continue
            R, nodes = self.walk(c); n = nodes[b]
            cs.setdefault(id(n), dict(node=n, crown=R.crown_age_myr[b], stem=R.stem_age_myr[b], votes_in=int(R.votes_in[b]),
                                      sites_in=int(R.sites_in[b]), votes_out=int(R.votes_out[b]), sites_out=int(R.sites_out[b]),
                                      p_fisher=float(R.p_in_vs_out[b]), p_in_chance=float(R.p_in_chance[b]), label=R.label[b],
                                      callers=[]))["callers"].append(c)
        kept = []
        for x in sorted(cs.values(), key=lambda x: x["p_fisher"]):
            tx = {t.name for t in x["node"].get_terminals()}
            hit = next((k for k in kept if tx <= k["tips"] or k["tips"] <= tx), None)
            if hit: hit["absorbed"] += x["callers"]; continue
            kept.append(dict(x, tips=tx, absorbed=[]))
        return kept


# ----------------------------------------------------------------------------- 2b. deep-origin pre-check
def deep_precheck(tree, age, sp, vote, majc):
    """Backbone splits from the root (following the larger daughter). Returns (table, origin dict or None)."""
    present = dict(zip(sp.tip, sp.present)); F = frozenset(present)
    parent = {id(ch): n for n in tree.find_clades(order="preorder") for ch in n.clades}
    def side(tips):
        T = tips & F
        V, K = tcs.vote_counts(T, present, vote) if T else (0, 0)
        return K, V, (float(binom.sf(K - 1, V, tcs.CHANCE)) if V else np.nan)
    def name(tips):
        m = pd.Series([majc.get(t, "?") for t in tips]).value_counts()
        return " + ".join(m.index) if len(m) <= 2 else f"{len(tips)}-tip clade ({len(m)} major clades)"
    rows, nodes, n = [], [], tree.root
    for k in range(PRECHECK_N_SPLITS):
        if n.is_terminal(): break
        kids = sorted(n.clades, key=lambda c: -c.count_terminals()); big = kids[0]
        tb = frozenset(t.name for t in big.get_terminals()); ts = frozenset(t.name for c in kids[1:] for t in c.get_terminals())
        Kb, Vb, pb = side(tb); Ks, Vs, p_s = side(ts)
        both = bool(Vb and Vs and pb <= PRECHECK_ALPHA and p_s <= PRECHECK_ALPHA)
        rows.append(dict(split=k + 1, split_myr=round(age[n], 1), small_side=name(ts), small_sites=Ks, small_votes=Vs, p_small_vs_chance=p_s,
                         big_side_tips=len(tb), big_sites=Kb, big_votes=Vb, p_big_vs_chance=pb, both_sides_enriched=both, alpha=PRECHECK_ALPHA))
        nodes.append(n); n = big
    T = pd.DataFrame(rows)
    hit = next((i for i, r in enumerate(rows) if r["both_sides_enriched"]), None)
    T["deepest_flagged"] = [i == hit for i in range(len(rows))]
    if hit is None: return T, None
    n, r = nodes[hit], rows[hit]; p = parent.get(id(n))
    tips = {t.name for t in n.get_terminals()}; IN = frozenset(tips) & F; OUT = F - IN
    Vi, Ki = tcs.vote_counts(IN, present, vote); Vo, Ko = tcs.vote_counts(OUT, present, vote) if OUT else (0, 0)
    return T, dict(node=n, crown=round(float(age[n]), 1), stem=round(float(age[p]), 1) if p is not None else np.nan, votes_in=Vi, sites_in=Ki, votes_out=Vo, sites_out=Ko,
                   p_fisher=np.nan, p_in_chance=float(binom.sf(Ki - 1, Vi, tcs.CHANCE)), label="deep_origin_precheck", callers=[], absorbed=[],
                   tips=tips, precheck=r, is_root=p is None)


# ----------------------------------------------------------------------------- figures
def pwm_scoring_matrix(mpath, bg, w, scanner):
    """-> (probs, ic, log-odds the scanner scores with, ceiling bits). FIMO: its documented scoring matrix
    (fimo_logodds; nsites = median implied depth, --motif-pseudo); "pwm": the built-in scanner's log-odds."""
    probs, ic, kept, lo = build_logodds(mpath, bg, w)
    if scanner == "fimo":
        lo, _ = fimo_logodds(probs, ic, bg); ceil_ = float(lo.max(1).sum())
    else:
        ceil_ = float(np.rint(lo * 100).max(1).sum() / 100)
    return probs, ic, lo, ceil_


def plot_pwm(mpath, bg, out_png, out_tsv, scanner=None, w_values=None):
    """Logo (what the matrix asserts) above a log-odds heatmap (what each residue scores), one column per w.
    The heatmap shows the scoring matrix of the scanner in use (FIMO's pseudocounts differ from the built-in one)."""
    try:
        import logomaker as lm
    except ImportError:
        print("   logomaker not installed - PWM figure skipped"); return
    scanner = scanner or PROTEIN_SCANNER; ws = list(W_VALUES if w_values is None else w_values)
    mats = [pwm_scoring_matrix(mpath, bg, w, scanner) for w in ws]
    L = mats[0][0].shape[0]; xs = np.arange(1, L + 1); n = len(ws)
    vmax = float(np.ceil(max(np.abs(m[2]).max() for m in mats)))
    cnorm = mpl.colors.TwoSlopeNorm(vmin=-vmax, vcenter=0, vmax=vmax); cmap = mpl.colormaps["RdBu_r"]
    fig = plt.figure(figsize=(1.0 + 5.25 * n, 8.6))
    gs = fig.add_gridspec(2, n + 1, height_ratios=[1, 2.6], width_ratios=[1] * n + [0.045], hspace=0.12, wspace=0.12)
    rows = []; sc_lab = "FIMO" if scanner == "fimo" else "built-in PWM scanner"
    for j, (w, (pr, ic, lo, ceil_)) in enumerate(zip(ws, mats)):
        info = pd.DataFrame(pr * ic[:, None], columns=AA, index=xs)
        axl = fig.add_subplot(gs[0, j]); lm.Logo(info, ax=axl, color_scheme=AA_COLORS)
        axl.set_xlim(0.5, L + 0.5); axl.set_ylim(0, max(4.0, float(info.sum(1).max()) * 1.05)); axl.set_xticks(xs); axl.set_xticklabels([])
        what = "input matrix as scanned" if w == 0 else ("chemically similar residues score equally" if w == 1 else "chemical-class smoothing")
        axl.set_title(f"w = {w:g}: {what} (ceiling {ceil_:.2f} bits)", loc="left")
        if j == 0: axl.set_ylabel("information (bits)", labelpad=8)
        else: axl.tick_params(labelleft=False)
        axh = fig.add_subplot(gs[1, j]); M = pd.DataFrame(lo, columns=AA, index=xs)[ORD].T.values
        axh.imshow(M, cmap=cmap, norm=cnorm, aspect="auto", extent=(0.5, L + 0.5, len(ORD) - 0.5, -0.5))
        fs = 5.2 if L <= 12 else 4.2
        for r_ in range(len(ORD)):
            for c_ in range(L):
                axh.text(c_ + 1, r_, f"{M[r_, c_]:.1f}", ha="center", va="center", fontsize=fs, color="white" if abs(M[r_, c_]) > 0.55 * vmax else "0.15")
        b = 0
        for cl in pws.CHEM_CLASSES[:-1]:
            b += len(cl); axh.axhline(b - 0.5, color="k", lw=0.8)
        axh.set_xticks(xs); axh.set_xlabel("motif position (gaps closed)"); axh.set_yticks(range(len(ORD)))
        if j == 0:
            axh.set_yticklabels(ORD, family="monospace"); axh.set_ylabel("residue (grouped by chemical class)", labelpad=34)
            b = 0
            for cl in pws.CHEM_CLASSES:
                axh.text(-0.07, b + (len(cl) - 1) / 2, cl if len(cl) > 1 else "", ha="right", va="center", fontsize=6, color="0.4",
                         transform=mpl.transforms.blended_transform_factory(axh.transAxes, axh.transData)); b += len(cl)
        else:
            axh.set_yticklabels([])
        for s in axh.spines.values(): s.set_visible(True)
        for i in range(L):
            for a_i, a in enumerate(AA):
                rows.append(dict(w=w, position=i + 1, residue=a, probability=round(pr[i, a_i], 6),
                                 information_bits=round(info.iloc[i, a_i], 6), logodds_bits=round(lo[i, a_i], 4), scanner=scanner))
    cax = fig.add_subplot(gs[1, n]); fig.colorbar(mpl.cm.ScalarMappable(norm=cnorm, cmap=cmap), cax=cax).set_label(f"log-odds score per residue, {sc_lab} (bits; 0 = background)")
    if n == 1:
        sup = f"{stem(mpath)} (w = {ws[0]:g})\nlogo = what the matrix asserts; heatmap = what each residue scores ({sc_lab})"
    else:
        sup = (f"{stem(mpath)}: input PWM (w = 0) and its chemical-class conversion(s). Logo = what the matrix asserts; "
               f"heatmap = what each residue scores ({sc_lab})")
    fig.suptitle(sup, x=0.06, ha="left", y=0.965 if n == 1 else 0.95, fontsize=8.5)
    fig.savefig(out_png, bbox_inches="tight"); plt.close(fig)
    pd.DataFrame(rows).to_csv(out_tsv, sep="\t", index=False)


def pwm_figure_name(w_values=None):
    return "pwm_" + "_vs_".join(f"w{w:g}" for w in (W_VALUES if w_values is None else w_values))


def plot_cutoff(t, curve, cuts, used, title, out_png):
    ok = t[t.status == "ok"].sort_values("best_score_bits", ascending=False).reset_index(drop=True)
    N = min(len(ok), max(60, int((ok.best_score_bits >= min(c for c in cuts.values() if np.isfinite(c)) - 1e-9).sum()) + 15))
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 3.9), gridspec_kw=dict(width_ratios=[1.15, 1]))
    sub = ok.head(N); r = np.arange(1, N + 1)
    cat = np.where(sub.p_S >= P_S_MAX, 0, np.where(sub.best_score_bits >= used - 1e-9, 2, 1))
    a1.plot(r, sub.best_score_bits, color="0.75", lw=0.8, zorder=1)
    for k, (c, lab) in enumerate([("#d2d2d2", f"p_S ≥ {P_S_MAX:g}"), ("white", f"p_S < {P_S_MAX:g}, below the cutoff in use"), ("k", "motif called")]):
        m = cat == k
        a1.scatter(r[m], sub.best_score_bits[m], s=14, color=c, edgecolor="0.4" if k == 1 else "none", lw=0.7, zorder=3, label=f"{lab} ({m.sum()})")
    for nm, v in cuts.items():
        if not np.isfinite(v): continue
        inuse = abs(v - used) < 1e-9
        a1.axhline(v, color=FOC if inuse else "0.5", lw=1.1 if inuse else 0.8, ls="-" if inuse else "--")
        a1.text(N, v + 0.3, f"{nm}: {v:g} bits" + ("  (in use)" if inuse else ""), ha="right", va="bottom", fontsize=6.5, color=FOC if inuse else "0.35")
    a1.set_xlabel(f"rank of the protein's best-window score (top {N} of {len(ok)})"); a1.set_ylabel("best-window score (bits)")
    a1.set_title("Ranked best-window scores", loc="left"); a1.legend(fontsize=6.5, loc="lower left")
    a2.plot(curve.cutoff_bits, curve.FDR, color="0.65", lw=0.9, label="estimated FDR at the cutoff")
    a2.plot(curve.cutoff_bits, curve.FDR_worst_at_or_above, color=FOC, lw=1.5, label="worst FDR at that cutoff or any stricter one")
    a2.axhline(FDR_ALPHA, color="0.3", lw=0.7, ls="--"); a2.text(curve.cutoff_bits.min() + 0.2, FDR_ALPHA + 0.01, f"α = {FDR_ALPHA:.0%}", fontsize=6.5, color="0.3", va="bottom")
    if np.isfinite(cuts["FDR cutoff"]): a2.axvline(cuts["FDR cutoff"], color=FOC, lw=0.9, ls="--")
    if np.isfinite(cuts["estimated score cutoff"]): a2.axvline(cuts["estimated score cutoff"], color="0.5", lw=0.8, ls=":")
    a2.set_ylim(0, 0.7); a2.set_xlabel("candidate score cutoff (bits)"); a2.set_ylabel("expected chance proteins ÷ observed proteins ≥ cutoff")
    a2.set_title("Tree-free FDR (residue shuffles of each protein)", loc="left"); a2.legend(fontsize=6.5, loc="center right")
    fig.suptitle(title, x=0.01, ha="left", fontsize=8.5); fig.savefig(out_png, bbox_inches="tight"); plt.close(fig)


def plot_walks(W, carriers, origins, tipinfo, used, title, out_png):
    oc = {}
    for i, o in enumerate(origins):
        for c in o["callers"] + o["absorbed"]: oc[c] = i
    inside = {c: i for i, o in enumerate(origins) for c in carriers if c in o["tips"]}
    def key(c): return (oc.get(c, inside.get(c, 99)), 0 if c in oc else 1, -tipinfo[c]["score"])
    ordc = sorted(carriers, key=key)[:MAX_WALK_PANELS]
    nr = int(np.ceil(len(ordc) / 5)) or 1
    fig, axs = plt.subplots(nr, 5, figsize=(12.5, 2.05 * nr + 0.6), sharex=True, sharey=True, squeeze=False)
    for ax in axs.flat[len(ordc):]: ax.axis("off")
    ymax = 2.0
    for ax, c in zip(axs.flat, ordc):
        R, nodes = W.walk(c); s, b = W.call(c)
        x = R.crown_age_myr.values.astype(float); y = -np.log10(R.p_in_vs_out.values.astype(float)); ymax = max(ymax, np.nanmax(y))
        col = ORIGIN_COLS[oc[c] % len(ORIGIN_COLS)] if c in oc else ("#7fb0de" if c in inside else GREY)
        w_ = np.arange(len(x)) <= s; lab = R.label.values
        ax.plot(x, y, color="0.86", lw=0.9, zorder=1); ax.plot(x[w_], y[w_], color=col, lw=1.3, zorder=2)
        rest, brd = lab == "restricted", lab == "restricted_broad_background"; oth = ~(rest | brd)
        ax.scatter(x[oth], y[oth], s=9, facecolor="white", edgecolor="0.65", lw=0.6, zorder=3)
        ax.scatter(x[brd], y[brd], s=12, marker="s", facecolor="white", edgecolor=np.where(w_[brd], col, "0.7").tolist(), lw=0.8, zorder=3)
        ax.scatter(x[rest & ~w_], y[rest & ~w_], s=10, color="0.7", zorder=3); ax.scatter(x[rest & w_], y[rest & w_], s=12, color=col, zorder=4)
        ax.axvline(x[s], color="0.3", lw=0.7, ls=(0, (2, 2)), zorder=0)
        if b is not None: ax.scatter([x[b]], [y[b]], marker="*", s=80, color=col, edgecolor="k", lw=0.5, zorder=5)
        ax.axhline(-np.log10(0.05), color="0.6", lw=0.6, ls=":")
        ax.set_title(f"{abbr(c)} ({tipinfo[c]['score']:.1f})", loc="left", fontsize=7.5, style="italic", pad=3, color=col if col != "#7fb0de" else "#3d78b5")
        ax.set_xscale("function", functions=(lambda v: np.sqrt(np.maximum(v, 0)), np.square)); ax.set_xlim(-2, 410); ax.set_xticks([0, 25, 100, 200, 400])
    for ax in axs.flat: ax.set_ylim(-0.5, ymax * 1.08)
    for ax in axs[-1]: ax.set_xlabel("node age (Myr)")
    for ax in axs[:, 0]: ax.set_ylabel("−log10 Fisher p")
    h = [mpl.lines.Line2D([], [], color=ORIGIN_COLS[i % len(ORIGIN_COLS)], lw=1.4, marker="o", ms=3.5,
                          label=f"walk calls origin {i + 1}: {o['crown']:g}–{o['stem']:g} Myr ({o['sites_in']}/{o['votes_in']} votes)") for i, o in enumerate(origins)]
    h += [mpl.lines.Line2D([], [], color="#7fb0de", lw=1.4, label="carrier inside a called clade, its own walk makes no call"),
          mpl.lines.Line2D([], [], color=GREY, lw=1.4, label="carrier outside every called clade"),
          mpl.lines.Line2D([], [], marker="s", ls="", ms=4, mfc="white", mec="0.4", label="enriched, but outside above chance (does not pass)"),
          mpl.lines.Line2D([], [], marker="o", ls="", ms=4, color="0.4", label="group passes ('restricted')"),
          mpl.lines.Line2D([], [], marker="*", ls="", ms=9, color="0.5", mec="k", mew=0.5, label=f"call: smallest p before the {STOP_RULE} stop"),
          mpl.lines.Line2D([], [], color="0.3", lw=0.7, ls=(0, (2, 2)), label=f"{STOP_RULE} stop")]
    fig.legend(handles=h, loc="upper center", ncol=3, fontsize=6.8, bbox_to_anchor=(0.5, 0.0))
    shown = f" (first {len(ordc)} of {len(carriers)})" if len(carriers) > len(ordc) else ""
    fig.suptitle(f"{title}: walks from the {len(carriers)} carriers{shown}; title = species ({LAB['short']})", x=0.01, ha="left", y=1.0, fontsize=8.5)
    fig.subplots_adjust(hspace=0.5, wspace=0.08, top=1 - 0.5 / (2.05 * nr + 0.6), bottom=0.35 / (2.05 * nr + 0.6))
    fig.savefig(out_png, dpi=250, bbox_inches="tight"); plt.close(fig)


def plot_tree(tree, age, tipinfo, state, origins, used, hexc, majc, title, out_png):
    tips_all = tree.get_terminals(); yidx = {t.name: i for i, t in enumerate(tips_all)}
    parent = {id(ch): n for n in tree.find_clades(order="preorder") for ch in n.clades}
    ypos = {}
    def setpos(n, yl, store):
        if n.is_terminal(): store[id(n)] = yl[n.name]
        else:
            for ch in n.clades: setpos(ch, yl, store)
            store[id(n)] = np.mean([store[id(ch)] for ch in n.clades])
    setpos(tree.root, yidx, ypos)
    def draw(ax, root, store, lw):
        for n in root.find_clades(order="preorder"):
            if n is not root or parent.get(id(n)) is not None:
                p = parent.get(id(n))
                if p is not None: ax.plot([age[p], age[n]], [store[id(n)]] * 2, color="0.35", lw=lw, solid_capstyle="butt", zorder=2)
            if not n.is_terminal():
                ys = [store[id(ch)] for ch in n.clades]; ax.plot([age[n]] * 2, [min(ys), max(ys)], color="0.35", lw=lw, zorder=2)
    def mark(ax, store, ymap, lw_stem):
        for i, o in enumerate(origins):
            c = ORIGIN_COLS[i % len(ORIGIN_COLS)]; n = o["node"]; tl = [ymap[t] for t in o["tips"] if t in ymap]
            if not tl: continue
            if parent.get(id(n)) is not None: ax.add_patch(Rectangle((-2, min(tl) - 0.5), age[n] + 2, max(tl) - min(tl) + 1, color=c, alpha=0.15, lw=0, zorder=1))
            p = parent.get(id(n))
            if p is not None: ax.plot([age[p], age[n]], [store[id(n)]] * 2, color=c, lw=lw_stem, solid_capstyle="butt", zorder=4)
            ax.scatter([age[n]], [store[id(n)]], marker="*", s=90, color=c, edgecolor="k", lw=0.5, zorder=5)
    # zoom clade (panels b, c) only for origins called by the walks; no origin or a pre-check origin -> panel a alone
    full = bool(origins) and not any(o.get("precheck") for o in origins)
    if full:
        z = tree.common_ancestor([t for o in origins for t in o["tips"]])
        while z.count_terminals() < ZOOM_MIN_TIPS and parent.get(id(z)) is not None and parent[id(z)].count_terminals() <= ZOOM_MAX_TIPS:
            z = parent[id(z)]
        ztips = [t.name for t in z.get_terminals()]; zl = {t: i for i, t in enumerate(ztips)}; zy = {}; setpos(z, zl, zy)
    scores = [v["score"] for v in tipinfo.values()]
    snorm = mpl.colors.Normalize(min(-5, np.percentile(scores, 5)), max(scores)); gry = mpl.colors.LinearSegmentedColormap.from_list("g", mpl.colormaps["Greys"](np.linspace(0.12, 1, 256)))
    if full:
        fig = plt.figure(figsize=(13, 12.5)); gsx = fig.add_gridspec(1, 3, width_ratios=[1, 1.0, 0.32], wspace=0.16)
        a = fig.add_subplot(gsx[0]); b = fig.add_subplot(gsx[1]); c3 = fig.add_subplot(gsx[2], sharey=b)
    else:
        fig = plt.figure(figsize=(7.0, 12.5)); a = fig.add_subplot(111)
    draw(a, tree.root, ypos, 0.45); mark(a, ypos, yidx, 2.6)
    for t in yidx:
        y = yidx[t]; s = state.get(t, "no_ortholog")
        a.add_patch(Rectangle((-19, y - 0.5), -7, 1, color=hexc.get(t, "#cccccc"), lw=0, zorder=2))
        if s != "no_ortholog": a.add_patch(Rectangle((-9, y - 0.5), -8, 1, color=gry(snorm(tipinfo[t]["score"])), lw=0, zorder=2))
        if s == "motif": a.scatter([-5], [y], s=7, color="k", zorder=5)
        elif s == "below_cut": a.scatter([-5], [y], s=7, facecolor="white", edgecolor="k", lw=0.6, zorder=5)
        elif s == "no_ortholog": a.scatter([-5], [y], s=6, marker="x", color="0.6", lw=0.7, zorder=5)
    if full:
        zt = [yidx[t] for t in ztips]
    if full:
        a.add_patch(Rectangle((-30, min(zt) - 0.8), age[z] + 33, max(zt) - min(zt) + 1.6, fill=False, ec="0.2", lw=0.9, ls="--", zorder=6))
    if full:
        a.text(age[z] + 4, min(zt) - 1.5, "enlarged in b", fontsize=7, ha="left", va="bottom")
    runs, cur = [], None
    for t in tips_all:
        m_ = majc.get(t.name, "?")
        if cur and cur[0] == m_: cur[2] = yidx[t.name]
        else: cur = [m_, yidx[t.name], yidx[t.name]]; runs.append(cur)
    lab_y = []
    for m_, y0, y1 in runs:
        if y1 - y0 >= 4:
            a.text(-29, (y0 + y1) / 2, m_.replace("/", "/\n") if len(m_) > 22 else m_, fontsize=6.5, va="center", ha="left", color="0.15"); lab_y.append((y0 + y1) / 2)
    a.set_xlim(418, -185); a.set_ylim(len(tips_all) + 4, -2); a.set_yticks([]); a.spines["left"].set_visible(False)
    a.set_xticks([400, 300, 200, 100, 0]); a.set_xlabel("Myr ago")
    a.set_title(f"{'a  ' if full else ''}All {len(tips_all)} species (dots = motif called; grey column = {LAB['col']}; strip = major clade). {len(origins)} origin(s) called", loc="left")
    if full:
        draw(b, z, zy, 0.8); mark(b, zy, zl, 3.4)
        for t in ztips:
            y = zl[t]; s = state.get(t, "no_ortholog")
            b.add_patch(Rectangle((-6, y - 0.5), -4, 1, color=hexc.get(t, "#cccccc"), lw=0, zorder=2))
            if s == "motif": b.scatter([-3], [y], s=16, color="k", zorder=5)
            elif s == "below_cut": b.scatter([-3], [y], s=16, facecolor="white", edgecolor="k", lw=0.7, zorder=5)
            elif s == "no_ortholog": b.scatter([-3], [y], s=13, marker="x", color="0.6", lw=0.7, zorder=5)
            fs = 6 if len(ztips) <= 95 else 5
            b.text(-12, y, abbr(t), fontsize=fs, va="center", ha="left", style="italic", weight="bold" if s == "motif" else "normal", color="0.55" if s == "no_ortholog" else "k")
            if t in tipinfo:
                b.text(-84, y, tipinfo[t]["site"], fontsize=fs, va="center", ha="left", family="monospace", weight="bold" if s == "motif" else "normal", color="k" if s == "motif" else "0.5")
        b.text(-84, -1.0, "best window", fontsize=6.5, va="center", ha="left", color="0.3")
        for i, o in enumerate(origins):
            n = o["node"]
            if id(n) not in zy: continue
            p = parent.get(id(n)); c = ORIGIN_COLS[i % len(ORIGIN_COLS)]
            x0 = age[p] if p is not None else age[n]
            b.annotate(str(i + 1), (age[n], zy[id(n)]), xytext=(-6, -9), textcoords="offset points", fontsize=8, color=c, weight="bold", ha="center", zorder=7)
        b.set_xlim(age[z] + 6, -132); b.set_xticks([v for v in range(0, int(age[z]) + 1, 50)]); b.set_ylim(len(ztips), -1.5); b.set_yticks([]); b.spines["left"].set_visible(False); b.set_xlabel("Myr ago")
        b.set_title(f"b  The {age[z]:.1f} Myr clade (bold = motif called)\n    with each species' best-window peptide", loc="left")
        sc = np.array([tipinfo[t]["score"] if t in tipinfo else np.nan for t in ztips]); lo_ = np.floor(min(-15, np.nanmin(sc)))
        colb = ["k" if state.get(t) == "motif" else ("white" if state.get(t) == "below_cut" else "0.75") for t in ztips]
        c3.barh(range(len(ztips)), np.where(np.isnan(sc), 0, sc - lo_), left=lo_, color=colb, edgecolor=["k" if state.get(t) == "below_cut" else "none" for t in ztips], lw=0.6, height=0.7)
        if np.isfinite(used): c3.axvline(used, color=FOC, lw=1.0); c3.text(used + 0.6, -1.0, f"score cutoff {used:g} bits", fontsize=6.5, color=FOC, va="center")
        c3.axvline(0, color="0.6", lw=0.5, ls=":"); c3.set_xlim(lo_, np.nanmax(sc) + 3)
        c3.tick_params(axis="y", left=False, labelleft=False); c3.spines["left"].set_visible(False); c3.set_xlabel(LAB['score']); c3.set_title("c  Score of each species", loc="left")
    cax = fig.add_axes([0.13, 0.045, 0.18, 0.009]) if full else a.inset_axes([0.0, -0.075, 0.5, 0.008]); fig.colorbar(mpl.cm.ScalarMappable(norm=snorm, cmap=gry), cax=cax, orientation="horizontal").set_label(LAB['score'] + ", grey column" + (" in a" if full else ""), fontsize=7)
    h = [mpl.lines.Line2D([], [], marker="o", ls="", color="k", ms=4, label=LAB['call']),
         mpl.lines.Line2D([], [], marker="o", ls="", mfc="white", mec="k", ms=4, label=LAB['below']),
         mpl.lines.Line2D([], [], marker="x", ls="", color="0.6", ms=4, label="no ortholog in the FASTA")]
    def olab(i, o):
        if not o.get("precheck"):
            return f"origin {i + 1}: arose {o['crown']:g}–{o['stem']:g} Myr, {o['sites_in']}/{o['votes_in']} votes, Fisher p {o['p_fisher']:.1g}"
        r = o["precheck"]; where = "the root" if o["is_root"] else f"the {o['crown']:g} Myr split"
        return (f"origin {i + 1}: arose at or before {o['crown']:g} Myr" + (" (root of the tree)" if o["is_root"] else f" (on the {o['crown']:g}–{o['stem']:g} Myr stem, or earlier)") +
                f"\ndeep-origin pre-check: motif enriched on both sides of {where}\n({r['small_side']} {r['small_sites']}/{r['small_votes']}, p {r['p_small_vs_chance']:.1g}; "
                f"rest {r['big_sites']}/{r['big_votes']}, p {r['p_big_vs_chance']:.1g}; binomial vs chance, p ≤ {PRECHECK_ALPHA:g} each side); walks skipped")
    h += [mpl.patches.Patch(color=ORIGIN_COLS[i % len(ORIGIN_COLS)], alpha=0.5, label=olab(i, o)) if not o.get("is_root") else
          mpl.lines.Line2D([], [], marker="*", ls="", ms=10, color=ORIGIN_COLS[i % len(ORIGIN_COLS)], mec="k", mew=0.5, label=olab(i, o)) for i, o in enumerate(origins)]
    if origins and not all(o.get("is_root") for o in origins):
        h += [mpl.lines.Line2D([], [], marker="*", ls="", ms=9, color="0.6", mec="k", mew=0.5, label="crown node; thick branch = stem where it arose")]
    if not origins:
        h += [mpl.lines.Line2D([], [], ls="", label=f"no origin: no carrier walk passes the clade test, and no backbone split has the\nmotif enriched on both sides (deep-origin pre-check, p ≤ {PRECHECK_ALPHA:g} each side)")]
    if full: fig.legend(handles=h, loc="lower left", ncol=2, fontsize=7, bbox_to_anchor=(0.36, 0.045))
    else: a.legend(handles=h, loc="upper left", bbox_to_anchor=(0.0, -0.11), fontsize=7)
    if not full:
        import textwrap; title = textwrap.fill(title, 105)
    fig.suptitle(title, x=0.06, ha="left", y=0.94 if full else 0.955, fontsize=9); fig.savefig(out_png, bbox_inches="tight"); plt.close(fig)


# ----------------------------------------------------------------------------- driver
def _load_w(base, w):
    t = pd.read_csv(f"{base}/w{w:g}/per_sequence.tsv", sep="\t"); man = json.load(open(f"{base}/w{w:g}/manifest.json"))
    t = t[t.status == "ok"].drop_duplicates("entry_id")     # a protein listed under several queries counts once
    return t.copy(), man


def plot_position(base, meta_maps, scanner, title, out_png, n_labels=6):
    """Best site score against its relative position in the protein (site centre / length), one panel per w.
    Points coloured by major clade; filled = motif called; dashed line = score cutoff (custom scanner only);
    the most frequent called peptides are labelled in the right margin."""
    name, hexc, majc = meta_maps
    fig, axs = plt.subplots(1, len(W_VALUES), figsize=(5.6 * len(W_VALUES), 4.3), squeeze=False); axs = axs[0]
    seen = {}
    for ax, w in zip(axs, W_VALUES):
        t, man = _load_w(base, w); t["species"] = t.locus_indicator.map(name)
        t["clade"] = t.species.map(majc).fillna("?"); t["col"] = t.species.map(hexc).fillna("#999999")
        called = t.motif_called.astype(bool)
        ax.scatter(t.best_rel_position[~called], t.best_score_bits[~called], s=9, c=t.col[~called], alpha=0.35, lw=0, zorder=2)
        ax.scatter(t.best_rel_position[called], t.best_score_bits[called], s=22, c=t.col[called], edgecolor="k", lw=0.5, zorder=3)
        for c_, h_ in zip(t.clade, t.col): seen.setdefault(c_, h_)
        cut = man.get("score_cutoff_used", np.nan)
        if scanner == "pwm" and cut is not None and np.isfinite(cut):
            ax.axhline(cut, color="0.3", ls="--", lw=0.8); ax.text(0.01, cut, f" score cutoff {cut:g} bits", fontsize=6.5, color="0.3", va="bottom", transform=mpl.transforms.blended_transform_factory(ax.transAxes, ax.transData))
        ax.set_xlim(-0.02, 1.02); ax.margins(y=0.06)
        ax.set_xlabel("relative position in the protein (site centre / protein length)")
        ax.set_ylabel(LAB_BY_SCANNER[scanner]["score"]); ax.set_title(f"w = {w:g}: {int(called.sum())} proteins called of {len(t)}", loc="left")
        # label the most frequent called peptides (one point per peptide: its median position and score)
        g = t[called].groupby("best_site").agg(n=("best_site", "size"), x=("best_rel_position", "median"), y=("best_score_bits", "median"))
        g = g.sort_values(["n", "y"], ascending=False).head(n_labels).sort_values("y", ascending=False)
        if len(g):
            ylo, yhi = ax.get_ylim(); ys = np.linspace(yhi - 0.06 * (yhi - ylo), ylo + 0.35 * (yhi - ylo), len(g)) if len(g) > 1 else [g.y.iloc[0]]
            for (pep, r), ty in zip(g.iterrows(), ys):
                ax.annotate(f"{pep} ×{int(r.n)}", xy=(r.x, r.y), xytext=(1.04, ty), textcoords=("axes fraction", "data"), fontsize=6.3, family="monospace",
                            va="center", ha="left", annotation_clip=False, arrowprops=dict(arrowstyle="-", lw=0.5, color="0.45", shrinkA=0, shrinkB=2))
    h = [mpl.lines.Line2D([], [], marker="o", ls="", ms=5, color=c, mec="k", mew=0.4, label=k) for k, c in sorted(seen.items())]
    h += [mpl.lines.Line2D([], [], marker="o", ls="", ms=5, color="0.6", mec="k", mew=0.4, label="filled + outline = motif called"),
          mpl.lines.Line2D([], [], marker="o", ls="", ms=4, color="0.6", alpha=0.35, mew=0, label="faint = not called")]
    one = len(W_VALUES) == 1
    fig.legend(handles=h, loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=min(3 if one else 6, len(h)), fontsize=6.5, frameon=False)
    if one: title = title.replace(" | ", "\n", 1) if len(title) > 80 else title
    fig.suptitle(title, x=0.01, ha="left", y=1.0 if not one else 1.03, fontsize=8.5); fig.tight_layout(w_pad=9)
    fig.savefig(out_png, bbox_inches="tight"); plt.close(fig)


def plot_scanner_comparison(base_pwm, base_fimo, title, out_png):
    """Per protein: FIMO per-protein -log10 p against the custom best-window score, one panel per w; colour = which
    scanner calls the protein. Returns the per-w agreement counts."""
    cols = {"both": "#1f5fa8", "custom only": "#d95f02", "FIMO only": "#7b4ea3", "neither": "#c8c8c8"}
    fig, axs = plt.subplots(1, len(W_VALUES), figsize=(5.0 * len(W_VALUES), 4.0), squeeze=False); axs = axs[0]; rows = []
    for ax, w in zip(axs, W_VALUES):
        a, ma = _load_w(base_pwm, w); b, _ = _load_w(base_fimo, w)
        m = a[["entry_id", "best_score_bits", "best_site", "motif_called"]].merge(
            b[["entry_id", "best_score_bits", "best_site", "p_protein", "motif_called"]], on="entry_id", suffixes=("_pwm", "_fimo"))
        cp, cf = m.motif_called_pwm.astype(bool), m.motif_called_fimo.astype(bool)
        m["agree"] = np.select([cp & cf, cp & ~cf, ~cp & cf], ["both", "custom only", "FIMO only"], "neither")
        for k in ["neither", "FIMO only", "custom only", "both"]:
            s = m[m.agree == k]
            ax.scatter(s.best_score_bits_pwm, -np.log10(np.clip(s.p_protein, 1e-300, 1)), s=7 if k == "neither" else 12, color=cols[k], lw=0,
                       alpha=0.85, zorder=2 if k == "neither" else 3, label=f"{k} ({len(s)})")
        cut = ma.get("score_cutoff_used", np.nan)
        if cut is not None and np.isfinite(cut): ax.axvline(cut, color="0.4", ls=":", lw=0.8)
        ax.set_xlabel("custom scanner best-window score (bits)"); ax.set_ylabel("FIMO per-protein −log10 p"); ax.margins(0.04)
        ax.set_title(f"w = {w:g}", loc="left"); ax.legend(fontsize=6.3, loc="upper left", handletextpad=0.2)
        rows.append(dict(w=w, proteins=len(m), both=int((m.agree == "both").sum()), custom_only=int((m.agree == "custom only").sum()),
                         fimo_only=int((m.agree == "FIMO only").sum()), neither=int((m.agree == "neither").sum()),
                         same_best_site=round(float((m.best_site_pwm == m.best_site_fimo).mean()), 3)))
    fig.suptitle(title + "\n(dotted line = custom score cutoff; colour = which scanner calls the protein)", x=0.01, ha="left", y=1.02, fontsize=8.5)
    fig.tight_layout(); fig.savefig(out_png, bbox_inches="tight"); plt.close(fig)
    return rows


def run_one(fasta, mpath, w, recs, bg, tree, age, order, vote, meta_maps, outdir):
    name, hexc, majc = meta_maps
    gene = stem(fasta); tag = f"{gene} | {stem(mpath)} | w = {w:g}"
    os.makedirs(outdir, exist_ok=True)
    global LAB
    if PROTEIN_SCANNER == "fimo":
        t, man = scan_fimo(recs, bg, mpath, w, gene, outdir)
        t["tip"] = t.locus_indicator.map(name)
        ok = t[t.status == "ok"]; cuts, used = {}, np.nan
        rule = f"FIMO q < {FDR_ALPHA:g} (BH on per-protein p)" if CALL_RULE == "fdr" else f"FIMO best-site p < {FIMO_SITE_P:g}"
        cut_lab = rule
        LAB = dict(score="FIMO best-site score (bits)", short="FIMO best-site score, bits", col="FIMO best-site\nscore",
                   call=f"motif called: {rule}", below=f"FIMO per-protein p < {P_S_MAX:g}, not called", rule=rule, motif=f"motif = {rule}")
        t["motif_called"] = (t.q_protein < FDR_ALPHA) if CALL_RULE == "fdr" else (t.p_site_best < FIMO_SITE_P)
        t.drop(columns="tip").to_csv(f"{outdir}/per_sequence.tsv", sep="\t", index=False)
        json.dump(dict(man, chem_classes=list(pws.CHEM_CLASSES), fdr_alpha=FDR_ALPHA), open(f"{outdir}/manifest.json", "w"), indent=1)
        g = t.copy(); g["p_S"] = g["q_protein"] if CALL_RULE == "fdr" else g["p_site_best"]
        thr = FDR_ALPHA if CALL_RULE == "fdr" else FIMO_SITE_P
    else:
        t, nulls, man = scan(recs, bg, mpath, w, gene)
        t["tip"] = t.locus_indicator.map(name)
        curve = fdr_curve(t, nulls)
        ok = t[t.status == "ok"]
        cuts = {"FDR cutoff": fdr_cutoff(curve, FDR_ALPHA), "estimated score cutoff": estimated_cutoff(ok.best_score_bits.values)}
        used = cuts["FDR cutoff"] if CUTOFF_METHOD == "fdr" else cuts["estimated score cutoff"]
        cut_lab = f"FDR {FDR_ALPHA:.0%} cutoff" if CUTOFF_METHOD == "fdr" else "estimated score cutoff"
        LAB = dict(score="best-window score (bits)", short="best-window score, bits", col="best-window\nscore",
                   call=f"motif called: p_S < {P_S_MAX:g} and score ≥ {used:g} bits", below=f"p_S < {P_S_MAX:g} but below the score cutoff",
                   rule=f"p_S < {P_S_MAX:g} + {cut_lab} {used:g} bits", motif=f"motif = p_S < {P_S_MAX:g} and score ≥ {used:g} bits, {cut_lab}")
        t["motif_called"] = (t.status == "ok") & (t.p_S < P_S_MAX) & (t.best_score_bits.fillna(-np.inf) >= used - 1e-9)
        t.drop(columns="tip").to_csv(f"{outdir}/per_sequence.tsv", sep="\t", index=False)
        json.dump(dict(man, chem_classes=list(pws.CHEM_CLASSES), cutoff_method=CUTOFF_METHOD, fdr_alpha=FDR_ALPHA, score_cutoff_used=used, cutoffs=cuts), open(f"{outdir}/manifest.json", "w"), indent=1)
        curve.round(5).to_csv(f"{outdir}/fdr_curve.tsv", sep="\t", index=False)
        # presence: p_S < P_S_MAX and score >= cutoff, per entry, before the paralog / strain merge
        g = t.copy(); g.loc[g.best_score_bits.fillna(-np.inf) < used - 1e-9, "p_S"] = 1.0
        thr = P_S_MAX
    gated = f"{outdir}/_gated_per_sequence.tsv"; g.drop(columns="tip").to_csv(gated, sep="\t", index=False)
    sp, _ = cpt.species_table(gated, METADATA_CSV, f"{outdir}/manifest.json", presence="stat", stat_col="p_S", stat_threshold=thr,
                              chance="fixed", paralogs=tcs.PARALOGS, score_cut=min(8.0, man["top_score"] / 2), overlap="max", background="zero")
    os.remove(gated)
    sp_tip = sp.copy(); sp = cpt.merge_strains(sp, tree, age, cutoff_myr=tcs.STRAIN_MYR)
    W = Walker(tree, age, sp, order, vote)
    carriers = sorted([x for x, v in W.present.items() if v], key=order.get)
    pre_tab, pre_origin = deep_precheck(tree, age, sp, vote, majc)
    pre_tab.to_csv(f"{outdir}/deep_origin_precheck.tsv", sep="\t", index=False)
    walks_run = pre_origin is None
    origins = W.origins(carriers) if walks_run else [pre_origin]
    # flag: carriers outside every called clade still above chance
    inside_tips = set().union(*[o["tips"] for o in origins]) if origins else set()
    out_units = {u: v for u, v in W.present.items() if u not in inside_tips}
    Vo, Ko = tcs.vote_counts(frozenset(out_units), out_units, vote) if out_units else (0, 0)
    p_out = float(binom.sf(Ko - 1, Vo, tcs.CHANCE)) if Vo else np.nan
    flag = bool(Vo and p_out < 0.05)
    # per-species info
    best = ok.sort_values("best_score_bits", ascending=False).drop_duplicates("tip").set_index("tip")
    tipinfo = {x: dict(score=float(r.best_score_bits), site=r.best_site, p_S=float(r.p_S), rel=float(r.best_rel_position)) for x, r in best.iterrows() if isinstance(x, str)}
    pres_tip = dict(zip(sp_tip.tip, sp_tip.present))
    state = {}
    for x in tipinfo:
        state[x] = "motif" if pres_tip.get(x) else ("below_cut" if tipinfo[x]["p_S"] < P_S_MAX else "absent")
    tree_tips = [t.name for t in tree.get_terminals()]
    for o in origins:
        o["major_clades"], o["example_species"] = describe_origin(o, tree_tips, majc, state, order)
    # tables
    if cuts:
        pd.DataFrame([dict(method=k, cutoff_bits=v, in_use=abs(v - used) < 1e-9 if np.isfinite(v) else False,
                           proteins_at_or_above=int((ok.best_score_bits >= v - 1e-9).sum()) if np.isfinite(v) else 0,
                           called_species=int(sum(1 for x in tipinfo if tipinfo[x]["p_S"] < P_S_MAX and tipinfo[x]["score"] >= v - 1e-9)) if np.isfinite(v) else 0)
                      for k, v in cuts.items()]).assign(fdr_alpha=FDR_ALPHA).to_csv(f"{outdir}/cutoff.tsv", sep="\t", index=False)
    rows = []
    for c in (carriers if walks_run else []):
        R, nodes = W.walk(c); s, b_ = W.call(c)
        rows.append(dict(carrier=c, best_score_bits=tipinfo[c]["score"], best_site=tipinfo[c]["site"], best_rel_position=tipinfo[c]["rel"],
                         stop_node_myr=R.crown_age_myr[s], label_at_stop=R.label[s], call_crown_myr=(R.crown_age_myr[b_] if b_ is not None else np.nan),
                         call_fisher_p=(R.p_in_vs_out[b_] if b_ is not None else np.nan),
                         origin=next((i + 1 for i, o in enumerate(origins) if c in o["callers"] + o["absorbed"]), np.nan),
                         inside_origin=next((i + 1 for i, o in enumerate(origins) if c in o["tips"]), np.nan)))
    if walks_run: pd.DataFrame(rows).to_csv(f"{outdir}/carrier_walks.tsv", sep="\t", index=False)
    pd.DataFrame([dict(origin=i + 1, crown_myr=o["crown"], stem_myr=o["stem"], sites_in=o["sites_in"], votes_in=o["votes_in"], sites_out=o["sites_out"],
                       votes_out=o["votes_out"], p_fisher=o["p_fisher"], p_in_chance=o["p_in_chance"], label=o["label"],
                       n_callers=len(o["callers"]), n_absorbed=len(o["absorbed"]), callers="; ".join(abbr(x) for x in o["callers"] + o["absorbed"]),
                       outside_sites=Ko, outside_votes=Vo, p_outside_vs_chance=p_out, flag_outside_above_chance=flag,
                       source="deep_origin_precheck" if o.get("precheck") else "walks",
                       major_clades=o["major_clades"], example_species=o["example_species"]) for i, o in enumerate(origins)]
                 or [dict(origin=np.nan, outside_sites=Ko, outside_votes=Vo, p_outside_vs_chance=p_out, flag_outside_above_chance=flag)]
                 ).to_csv(f"{outdir}/origins.tsv", sep="\t", index=False)
    pd.DataFrame([dict(species=x, state=state[x], **tipinfo[x]) for x in sorted(tipinfo, key=order.get)]).to_csv(f"{outdir}/species_calls.tsv", sep="\t", index=False)
    # figures
    if PROTEIN_SCANNER == "fimo":
        plot_fimo_calls(t, f"{tag}: FIMO calls ({cut_lab}; motif-pseudo {MOTIF_PSEUDO:g}, nsites {man['nsites']})", f"{outdir}/cutoff_plot.png")
    else:
        plot_cutoff(t, curve, cuts, used, f"{tag}: score cutoff in use = {cut_lab} ({used:g} bits)", f"{outdir}/cutoff_plot.png")
    if carriers and walks_run:
        plot_walks(W, carriers, origins, tipinfo, used, f"{tag} ({LAB['motif']})", f"{outdir}/carrier_walks.png")
    flagtxt = "  [FLAG: carriers outside the called clade(s) above chance]" if flag else ""
    plot_tree(tree, age, tipinfo, state, origins, used, hexc, majc,
              f"{tag}: motif calls ({LAB['rule']}) and " + (f"origin(s) from the {STOP_RULE} carrier walks{flagtxt}" if walks_run else
              f"origin from the deep-origin pre-check (walks skipped)"), f"{outdir}/origin_tree.png")
    return dict(fasta=os.path.basename(fasta), matrix=stem(mpath), w=w, cutoff_method=CUTOFF_METHOD, fdr_alpha=FDR_ALPHA,
                scanner=PROTEIN_SCANNER, call_rule=(CALL_RULE if PROTEIN_SCANNER == "fimo" else f"p_S + {CUTOFF_METHOD} cutoff"),
                fdr_cutoff=cuts.get("FDR cutoff", np.nan), estimated_cutoff=cuts.get("estimated score cutoff", np.nan), cutoff_used=used,
                n_proteins=len(ok), n_carrier_units=len(carriers), n_origins=len(origins),
                origins="; ".join((f"{o['crown']:g}-{o['stem']:g} Myr ({o['sites_in']}/{o['votes_in']}, p {o['p_fisher']:.2g})" if not o.get("precheck") else
                                   f"at or before {o['crown']:g} Myr ({'root, ' if o['is_root'] else ''}pre-check: {o['precheck']['small_side']} "
                                   f"{o['precheck']['small_sites']}/{o['precheck']['small_votes']}, rest {o['precheck']['big_sites']}/{o['precheck']['big_votes']})") for o in origins),
                origin_major_clades=" | ".join(o["major_clades"] for o in origins),
                origin_example_species=" | ".join(o["example_species"] for o in origins),
                origin_source="walks" if walks_run else "deep_origin_precheck",
                deep_origin_flag=not walks_run, deep_origin_split_myr=(pre_origin["crown"] if pre_origin else np.nan),
                outside_sites=Ko, outside_votes=Vo, flag_outside_above_chance=flag)


def read_combos(path):
    """combos table (TSV or CSV; columns fasta, matrix; one row per FASTA x PWM pair) -> {fasta: [pwm, ...]}.
    Relative paths are taken relative to the folder holding the table. Lines starting with # are ignored."""
    tab = pd.read_csv(path, sep=None, engine="python", comment="#", dtype=str).dropna(how="all")
    tab.columns = [c.strip().lower() for c in tab.columns]
    if not {"fasta", "matrix"} <= set(tab.columns):
        raise SystemExit(f"{path}: needs the columns 'fasta' and 'matrix' (found {list(tab.columns)})")
    here = os.path.dirname(os.path.abspath(path)); combos = {}
    for f, m in zip(tab.fasta.str.strip(), tab.matrix.str.strip()):
        f, m = (os.path.relpath(p if os.path.isabs(p) else os.path.join(here, p)) for p in (f, m))
        for p in (f, m):
            if not os.path.exists(p): raise SystemExit(f"{path}: file not found: {p}")
        combos.setdefault(f, [])
        if m not in combos[f]: combos[f].append(m)
    return combos


def main():
    global ORD, COMBOS
    t0 = time.time()
    if COMBOS is None:
        COMBOS = read_combos(COMBOS_TSV)
    print(f"origin_scan {VERSION}: scanners {', '.join(PROTEIN_SCANNERS)}; w = {', '.join(f'{w:g}' for w in W_VALUES)}; "
          f"{sum(len(v) for v in COMBOS.values())} FASTA x PWM pair(s) -> {OUT_ROOT}/", flush=True)
    if CHEM_CLASSES:
        cl = tuple(CHEM_CLASSES)
        assert sorted("".join(cl)) == sorted(pws.AA20), f"CHEM_CLASSES must cover the 20 amino acids exactly once: {cl}"
        pws.CHEM_CLASSES = cl
    ORD = [a for c in pws.CHEM_CLASSES for a in c]
    print("w = 1 classes:", " ".join(pws.CHEM_CLASSES), flush=True)
    tree, age = cpt.load_tree(TREE_NWK); order = {t.name: i for i, t in enumerate(tree.get_terminals())}
    vote = {t: g for t, (g, _) in cpt.cut_tree(tree, age, tcs.TAU_VOTES).items()}
    meta = pd.read_csv(METADATA_CSV); name = dict(zip(meta.Locus_indicator, meta.species_names_fig2))
    meta_maps = (name, dict(zip(meta.species_names_fig2, meta.hex)), dict(zip(meta.species_names_fig2, meta["Major clade"])))
    tips = {t.name for t in tree.get_terminals()}
    global PROTEIN_SCANNER
    summary, cmp_rows = [], []
    multi = len(PROTEIN_SCANNERS) > 1
    for sc in PROTEIN_SCANNERS:
        PROTEIN_SCANNER = sc; root = os.path.join(OUT_ROOT, sc) if multi else OUT_ROOT
        for fasta, mats in COMBOS.items():
            recs = pws.fasta_read(fasta); bg = pws.fasta_background(recs.values())
            PT.GENE = stem(fasta)
            bad = []
            for h in recs:
                try:
                    _, loc, _, _ = PT.parse_header(h)
                    if name.get(loc) not in tips: bad.append(h.split()[0])
                except ValueError:
                    bad.append(h.split()[0])
            if bad:
                raise SystemExit(f"{fasta}: {len(bad)} header(s) do not map to a tree species, e.g. {bad[:5]}")
            print(f"[{sc}] {fasta}: {len(recs)} proteins, all headers map to tree species", flush=True)
            if CHECK_ONLY:
                for m in mats:
                    probs, ic, kept, lo = build_logodds(m, bg, 0.0)
                    print(f"      {stem(m)}: {probs.shape[0]} positions read", flush=True)
                continue
            for m in mats:
                base = os.path.join(root, stem(fasta), stem(m)); os.makedirs(base, exist_ok=True)
                plot_pwm(m, bg, f"{base}/{pwm_figure_name()}.png", f"{base}/{pwm_figure_name()}.tsv", scanner=sc)
                for w in W_VALUES:
                    t1 = time.time()
                    r = run_one(fasta, m, w, recs, bg, tree, age, order, vote, meta_maps, os.path.join(base, f"w{w:g}"))
                    summary.append(dict(r, chem_classes=" ".join(pws.CHEM_CLASSES) if w else ""))
                    print(f"  {stem(m)} w={w:g} [{PROTEIN_SCANNER}]: " + (f"cutoff {r['cutoff_used']:g} bits ({CUTOFF_METHOD}), " if PROTEIN_SCANNER != "fimo" else f"{CALL_RULE} rule, ") + f"{r['n_carrier_units']} carrier units, "
                          f"{r['n_origins']} origin(s) {r['origins']}{'  FLAG' if r['flag_outside_above_chance'] else ''}  [{time.time() - t1:.0f} s]", flush=True)
                plot_position(base, meta_maps, sc, f"{stem(fasta)} | {stem(m)} | {'FIMO' if sc == 'fimo' else 'built-in PWM scanner'}: best site score against its position in the protein",
                              f"{base}/position_vs_score.png")
    if CHECK_ONLY:
        if "fimo" in PROTEIN_SCANNERS:
            try:
                v = subprocess.run([FIMO_BIN, "--version"], capture_output=True, text=True).stdout.strip()
                print(f"FIMO found: {FIMO_BIN} version {v}")
            except FileNotFoundError:
                raise SystemExit(f"FIMO executable not found: {FIMO_BIN} (install MEME Suite, e.g. conda install -c bioconda meme)")
        print(f"inputs OK ({time.time() - t0:.0f} s); nothing written"); return
    if {"pwm", "fimo"} <= set(PROTEIN_SCANNERS):
        for fasta, mats in COMBOS.items():
            for m in mats:
                bp, bf = (os.path.join(OUT_ROOT, s, stem(fasta), stem(m)) for s in ("pwm", "fimo"))
                outd = os.path.join(OUT_ROOT, "scanner_comparison", stem(fasta)); os.makedirs(outd, exist_ok=True)
                for row in plot_scanner_comparison(bp, bf, f"{stem(fasta)} | {stem(m)}: FIMO against the custom scanner, per protein", f"{outd}/{stem(m)}_fimo_vs_custom.png"):
                    cmp_rows.append(dict(fasta=os.path.basename(fasta), matrix=stem(m), **row))
        pd.DataFrame(cmp_rows).to_csv(os.path.join(OUT_ROOT, "scanner_comparison", "scanner_comparison.tsv"), sep="\t", index=False)
    pd.DataFrame(summary).to_csv(os.path.join(OUT_ROOT, "summary.tsv"), sep="\t", index=False)
    with zipfile.ZipFile(f"{OUT_ROOT}.zip", "w", zipfile.ZIP_DEFLATED) as z:
        for root_, _, files in os.walk(OUT_ROOT):
            for f in files: z.write(os.path.join(root_, f))
    print(f"done in {time.time() - t0:.0f} s -> {OUT_ROOT}/ and {OUT_ROOT}.zip")


def parse_args(argv=None):
    import argparse
    g = globals()
    ap = argparse.ArgumentParser(description="In which clade did a protein motif arise? Scan ortholog FASTAs with PWMs, call "
                                             "carriers, and date the motif's origin on the time-calibrated species tree.",
                                 formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("--combos", default=COMBOS_TSV, help="table of FASTA x PWM pairs (columns: fasta, matrix)")
    ap.add_argument("--scanners", default=",".join(PROTEIN_SCANNERS), help="comma-separated: fimo, pwm, or fimo,pwm")
    ap.add_argument("--w", default=",".join(f"{w:g}" for w in W_VALUES), help="comma-separated chemical-class weights, e.g. 0 or 0,1")
    ap.add_argument("--out", default=OUT_ROOT, help="output folder (a .zip of it is written next to it)")
    ap.add_argument("--fdr-alpha", type=float, default=FDR_ALPHA, help="FDR level (FIMO BH q; tree-free FDR cutoff for the pwm scanner)")
    ap.add_argument("--call-rule", default=CALL_RULE, choices=["fdr", "tool_default"], help="FIMO call rule")
    ap.add_argument("--cutoff-method", default=CUTOFF_METHOD, choices=["fdr", "estimated"], help="score cutoff for the pwm scanner")
    ap.add_argument("--fimo-bin", default=FIMO_BIN, help="FIMO executable")
    ap.add_argument("--tree", default=TREE_NWK, help="time-calibrated newick tree")
    ap.add_argument("--metadata", default=METADATA_CSV, help="species metadata CSV (Locus_indicator, species_names_fig2, hex, Major clade)")
    ap.add_argument("--check-inputs", action="store_true", help="only check that the inputs parse, every FASTA header maps to a tree species, and FIMO runs")
    a = ap.parse_args(argv)
    sc = tuple(s.strip().lower() for s in a.scanners.split(",") if s.strip())
    if not sc or not set(sc) <= {"fimo", "pwm"}: ap.error("--scanners must be fimo, pwm or fimo,pwm")
    g.update(COMBOS_TSV=a.combos, PROTEIN_SCANNERS=sc, PROTEIN_SCANNER=sc[0], W_VALUES=tuple(float(x) for x in a.w.split(",") if x.strip()),
             OUT_ROOT=a.out, FDR_ALPHA=a.fdr_alpha, CALL_RULE=a.call_rule, CUTOFF_METHOD=a.cutoff_method, FIMO_BIN=a.fimo_bin,
             TREE_NWK=a.tree, METADATA_CSV=a.metadata, CHECK_ONLY=a.check_inputs)


if __name__ == "__main__":
    parse_args()
    main()
