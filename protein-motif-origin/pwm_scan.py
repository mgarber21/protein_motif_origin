import numpy as np
import pandas as pd

AA20 = "ACDEFGHIKLMNPQRSTVWY"
CHEM_CLASSES = ("AVLIMG", "FWY", "KRH", "DE", "ST", "NQ", "P", "C")
BLOSUM_LAMBDA = 0.3176
SCORE_SCALE = 100


def pwm_read_counts(path):
    """Read a logomaker-style count/probability PWM CSV -> (probs, neff).

    probs[i, c] = p(residue c | aligned, non-gap) at motif position i.
    neff[i] = effective number of aligned sequences in column i, inferred
    from the smallest positive cell in the matrix (= one observation).
    Raises if the matrix holds negative values, i.e. is already log-odds.
    """
    m = pd.read_csv(path, index_col=0)
    m.columns = [str(c).strip().upper() for c in m.columns]
    m = m.reindex(columns=list(AA20))
    vals = m.values.astype(float)
    if np.nanmin(vals) < 0:
        raise ValueError("matrix has negative values: already log-odds, "
                         "do not pass it through pwm_read_counts")
    vals = np.nan_to_num(vals, nan=0.0)
    rs = vals.sum(axis=1, keepdims=True)
    if float(rs.min()) <= 0:
        raise ValueError("a matrix row sums to zero")
    unit = vals[vals > 0].min()
    return vals / rs, rs.ravel() / unit


def fasta_read(path):
    """Parse a protein FASTA into a dict of header -> uppercased sequence."""
    recs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    recs[name] = "".join(buf).upper()
                name, buf = line[1:], []
            else:
                buf.append(line)
    if name is not None:
        recs[name] = "".join(buf).upper()
    return recs


def fasta_background(seqs):
    """Amino-acid composition of an iterable of sequences -> 20-vector."""
    counts = np.array([sum(s.count(a) for s in seqs) for a in AA20], float)
    return counts / counts.sum()


def chem_redistribution(bg, classes=None):
    """Row-stochastic 20x20 matrix spreading each residue within its chemical class."""
    cls = {}
    for grp in (classes or CHEM_CLASSES):
        for a in grp:
            cls[a] = grp
    out = np.zeros((20, 20))
    for i, a in enumerate(AA20):
        row = np.array([1.0 if c in cls[a] else 0.0 for c in AA20]) * np.asarray(bg)
        out[i] = row / row.sum()
    return out


def smooth_chemical(probs, bg, w=0.3, classes=None):
    """Redistribute fraction w of each column's mass within chemical classes.

    Mass is spread in proportion to background frequency, so at w=1.0 every
    member of a class ends with the same log-odds, log2(P_class / B_class):
    the scan then behaves as if the alphabet were the classes themselves.
    Intermediate w keeps members distinguishable but pulls them together.
    """
    return (1.0 - w) * probs + w * (probs @ chem_redistribution(bg, classes))


def smooth_blosum(probs, neff, bg, beta=10.0):
    """Henikoff & Henikoff (PSI-BLAST) BLOSUM62 similarity pseudocounts."""
    from Bio.Align import substitution_matrices
    bl = substitution_matrices.load("BLOSUM62")
    s = np.array([[float(bl[a, b]) for b in AA20] for a in AA20])
    q = np.asarray(bg)[None, :] * np.exp(BLOSUM_LAMBDA * s)
    q = q / q.sum(axis=1, keepdims=True)
    n = np.asarray(neff, float)[:, None]
    return (n * probs + beta * (probs @ q)) / (n + beta)


def probs_to_logodds(probs, neff, bg, pseudocount=1.0):
    """log2(p/background) with a background-weighted pseudocount floor."""
    n = np.asarray(neff, float)[:, None]
    b = np.asarray(bg)[None, :]
    p = (n * probs + pseudocount * b) / (n + pseudocount)
    return np.log2(np.clip(p, 1e-12, None) / b)


def null_score_pmf(logodds, bg):
    """Exact null distribution of window scores by convolution -> (pmf, offset)."""
    wi = np.rint(np.asarray(logodds) * SCORE_SCALE).astype(np.int64)
    b = np.asarray(bg)
    pmf = np.array([1.0])
    off = 0
    for row in wi:
        lo, hi = int(row.min()), int(row.max())
        col = np.zeros(hi - lo + 1)
        for k, v in zip(row, b):
            col[int(k) - lo] += v
        pmf = np.convolve(pmf, col)
        off += lo
    return pmf, off


def scan_sequence(seq, logodds):
    """Integer-scaled score of every window; windows with non-standard residues get -1e9."""
    wi = np.rint(np.asarray(logodds) * SCORE_SCALE).astype(np.int64)
    width = wi.shape[0]
    pos = {a: i for i, a in enumerate(AA20)}
    out = np.full(max(len(seq) - width + 1, 0), -10**9, dtype=np.int64)
    for k in range(out.size):
        wd = seq[k:k + width]
        if all(c in pos for c in wd):
            out[k] = sum(int(wi[j, pos[c]]) for j, c in enumerate(wd))
    return out


def occurrence_table(recs, logodds, bg, alpha=0.05):
    """Per-sequence best-window table with Sidak + BH correction.

    Attaches attrs: bonferroni_bits (per-window cutoff over all windows
    scanned) and n_windows_total.
    """
    from scipy.stats import false_discovery_control
    pmf, off = null_score_pmf(logodds, bg)
    tail = np.cumsum(pmf[::-1])[::-1]
    width = np.asarray(logodds).shape[0]
    rows = []
    ntot = 0
    for name, seq in recs.items():
        a = scan_sequence(seq, logodds)
        ok = a > -10**8
        if not ok.any():
            continue
        j = int(np.argmax(a))
        n = int(ok.sum())
        ntot += n
        k = int(a[j]) - off
        pw = float(tail[k]) if 0 <= k < tail.size else (1.0 if k < 0 else 0.0)
        rows.append(dict(name=name, seq_len=len(seq), start=j + 1,
                         match=seq[j:j + width], score_bits=a[j] / SCORE_SCALE,
                         n_windows=n, p_window=pw,
                         p_sequence=1.0 - (1.0 - pw) ** n))
    t = pd.DataFrame(rows)
    t["q_value"] = false_discovery_control(t.p_sequence.values, method="bh")
    t = t.sort_values("score_bits", ascending=False).reset_index(drop=True)
    t.attrs["bonferroni_bits"] = (off + int(np.searchsorted(-tail, -(alpha / max(ntot, 1))))) / SCORE_SCALE
    t.attrs["n_windows_total"] = ntot
    return t


def smoothing_sweep(probs, neff, bg, recs, ws=None, alpha=0.05):
    """Hit count and threshold versus chemical smoothing strength w."""
    if ws is None:
        ws = (0.0, 0.1, 0.2, 0.3, 0.4, 0.5)
    out = []
    for w in ws:
        lo = probs_to_logodds(smooth_chemical(probs, bg, w), neff, bg)
        t = occurrence_table(recs, lo, bg, alpha)
        out.append(dict(w=w, max_bits=round(float(lo.max(axis=1).sum()), 2),
                        bonferroni_bits=t.attrs["bonferroni_bits"],
                        n_significant=int((t.q_value < alpha).sum())))
    return pd.DataFrame(out)


def in_source_alphabet(match, probs):
    """How many residues of `match` were observed at all in the source matrix.

    A high value across your top hits means the scan is largely re-finding
    the sequences the PWM was built from.
    """
    obs = [set(np.array(list(AA20))[probs[i] > 0]) for i in range(probs.shape[0])]
    return sum(1 for i, c in enumerate(match) if c in obs[i])


def plot_occurrence(table, alpha=0.05, label_top=0):
    """Best-window score versus relative position for every sequence -> (fig, ax)."""
    import matplotlib.pyplot as plt
    sig = table.q_value < alpha
    rel = table.start / table.seq_len
    fig, ax = plt.subplots(figsize=(4.4, 3.3))
    ax.scatter(rel[~sig], table.score_bits[~sig], s=9, c="#9a9a9a", alpha=.55, lw=0)
    ax.scatter(rel[sig], table.score_bits[sig], s=22, c="#1f5c8b", lw=0, zorder=3)
    thr = table.attrs.get("bonferroni_bits")
    if thr is not None:
        ax.axhline(thr, color="k", ls=(0, (3, 2)), lw=.9)
    for i in range(min(label_top, len(table))):
        ax.annotate(table["name"].iloc[i][:28], xy=(rel.iloc[i], table.score_bits.iloc[i]),
                    xytext=(5, 2 + 8 * (i % 3)), textcoords="offset points", fontsize=6)
    ax.set_xlabel("position of best window (fraction of length)")
    ax.set_ylabel("best-window score (bits)")
    return fig, ax

# ---------------------------------------------------------------------------
# Reading logomaker *information* matrices (the node_436 Gcn4 PWM convention)
# ---------------------------------------------------------------------------

# One sequence's contribution to a column's information content, read off the
# smallest non-zero cell of the deepest matrix in this set. Row sum / UNIT is
# then that column's effective depth. See README for why this is an assumption
# and how to override it.
UNIT = 0.11076975166282343


def read_information_matrix(path, close_gaps=True):
    """Read a logomaker information matrix -> (probs, ic, kept_rows).

    Rows are motif positions, columns amino acids, cells p_i * IC_column, so
    each row sums to that column's information content in bits (0..4.32), not
    to 1 and not to a count. Row-normalising recovers the probability matrix
    exactly: the per-row constant IC cancels.

    All-zero rows are gap-only alignment columns. With close_gaps=True they are
    dropped and the motif becomes contiguous, which is the convention used for
    the published scans -- a gap column contributes 0 bits at every residue, so
    leaving it in makes the consensus score unreachable without changing the
    ceiling.

    Returns probs (L, 20) row-normalised, ic (L,) information per kept column,
    and kept (L0,) boolean mask over the file's original rows.
    """
    R = pd.read_csv(path, index_col=0).reindex(columns=list(AA20)).fillna(0.0)
    V = R.values.astype(float)
    if (V < 0).any():
        raise ValueError("negative cells: this is already a log-odds matrix, scan it directly")
    ic = V.sum(1)
    kept = ic > 0
    probs = np.zeros_like(V)
    probs[kept] = V[kept] / ic[kept, None]
    if close_gaps:
        return probs[kept], ic[kept], kept
    return probs, ic, kept


def depth_from_ic(ic, unit=UNIT):
    """Effective per-column depth implied by information content."""
    return np.asarray(ic, dtype=float) / unit


def column_depth_estimates(path):
    """Per-row depth read off each row's own smallest non-zero cell.

    Only meaningful for rows with several observed residues; an invariant
    column returns 1 because its single cell *is* the row sum. Use to sanity
    check the alignment depth before trusting depth_from_ic.
    """
    R = pd.read_csv(path, index_col=0).reindex(columns=list(AA20)).fillna(0.0).values
    out = []
    for r in R:
        z = r[r > 0]
        out.append((r.sum() / z.min(), len(z)) if len(z) else (np.nan, 0))
    return np.array(out)


# ---------------------------------------------------------------------------
# Whole-distribution scoring and negative controls
# ---------------------------------------------------------------------------


def all_window_scores(recs, logodds):
    """Score of every scorable window in every sequence, as one flat array.

    Windows containing non-standard residues are skipped rather than sentinel
    filled, so the result is safe to histogram directly.
    """
    W = np.asarray(logodds, dtype=float)
    width = W.shape[0]
    pos = {a: i for i, a in enumerate(AA20)}
    out = []
    for seq in recs.values():
        if len(seq) < width:
            continue
        e = np.array([pos.get(c, -1) for c in seq], dtype=np.int16)
        win = np.lib.stride_tricks.sliding_window_view(e, width)
        ok = (win >= 0).all(1)
        if ok.any():
            out.append(W[np.arange(width), np.clip(win[ok], 0, 19)].sum(1))
    return np.concatenate(out) if out else np.array([])


def null_grid(logodds, bg):
    """Exact null as (scores_in_bits, pmf) rather than (pmf, integer offset)."""
    pmf, off = null_score_pmf(logodds, bg)
    return (off + np.arange(len(pmf))) / SCORE_SCALE, pmf


def line_from_p(logodds, bg, p):
    """Smallest score in bits whose right tail under the null is <= p."""
    pmf, off = null_score_pmf(logodds, bg)
    tail = np.cumsum(pmf[::-1])[::-1]
    return (off + int(np.searchsorted(-tail, -p))) / SCORE_SCALE


def power_check(logodds, line):
    """Ceiling-versus-line diagnostic; run before interpreting an empty result.

    A perfect consensus match scores the ceiling. If the ceiling is below the
    line the scan cannot produce a hit at any sequence, so an empty result says
    nothing about the sequences. frac near 1 means only a near-perfect match
    can clear the bar.
    """
    ceiling = float(np.asarray(logodds).max(1).sum())
    return dict(ceiling=ceiling, line=float(line), frac_of_ceiling=float(line) / ceiling,
                detectable=float(line) <= ceiling)


def shuffle_control(recs, logodds, bg, reps=10, seed=0, alpha=0.05):
    """Rescan composition-preserving shuffles of every sequence.

    Destroys any motif while keeping each protein's exact amino-acid
    composition, so a non-zero call count here is a false-positive rate for
    this matrix on these compositions. Note it also destroys clustering, so it
    does not test whether proteins with genuine low-complexity runs
    (acidic stretches, Q/N repeats) generate false hits.
    """
    rng = np.random.default_rng(seed)
    rows = []
    for rep in range(reps):
        shuf = {n: "".join(rng.permutation(list(s))) for n, s in recs.items()}
        t = occurrence_table(shuf, logodds, bg, alpha=alpha)
        line = t.attrs["bonferroni_bits"]
        rows.append(dict(rep=rep, line=line, n_windows=t.attrs["n_windows_total"],
                         strong=int((t.score_bits >= line).sum()),
                         fdr=int((t.q_value < alpha).sum()),
                         max_bits=float(t.score_bits.max()),
                         min_q=float(t.q_value.min())))
    return pd.DataFrame(rows)


def call_strength(tab, alpha=0.05):
    """strong / fdr_only / none per sequence, as a Series aligned to tab."""
    line = tab.attrs["bonferroni_bits"]
    return pd.Series(np.where(tab.score_bits >= line, "strong",
                     np.where(tab.q_value < alpha, "fdr_only", "none")), index=tab.index)


def set_style():
    """Minimal readable defaults; no dependency on any external style helper."""
    import matplotlib as mpl
    mpl.rcParams.update({"figure.dpi": 120, "savefig.dpi": 300, "font.size": 8,
                         "axes.titlesize": 8, "axes.labelsize": 7.5,
                         "xtick.labelsize": 7, "ytick.labelsize": 7,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "legend.frameon": False, "figure.constrained_layout.use": False})
