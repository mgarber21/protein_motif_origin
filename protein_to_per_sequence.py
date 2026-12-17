"""Protein PWM scan -> per_sequence.tsv + manifest.json that target_clade_screen.py can read.

One row per protein. The statistic is the protein's BEST-WINDOW score (integer-scaled log-odds, exactly
as pwm_scan.scan_sequence / occurrence_table score it). Its p value, p_S, is a per-sequence empirical
p from shuffles of that protein's OWN residues:

    p_S = (1 + #shuffles whose best window >= the real best window) / (B + 1)

so each protein's own amino-acid composition and length are built into its p (the analogue of the
DNA scanner's dinucleotide-shuffle p_S). Non-standard residues (X, *, U, ...) stay where they are and
only the 20 standard residues are permuted, so every shuffle has exactly the same scorable windows.
Ties count as exceedances (conservative). Two stages, as in dna_pssm_scan: N_SHUFFLES first; if at
most STAGE2_MAX_EXCEED shuffles reach the real score, STAGE2_SHUFFLES more are added (floor 1/(B+1)).

Also written, for comparison only (never used by the screen):
    p_window   exact P(one window >= best score) under the background pooled over the FASTA
    p_S_sidak  1 - (1 - p_window)^n_windows   (= occurrence_table's p_sequence)

Column contract used by clade_presence.species_table:
    gene, entry_id, locus_indicator, status, n_windows_scorable, best_score_bits, p_S
manifest.json carries alphabet = "protein" plus the exact window-score null (tail), so
clade_presence can do its informational SCORE_CUT check without enumerating 20^L words.

Run from the folder that holds pwm_scan.py and data/:
    python -u protein_to_per_sequence.py
"""
# ----------------------------------------------------------------------------- settings
FASTA      = "data/gcn4_orthologs.fasta"
MATRICES   = [                                   # one output folder per matrix: OUT_ROOT/<matrix stem>/
    "data/Gcn4PSSM-node_436_260to267.csv",
    "data/Gcn4PSSM-node_436_302to310.csv",
    "data/Gcn4PSSM-node_436_355to365.csv",
    "data/Gcn4PSSM-node_436_355to365_scoreequal.csv",
    "data/Gcn4PSSM-node_436_355to365_classequal.csv",
    "data/Gcn4PSSM-node_436_355to365_P359DE.csv",
    "data/Gcn4PSSM-node_436_355to365_delP359.csv",
    "data/Gcn4PSSM-node_436_355to365_P359RHK_R360DE.csv",
    "data/Gcn4PSSM-node_436_355to365_classequal_P359RKH_R360DE.csv",
]
OUT_ROOT   = "prot_out"
W          = 0.0          # chemical-class smoothing weight (0 = residues as in the matrix file)
GENE       = None         # None = take the gene from the header's query_LocusID=...; else a fixed name
N_SHUFFLES        = 1000
STAGE2_SHUFFLES   = 10000
STAGE2_MAX_EXCEED = 1
CHUNK      = 1000         # shuffles scored per block (memory: CHUNK x n_windows int64)
SEED       = 20261027
# -----------------------------------------------------------------------------
import json, os, re, sys, time, zlib
import numpy as np, pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pwm_scan as pws

VERSION = "0.1.0"
_LOCUS = re.compile(r"^(?P<locus>.+)_(?P<num>\d+)$")            # same rules as dna_pssm_scan.parse_header
_SCER = re.compile(r"^Y[A-P][LR]\d{3}[WC](-[A-Z])?$")
_CALB = re.compile(r"^C[1-7R]_\d{5}[WC](_[AB])?$")
_IDX = {a: i for i, a in enumerate(pws.AA20)}


def parse_header(header):
    """-> (entry_id, locus_indicator, gene, species_from_header)."""
    entry_id = header.split()[0]
    desc = header[len(entry_id):]
    sp = re.search(r"ortholog_species=([^;\s]+)", desc)
    q = re.search(r"query_LocusID=([^;\s]+)", desc)
    gene = GENE or (q.group(1) if q else None)
    if gene is None:
        raise ValueError(f"no query_LocusID in header and GENE not set: {header}")
    if _SCER.match(entry_id) or "Saccharomyces_cerevisiae" in desc:
        loc = "Scer"
    elif _CALB.match(entry_id) or "Candida_albicans" in desc:
        loc = "Calb"
    else:
        m = _LOCUS.match(entry_id)
        if not m:
            raise ValueError(f"cannot find Locus_indicator in {entry_id}")
        loc = m["locus"]
    return entry_id, loc, gene, (sp.group(1) if sp else "")


def window_scores(code, wi):
    """code: (..., n) residue indices (-1 = non-standard); wi: (L, 20) int. -> (..., n-L+1) int scores
    and the (n-L+1,) mask of windows made only of standard residues (taken from the last axis of code)."""
    L = wi.shape[0]
    nwin = code.shape[-1] - L + 1
    s = np.zeros(code.shape[:-1] + (nwin,), dtype=np.int64)
    for j in range(L):
        c = code[..., j:j + nwin]
        s += wi[j, np.where(c < 0, 0, c)]
    return s


def best_after_shuffle(code, std_pos, valid, wi, B, rng):
    """Max valid-window score for B shuffles of the standard residues (non-standard ones fixed)."""
    out = np.empty(B, dtype=np.int64)
    res = code[std_pos]
    for a in range(0, B, CHUNK):
        b = min(B, a + CHUNK)
        sh = np.tile(code, (b - a, 1))
        sh[:, std_pos] = rng.permuted(np.tile(res, (b - a, 1)), axis=1)
        out[a:b] = window_scores(sh, wi)[:, valid].max(1)
    return out


def scan_matrix(pwm_path, recs, bg):
    probs, ic, kept = pws.read_information_matrix(pwm_path)
    if W:
        probs = pws.smooth_chemical(probs, bg, w=W)
    lo = pws.probs_to_logodds(probs, pws.depth_from_ic(ic), bg)
    wi = np.rint(lo * pws.SCORE_SCALE).astype(np.int64)
    L = wi.shape[0]
    pmf, off = pws.null_score_pmf(lo, bg)
    tail = np.cumsum(pmf[::-1])[::-1]                    # tail[k] = P(window score_int >= off + k)
    rows = []
    for header, seq in recs.items():
        entry_id, loc, gene, species = parse_header(header)
        code = np.array([_IDX.get(c, -1) for c in seq], dtype=np.int64)
        base = dict(gene=gene, entry_id=entry_id, entry_gene=entry_id, locus_indicator=loc, species=species,
                    length=len(seq))
        if len(seq) < L:
            rows.append(dict(base, n_windows_scorable=0, status="no_scorable_windows"))
            continue
        nwin = len(seq) - L + 1
        std = code >= 0
        valid = np.array([std[k:k + L].all() for k in range(nwin)])
        if not valid.any():
            rows.append(dict(base, n_windows_scorable=0, status="no_scorable_windows"))
            continue
        s = window_scores(code, wi)
        s_valid = np.where(valid, s, np.iinfo(np.int64).min)
        j = int(np.argmax(s_valid))
        obs = int(s_valid[j])
        n = int(valid.sum())
        rng = np.random.default_rng([SEED, zlib.crc32(entry_id.encode())])
        std_pos = np.flatnonzero(std)
        R = best_after_shuffle(code, std_pos, valid, wi, N_SHUFFLES, rng)
        n_ex, B = int((R >= obs).sum()), N_SHUFFLES
        if n_ex <= STAGE2_MAX_EXCEED and STAGE2_SHUFFLES > 0:
            R2 = best_after_shuffle(code, std_pos, valid, wi, STAGE2_SHUFFLES, rng)
            n_ex, B = n_ex + int((R2 >= obs).sum()), B + STAGE2_SHUFFLES
        k = obs - off
        pw = float(tail[k]) if 0 <= k < tail.size else (1.0 if k < 0 else 0.0)
        rows.append(dict(base, n_windows_scorable=n, n_windows_skipped=nwin - n, best_start=j + 1,
                         best_site=seq[j:j + L], best_score_bits=obs / pws.SCORE_SCALE, best_p_window=pw,
                         p_S=(1 + n_ex) / (B + 1), p_S_sidak=1.0 - (1.0 - pw) ** n, n_exceed=n_ex,
                         n_shuffles=B, status="ok"))
    t = pd.DataFrame(rows)
    cols = ["gene", "entry_id", "entry_gene", "locus_indicator", "species", "length", "n_windows_scorable",
            "n_windows_skipped", "best_start", "best_site", "best_score_bits", "best_p_window", "p_S",
            "p_S_sidak", "n_exceed", "n_shuffles", "status"]
    t = t.reindex(columns=cols).sort_values(["gene", "p_S", "best_score_bits"], ascending=[True, True, False])
    man = dict(scanner="protein_to_per_sequence.py", version=VERSION, alphabet="protein",
               matrix=os.path.basename(pwm_path), fasta=os.path.basename(FASTA), w=W,
               width=int(L), kept_matrix_rows=[int(i) for i in np.flatnonzero(kept)],
               statistic="best window score (bits)", p_S="per-sequence residue-shuffle empirical p",
               n_shuffles=N_SHUFFLES, stage2_shuffles=STAGE2_SHUFFLES, stage2_max_exceed=STAGE2_MAX_EXCEED,
               seed=SEED, background=dict(zip(pws.AA20, map(float, bg))),
               top_score=float(wi.max(1).sum() / pws.SCORE_SCALE),
               null_tail=dict(score_scale=pws.SCORE_SCALE, offset=int(off), tail=[float(x) for x in tail]),
               logodds=np.round(lo, 6).tolist(),
               combined=dict(n_genes=int(t.gene.nunique()), n_sequences=int(len(t)),
                             n_sequences_tested=int((t.status == "ok").sum()),
                             n_p05=int((t.p_S < 0.05).sum()), n_sidak_p05=int((t.p_S_sidak < 0.05).sum())))
    return t, man


if __name__ == "__main__":
    t0 = time.time()
    recs = pws.fasta_read(FASTA)
    bg = pws.fasta_background(recs.values())
    print(f"{len(recs)} proteins from {FASTA}")
    for m in MATRICES:
        t1 = time.time()
        out = os.path.join(OUT_ROOT, os.path.splitext(os.path.basename(m))[0])
        os.makedirs(out, exist_ok=True)
        t, man = scan_matrix(m, recs, bg)
        t.to_csv(f"{out}/per_sequence.tsv", sep="\t", index=False)
        with open(f"{out}/manifest.json", "w") as fh:
            json.dump(man, fh, indent=1)
        c = man["combined"]
        print(f"{os.path.basename(m)}: width {man['width']}, ceiling {man['top_score']:.2f} bits | "
              f"{c['n_sequences_tested']} scored | p_S<0.05: {c['n_p05']} | Sidak p<0.05: {c['n_sidak_p05']} | "
              f"{time.time() - t1:.0f} s -> {out}/")
    print(f"elapsed: {time.time() - t0:.0f} s")
