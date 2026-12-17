# protein-motif-origin

**In which clade did a protein motif arise?**

`origin_scan.py` scans a family of orthologous proteins for a motif with FIMO, decides which species carry the motif,
and places its origin on a time-calibrated tree of 332 budding yeast species (Saccharomycotina).

## Install

Needs macOS or Linux. MEME Suite has no native Windows version; use WSL.

```bash
conda env create -f environment.yml
conda activate motif-origin
python origin_scan.py --check-inputs    # checks the input files and FIMO; writes nothing
```

The results were produced with Python 3.11.17, FIMO 5.5.9, numpy 2.4.6, pandas 3.1.1, scipy 1.17.1,
matplotlib 3.10.9, biopython 1.88 and logomaker 0.8.6.

## Run

Run from this folder:

```bash
python -u origin_scan.py --out origin_scan_v3_FIMO_w0     # reproduces the results: all 7 pairs in data/combos.tsv
python -u origin_scan.py --combos my_pairs.tsv --out my_run
python origin_scan.py --help
```

The defaults are the settings used for the results: FIMO scanner, matrix as given (`--w 0`), q < 0.10.
Each pair takes a few seconds.

| option | default | meaning |
|---|---|---|
| `--combos` | `data/combos.tsv` | table of FASTA and matrix pairs to run |
| `--out` | `origin_scan` | output folder; a zip of it is written next to it |
| `--fdr-alpha` | `0.1` | q-value threshold for calling a motif |
| `--fimo-bin` | `fimo` | path to the FIMO executable |
| `--tree`, `--metadata` | files in `data/tree/` | species tree and species table |
| `--scanners` | `fimo` | `pwm` selects a built-in scanner instead of FIMO |
| `--w` | `0` | `1` scores residues of the same chemical class equally |

## How it works

1. **Scan.** FIMO finds the best site in each protein, using the amino-acid composition of the FASTA as background. The
   site p-value is corrected for the number of positions in the protein (Šidák), then across proteins
   (Benjamini–Hochberg). A protein carries the motif if q < 0.10. With long matrices, weak matches can also pass, so check
   `best_site` and `best_score_bits` in `per_sequence.tsv`.
2. **Species.** A species carries the motif if any of its proteins does. Species that split less than 5 Myr ago share
   one vote.
3. **Deep-origin check.** At each of the five deepest splits along the tree backbone, carriers on both sides are tested
   against a 5% chance rate (binomial). If both sides are enriched (p ≤ 0.01), the deepest such split is reported as
   "at or before X Myr" and step 4 is skipped.
4. **Carrier walks.** Otherwise, the lineage of each carrier is followed towards the root. Each clade on the way is
   tested for more carriers inside than outside (Fisher) and than expected by chance (binomial). A walk stops after two
   added groups in a row without a carrier, and the best-supported clade is kept. The origin is placed on the branch
   leading to that clade, and reported as crown age to stem age.

## Inputs

- **FASTA** (`data/fasta/`): orthologs of one protein family. The species is read from the prefix of the sequence ID
  (`NaCastelli` in `>NaCastelli_004660`), which must match `Locus_indicator` in the species table. *S. cerevisiae* and
  *C. albicans* systematic names are recognised directly.
- **Matrix** (`data/matrices/`): CSV with one row per motif position and one column per amino acid. Cells are residue
  probability × column information content, in bits. All-zero rows (alignment gaps) are dropped. Log-odds matrices
  are rejected.
- **Pairs table** (`data/combos.tsv`): columns `fasta` and `matrix`, with paths relative to the table.
- **Tree and species table** (`data/tree/`): Newick tree with branch lengths in units of 100 Myr, and a CSV of species
  names, sequence ID prefixes, clades and colours.

| FASTA | proteins | matrix |
|---|---|---|
| `gcn4_orthologs` | 325 | `Gcn4PSSM-node_436_259to270`, `_302to308`, `_357to366` |
| `YCR039C_MATALPHA2` | 111 | `MATALPHA2PSSM-node_585_184to194` |
| `C4_04000W_A_MET4_YNL103W_MET4` | 242 | `MET4PSSM-node_585_519to543` |
| `C4_04000W_A_MET4_YNL103W_MET4_plusMET28early` (adds 58 Met28 orthologs from early-branching clades) | 300 | `MET4PSSM-node_585_519to543` |
| `C4_05680W_A_PHO4_CaGlabrata_002679_PHO4_YFR034C_PHO4_dedup` | 203 | `PHO4PSSM-node_507_1223to1315` |

## Outputs

`<out>/summary.tsv` has one row per pair, with the number of carriers and the inferred origin. Details are in
`<out>/<fasta>/<matrix>/`:

| file | content |
|---|---|
| `pwm_w0.png`, `.tsv` | motif logo and log-odds matrix |
| `position_vs_score.png` | best-site score against position in the protein |
| `w0/per_sequence.tsv` | best site, score, p, q and call for each protein |
| `w0/species_calls.tsv` | call per species: `motif`, `below_cut` (p < 0.05 but not called) or `absent` |
| `w0/origins.tsv` | age, support and clades of each origin |
| `w0/origin_tree.png` | tree with carriers and the origin marked |
| `w0/deep_origin_precheck.tsv` | results of step 3 |
| `w0/carrier_walks.tsv`, `.png` | results of step 4, when it runs |
| `w0/cutoff_plot.png`, `manifest.json`, `*.meme` | ranked scores, run settings and the motif given to FIMO |

## Code

| file | role |
|---|---|
| `origin_scan.py` | the program to run |
| `pwm_scan.py` | matrix and FASTA reading, background, log-odds |
| `protein_to_per_sequence.py` | header parsing, built-in scanner |
| `clade_presence.py` | tree loading, species votes |
| `target_clade_screen.py` | clade enrichment test |

Only `origin_scan.py` is meant to be run. The other files are libraries for it, and their comments also describe
stand-alone uses that need files not included here.

## Output folder: `origin_scan_results`

Results of the motif scan (FIMO, matrix as given, q < 0.10) and origin test for seven FASTA and matrix pairs.
Results are stored as `<protein family>/<motif>/`.

### Top level

| file | content |
|---|---|
| `summary.tsv` | one row per pair: proteins scanned, number of carriers, inferred origin and its support |
| `combos_v3.tsv`, `combos_v3_met28.tsv`, `combos_v3_motif3.tsv` | FASTA and matrix pairs used in each run |
| `README_batch.txt` | notes on how the batch was assembled |

### In each motif folder

| file | content |
|---|---|
| `pwm_w0.png`, `pwm_w0.tsv` | motif logo and scoring matrix (probability, information content and log-odds per residue) |
| `position_vs_score.png` | best-site score against its relative position in each protein |
| `w0/per_sequence.tsv` | one row per protein: best site, position, score, p-value, q-value and whether the motif was called |
| `w0/species_calls.tsv` | one row per species with an ortholog: `motif` (called), `below_cut` (p < 0.05 but not called) or `absent` |
| `w0/cutoff_plot.png` | ranked best-site scores and q-values |
| `w0/deep_origin_precheck.tsv` | test for a deep origin at five splits along the tree backbone, starting at the root |
| `w0/carrier_walks.tsv`, `w0/carrier_walks.png` | clade tests along the lineage of each carrier species; only present when the pre-check found no deep origin |
| `w0/origins.tsv` | inferred origin: crown and stem age (Myr), carriers inside and outside the clade, p-values and clades included |
| `w0/origin_tree.png` | species tree with the carriers and the inferred origin marked |
| `w0/<motif>_w0.meme` | motif file given to FIMO |
| `w0/manifest.json` | run settings, FIMO version and command, background amino-acid frequencies |

`w0` means the matrix was used as given, with no chemical-class smoothing.

### Motif folders

The description above applies to each of these folders:

| protein | folder | carrier walks |
|---|---|---|
| Gcn4, motif 1 | `gcn4_orthologs/Gcn4PSSM-node_436_259to270/` | no |
| Gcn4, motif 2 | `gcn4_orthologs/Gcn4PSSM-node_436_302to308/` | no |
| Gcn4, motif 3 | `gcn4_orthologs/Gcn4PSSM-node_436_357to366/` | yes |
| MATα2 | `YCR039C_MATALPHA2/MATALPHA2PSSM-node_585_184to194/` | yes |
| Met4 | `C4_04000W_A_MET4_YNL103W_MET4/MET4PSSM-node_585_519to543/` | no |
| Met4, plus 58 Met28 orthologs from early-branching clades | `C4_04000W_A_MET4_YNL103W_MET4_plusMET28early/MET4PSSM-node_585_519to543/` | no |
| Pho4 | `C4_05680W_A_PHO4_CaGlabrata_002679_PHO4_YFR034C_PHO4_dedup/PHO4PSSM-node_507_1223to1315/` | yes |
## Data source

The 332-species time-calibrated tree is from Shen *et al.* (2018), *Cell* 175:1533–1545,
[doi:10.1016/j.cell.2018.10.023](https://doi.org/10.1016/j.cell.2018.10.023). Tip names have been updated.
Please cite that paper if you use the tree.

## Generative AI acknowledgement
This code was written by/with Claude Science *Beta*
