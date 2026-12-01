# Figures and tables

All figure and table assets for the manuscript, one file per item.
PNG at 300 dpi for review and for pasting into Office documents; PDF is the
vector version actually included by LaTeX.

## Figures

| File | Content | Panels |
|---|---|---|
| `Figure1.png` / `.pdf` | Design and outcome of the centred-review intervention | (a) two-stage architecture with the intervention point; (b) composition of baseline misses by candidate-centre status across 12 configurations; (c) recovery rate by class, log scale, with 95% Wilson intervals |
| `Figure2.png` / `.pdf` | Centre dependence of full-alignment output | Non-reference records versus candidate-centre offset (0, +1, +2, +5, +10 bp), 2,038 misses |
| `Figure3.png` / `.pdf` | Selection by pileup quality and the cost of expanding review | (a) pileup GQ distributions by class with the GQ 8.0 cut-off; (b) indel F1 and within-class recovery versus `--ref_pct_full` |
| `Figure4.png` / `.pdf` | Variation with platform, coverage and basecalling mode | (a) ONT versus PacBio HiFi; (b) coverage series; (c) HAC versus SUP at matched 60× |
| `Figure5.png` / `.pdf` | Local features and recovery in the not-centre-judged class | (a) four feature distributions, recovered versus not recovered; (b) recovery by GQ bin including the ≥20 and missing-value bins |

## Tables

| File | Content | In the PDF |
|---|---|---|
| `Table1_per_dataset.csv` | Per-configuration misses, not-centre-judged count and fraction, recovery within each class | Table 1 |
| `Table2_pepper.csv` | Allele-level injection in PEPPER–Margin–DeepVariant on HG002 chr20 | Table 4 |
| `Table3_cost_per_recovery.csv` | Reviews, ΔTP, ΔFP, ΔF1 and reviews per recovery for each `--ref_pct_full` setting | Table 2 |
| `Table4_boundaries.csv` | Boundaries of applicability: what the panel supports and what it does not | Table 3 |

Table numbering in the PDF follows the order the floats land in; the CSV names
follow the logical order used in the revision notes.

## Data provenance

Every number is computed from per-site records, not estimated:

- Class assignment and recovery numerators: candidate BED plus the per-dataset
  `*_outcomes.csv` files (`reclassify_all.py`).
- Features: `../annotation_set.csv` (17,608 rows, 12 configurations).
- Uncertainty: cluster bootstrap over configurations, 20,000 replicates
  (`uncertainty_M2.py`).
- Cost table: hap.py outputs of the four `--ref_pct_full` arms
  (`arms_v2.py`).

## Rebuilding

```
python make_figures.py       # first pass, also writes Table1/Table2 CSVs
python make_figures2.py      # layout corrections
python make_figures3.py      # final layout pass for Figures 1, 3, 4
python make_figures_v2.py    # CURRENT version: all figures from the v2 classification
```

`make_figures_v2.py` is the authoritative script; the earlier ones are kept for
provenance. Table 3 and Table 4 CSVs are written by the short script recorded in
the revision notes.
