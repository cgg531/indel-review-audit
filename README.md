# Per-site audit of indel misses in Clair3 v2.0.2

Data and analysis code accompanying the manuscript *"Missed indels in two-stage
long-read variant callers: candidate centring, review cost, and a targeted PEPPER
experiment"*.

**Version 2.0** — adds the HG005 configuration (13 configurations, five
individuals) and the five-class classification. See [RELEASE_NOTES](RELEASE_NOTES_v2.0.0.md)
for what changed from v1.0.0.

---

## What this repository contains

```
data/     per-site tables and the field dictionary
code/     scripts that regenerate the tables and the figures
figures/  the five figures (PNG 300 dpi and PDF) and the four table CSVs
```

---

## The dataset in one paragraph

We enumerated every baseline indel miss in 13 sample–chromosome configurations of
Clair3 v2.0.2 (five GIAB individuals; 12 ONT, one PacBio HiFi; 20–82×; chr20,
chr21, chr22), giving **18,318 sites**. For each site we recorded whether the run
had placed a candidate window centred on it, then added one 34 bp window at the
true position and replayed the full-alignment and merge stages with all other
inputs fixed.

**3,270 sites (17.85%) had no centred candidate**; one centred review recovered
**1,225 of them (37.46%)**, which is 6.69% of all baseline misses. Of the 15,048
sites that already had a centre, **3 were recovered (0.02%)**, consistent with the
intervention being a no-op there.

The remaining loss sits downstream. For 53.6% of reviewed misses the correct
allele is already present in the full-alignment output, and what removes those
calls is the PASS threshold or the genotype assignment.

---

## Files

| File | Rows | Contents |
|---|---:|---|
| `data/annotation_set_v4.csv` | 18,318 | configuration, site, truth alleles, baseline full-alignment state, pileup GQ/depth/AF, homopolymer length, signed indel length, intervention outcome |
| `data/per_site_classification_v4.csv` | 18,318 | the five-class classification used in the paper, plus the coarse `class_v2` grouping |
| `data/per_dataset_forest.csv` | 13 | per-configuration counts and 95% Wilson intervals |
| `data/FIELD_DICTIONARY.md` | — | every column, plus the five class definitions |

`data/per_site_classification_v2.csv` is retained from v1.0.0 for comparison only.
**Use `per_site_classification_v4.csv` and the `class_v3` column for any new
analysis.** The `judged_wrong` label in the v2 file is superseded; see the field
dictionary for why it was misleading.

---

## The 13 configurations

| Individual | Ancestry | Configurations |
|---|---|---|
| HG001 | CEPH/Utah | chr20 ONT SUP 60× |
| HG002 | Ashkenazi | chr20 SUP 20×/30×/38×, chr21 SUP 38×, chr22 SUP 38×, chr20 HiFi 51× |
| HG003 | Ashkenazi | chr20 SUP 60×/82×, chr20 HAC 60×, chr22 SUP 60× |
| HG004 | Ashkenazi | chr20 ONT SUP 60× |
| HG005 | Chinese | chr20 ONT SUP 29× |

HG005 is the one configuration scored against the standard NIST v4.2.1 benchmark
BED rather than the `noinconsistent` BED, because the Chinese-trio release does
not ship the latter. Dropping it returns the pooled rate to 17.53% (95% CI
16.97–18.09) and within-class recovery to 36.68% (35.00–38.40); the intervals
overlap the full-panel values.

---

## Reproducing

```bash
python code/make_figures.py       # all five figures, from the archived tables
python code/features_v2.py        # feature AUCs and binned recovery rates
python code/uncertainty_M2.py     # forest table, Wilson and cluster-bootstrap intervals
```

These three run against the archived tables alone. `build_annotation.py`,
`reclassify_all.py`, `arms_v2.py` and `batch3_M6_M1.py` need the original caller
run directories, which are not distributed; they are included so that the
classification and statistics can be inspected step by step.

The scripts resolve their input directory at runtime — no absolute paths. They
look for `INDEL_AUDIT_ROOT`, then walk up from the script location looking for a
folder containing the tables. See `code/README.md`.

**`make_figures.py` uses no random number generator.** Re-running it reproduces
the published figures pixel for pixel.

---

## Input data

All sequencing inputs are public GIAB reference materials. The input BAMs are not
distributed here; download them from
`https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/`. The reference is
GCA_000001405.15_GRCh38_no_alt; the chr20 sequence MD5 is
`b18e6c531b0bd70e949a7fc20859cb01`.

---

## Citing

If you use these tables, please cite the manuscript and this repository:

```
Cui G, Zu J. Per-site audit of indel misses in Clair3 v2.0.2.
GitHub release v2.0.0. https://github.com/cgg531/indel-review-audit
```

Archived at Zenodo: *[version DOI to be inserted on publication]*

---

## Licence

Code: MIT. Data: CC BY 4.0.
