# Release notes — v2.0.0

Released 2026-12-05. Supersedes v1.0.0 (2026-12-01).

---

## What changed

**One new configuration.** HG005, a Chinese son unrelated to the CEPH individual
and to the Ashkenazi trio already in the panel, at chr20 ONT SUP 29×. The panel is
now **13 configurations from five individuals across three ancestries**.

**A five-class classification** replaces the three-way grouping used in v1.0.0.

**Every pooled statistic recomputed.**

| Quantity | v1.0.0 | **v2.0.0** |
|---|---:|---:|
| Configurations | 12 | **13** |
| Individuals | 4 | **5** |
| Ancestries | 2 | **3** |
| Baseline indel misses | 17,608 | **18,318** |
| No candidate centre | 3,086 (17.5%) | **3,270 (17.85%)** |
| Recovered by one centred window | 1,132 (36.68%) | **1,225 (37.46%)** |
| Share of all misses recovered | 6.43% | **6.69%** |
| Reviewed sites | 14,522 | **15,048** |
| Recovered among reviewed | 3 (0.02%) | **3 (0.02%)** |
| Unique loci | 7,636 | **7,942** |
| Heterogeneity I² | 82.2% | **84.3%** |

---

## The five classes

The `class_v3` column of `per_site_classification_v4.csv` uses the scheme in the
manuscript:

| Class | n | Share |
|---|---:|---:|
| Not centre-judged, recovered by intervention | 1,225 | 6.69% |
| Not centre-judged, not recovered | 2,045 | 11.16% |
| Reviewed, truth allele present, filtered at QUAL < 2 | 3,930 | 21.45% |
| Reviewed, truth allele present, passing the threshold | 4,142 | 22.61% |
| Reviewed, truth allele absent from the output | 6,976 | 38.08% |

---

## Why the `judged_wrong` label was misleading

v1.0.0 grouped every reviewed miss under `judged_wrong`, which reads as "the
caller assigned the wrong allele". That reading is wrong.

We resolved the query and truth genotypes for 2,045 reviewed records across five
configurations. **In 2,044 of them the truth allele is present and only the
genotype differs** — either allele dose (one side heterozygous, the other
homozygous) or multiallelic incompleteness (the truth carries several alternate
alleles and the call carries one or two of them). One site on HG002 chromosome 20
carries an identical genotype in callset and truth and is reported as
undetermined rather than assigned to either mechanism.

The `class_v2` column is retained so that v1.0.0 analyses remain reproducible, but
**new work should use `class_v3`**.

---

## Files

| File | Status |
|---|---|
| `data/per_site_classification_v4.csv` | **new** — 18,318 rows, has `class_v3` |
| `data/annotation_set_v4.csv` | **new** — 18,318 rows, includes HG005 features |
| `data/per_dataset_forest.csv` | **updated** — 13 rows |
| `data/FIELD_DICTIONARY.md` | **rewritten** — five classes, HG005 note |
| `data/per_site_classification_v2.csv` | retained from v1.0.0 for comparison |
| `code/` | scripts now read the v4 tables; paths resolved at runtime |
| `figures/` | regenerated; Figure 1 has 13 bars |

---

## A note on HG005

HG005 is scored against the **standard** NIST v4.2.1 benchmark BED rather than the
`noinconsistent` BED used for the other four individuals, because the Chinese-trio
release does not include the latter. The standard BED is the wider of the two
(2,504 Mb / 779,771 intervals, against 2,542 Mb / 481,622 for HG002), and the HG005
truth set is smaller (9,565 chr20 indels against 12,571 for HG002).

Its point estimates are the highest in the panel: 25.9% not centre-judged
(95% CI 22.8–29.3) and 50.5% recovered (43.4–57.7). Both intervals overlap those
of other configurations.

Dropping HG005 returns the pooled not-centre-judged fraction to 17.53%
(16.97–18.09) and within-class recovery to 36.68% (35.00–38.40), against 17.85%
and 37.46% with it included. **The conclusion does not depend on this
configuration.**

The reviewed class behaved more cleanly here than anywhere else in the panel:
none of its 526 sites was recovered, against 3 of 15,048 pooled.

---

## Reproducibility

`code/make_figures.py` uses no random number generator. Re-running it on the
archived tables reproduces all five figures with a maximum pixel difference of
zero, verified against the version shipped in the manuscript.

It resolves its input directory at runtime: `INDEL_AUDIT_ROOT` if set, otherwise it
walks up from the script location looking for a folder that contains the tables.
No absolute paths appear anywhere in `code/`.
