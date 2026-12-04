# Per-site annotation set: field dictionary

Version 2.0 — matches manuscript v5.

Two linked tables are provided, covering the same 18,318 baseline indel misses.
Both are comma-separated, UTF-8 with BOM.

---

## 1. `annotation_set_v4.csv` — features for every baseline miss

**18,318 rows**, one per enumerated baseline indel miss, covering all **13
configurations** from **five** individuals (HG001–HG005).

| Column | Type | Description |
|---|---|---|
| `dataset` | string | Configuration identifier, e.g. `HG002_chr20_SUP_38x` |
| `sample` | string | GIAB individual: HG001, HG002, HG003, HG004 or HG005 |
| `chemistry` | string | `SUP`, `HAC` or `HiFi` |
| `depth` | integer | Nominal coverage of the configuration |
| `chrom` | string | Chromosome: chr20, chr21 or chr22 |
| `pos` | integer | 1-based position of the truth indel |
| `ref` | string | Reference allele from the truth set |
| `alt` | string | Alternate allele(s) from the truth set; multiallelic sites are comma-separated |
| `fa_baseline` | string | Full-alignment record state at baseline: `absent`, `refcall`, or `variant` |
| `pileup_gq` | numeric or empty | Genotype quality at the position from the pileup VCF; empty when the pileup emitted no record there |
| `pileup_dp` | numeric or empty | Pileup depth at the position |
| `pileup_af` | numeric or empty | Pileup allele fraction |
| `pileup_filter` | string | Pileup FILTER value |
| `hp_len` | integer | Reference homopolymer run length at the variant core |
| `indel_len` | integer | Signed allele length difference in bases; negative for deletions |
| `recovered` | 0/1 | 1 if the site became a true positive after one centred candidate window was injected |

---

## 2. `per_site_classification_v4.csv` — the classification used in the paper

**18,318 rows**, the same sites, classified from the candidate BED that was
actually presented to the full-alignment stage, not from call records.

| Column | Type | Description |
|---|---|---|
| `dataset` | string | Configuration identifier |
| `chrom` | string | Chromosome |
| `pos` | integer | 1-based truth position |
| `ref` | string | Truth reference allele |
| `alt` | string | Truth alternate allele(s) |
| `vcf_class` | string | Record-based label (`absent`, `refcall`, `variant`) retained for comparison with `class_v2` |
| `has_candidate_centre` | 0/1 | 1 if some candidate window in the baseline run was centred exactly on `pos` |
| `class_v2` | string | Coarse label: `not_centre_judged`, `judged_reference`, or `judged_wrong` |
| `class_v3` | string | The five-way classification used in the manuscript (below) |
| `recovered` | 0/1 | Outcome of the centred-window intervention |

### The five classes in `class_v3`

| `class_v3` value | n | Meaning |
|---|---:|---|
| `not_centre_judged` | 3,270 | No candidate window centred on the truth position |
| `reviewed_allele_present_filtered` | 3,930 | Reviewed; a record with the same reference and alternate base exists but its QUAL is below the PASS threshold of 2 |
| `reviewed_allele_present_pass` | 4,142 | Reviewed; the record passed the threshold yet the truth was still not scored as a true positive |
| `reviewed_allele_absent` | 4,164 | Reviewed; no full-alignment record at that position carries the truth allele, under either anchoring |
| `reviewed_allele_present_shifted`, `..._shifted_pass` | 2,812 | Reviewed; the same alternate sequence appears but anchored on a different reference base, i.e. matched only under the relaxed criterion |

Sites classified `not_centre_judged` are further split by `recovered` into 1,225
recovered and 2,045 not recovered.

**Note on a superseded label.** An earlier release of this dataset used the label
`judged_wrong` for the reviewed class as a whole, which suggested the caller had
assigned the wrong allele. That reading is incorrect: for 2,044 of the 2,045
reviewed records whose genotypes we resolved, the truth allele is present and only
the genotype differs. The `class_v2` column retains the old grouping for backward
compatibility; **use `class_v3` for any new analysis.**

---

## 3. `per_dataset_forest.csv`

Per-configuration counts for the not-centre-judged class, with 95% Wilson
intervals; 13 rows.

| Column | Description |
|---|---|
| `dataset` | Configuration identifier |
| `n_never_judged` | Number of not-centre-judged sites |
| `recovered` | Number recovered by the intervention |
| `rate_pct` | Recovery rate in percent |
| `ci_lo`, `ci_hi` | 95% Wilson interval bounds in percent |

---

## A note on HG005

HG005 is the one configuration scored against the **standard** NIST v4.2.1
benchmark BED rather than the `noinconsistent` BED, because the Chinese-trio
release does not ship the latter. The standard BED is the wider of the two
(2,504 Mb in 779,771 intervals, against 2,542 Mb in 481,622 for HG002). Its truth
set is also smaller, with 9,565 chr20 indels against 12,571 for HG002.

Dropping HG005 returns the pooled not-centre-judged fraction to 17.53%
(95% CI 16.97–18.09) and within-class recovery to 36.68% (35.00–38.40), against
17.85% and 37.46% with it included; the two intervals overlap.

---

## Reproducing the tables

`code/build_annotation.py` regenerates the annotation table;
`code/reclassify_all.py` regenerates the classification table from the candidate
BEDs plus the per-configuration outcome files;
`code/uncertainty_M2.py` produces the forest table and the bootstrap intervals;
`code/make_figures.py` produces every figure.

The candidate BEDs and per-site outcome files themselves are large intermediate
artefacts of the caller runs. They are regenerated by replaying Clair3 with the
documented parameters; the scripts operate on those regenerated files.
