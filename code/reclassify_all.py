# -*- coding: utf-8 -*-
"""M1 revision: reclassify every miss by candidate-BED centre across all 12 datasets.

New scheme (v2), four classes:
  not centre-judged   : no candidate window centred on the truth position
  judged, reference   : centre present, full-alignment record is a reference call
  judged, wrong allele: centre present, full-alignment record is a variant, not equivalent
  judged, no output   : centre present, but no full-alignment record at all
"""
import csv
import glob
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bisect

import _paths  # noqa: E402
B = _paths.root()


SPECS = [
    ("HG001_chr20_SUP_60x",  "hg001-chr20",  "calls15",      "results/miss_all_hg001_outcomes.csv",      "chr20"),
    ("HG002_chr20_SUP_38x",  "hg002-modern", "calls",        "results/miss_all_chr20_outcomes.csv",      "chr20"),
    ("HG002_chr20_SUP_30x",  "hg002-modern", "calls15_d30",  "results/miss_all_d30_outcomes.csv",        "chr20"),
    ("HG002_chr20_SUP_20x",  "hg002-modern", "calls15_d20",  "results/miss_all_d20_outcomes.csv",        "chr20"),
    ("HG002_chr21_SUP_38x",  "hg002-chr21",  "calls_af0.15", "results/miss_all_chr21_outcomes.csv",      "chr21"),
    ("HG002_chr22_SUP_38x",  "hg002-chr22",  "calls15",      "results/miss_all_chr22_outcomes.csv",      "chr22"),
    ("HG003_chr20_SUP_60x",  "hg003-chr20",  "calls15",      "results/miss_all_hg003_outcomes.csv",      "chr20"),
    ("HG003_chr20_SUP_82x",  "hg003-chr20",  "calls80",      "results/miss_all_d80_outcomes.csv",        "chr20"),
    ("HG003_chr20_HAC_60x",  "hg003-chr20",  "calls_hac15",  "results/miss_all_hac_outcomes.csv",        "chr20"),
    ("HG003_chr22_SUP_60x",  "hg003-chr20",  "calls22",      "results/miss_all_hg003_c22_outcomes.csv",  "chr22"),
    ("HG004_chr20_SUP_60x",  "hg004-chr20",  "calls15",      "results/miss_all_hg004_outcomes.csv",      "chr20"),
    ("HG002_chr20_HiFi_51x", "hg002-pacbio", "calls_hifi15", "results/miss_all_hifi_outcomes.csv",       "chr20"),
]

OUT = os.path.join(B, "results_v2")
os.makedirs(OUT, exist_ok=True)

summary = []
detail_rows = []

for label, d, run, outc, ct in SPECS:
    bed_dir = os.path.join(B, d, run, "tmp", "full_alignment_output", "candidate_bed")
    centres = set()
    for f in glob.glob(os.path.join(bed_dir, f"{ct}.*_*")):
        base = os.path.basename(f)
        if base.startswith("FULL_ALN") or base == "qual":
            continue
        with open(f) as fh:
            for line in fh:
                p = line.split()
                if len(p) >= 3:
                    try:
                        centres.add(int(p[1]) + 17)
                    except ValueError:
                        pass
    rows = list(csv.DictReader(open(os.path.join(B, d, outc), encoding="utf-8-sig")))
    cnt = {"not_centre_judged": 0, "judged_reference": 0, "judged_wrong": 0, "judged_no_output": 0}
    rec = dict.fromkeys(cnt, 0)
    for r in rows:
        p = int(r["pos"])
        st = r["fa_baseline"]
        has_centre = p in centres
        if not has_centre:
            k = "not_centre_judged"
        elif st == "refcall":
            k = "judged_reference"
        elif st == "variant":
            k = "judged_wrong"
        else:
            k = "judged_no_output"
        cnt[k] += 1
        rec[k] += int(r["recovered"])
        detail_rows.append({
            "dataset": label, "chrom": ct, "pos": p, "ref": r["ref"], "alt": r["alt"],
            "vcf_class": st, "has_candidate_centre": int(has_centre),
            "class_v2": k, "recovered": r["recovered"],
        })
    n = len(rows)
    summary.append((label, n, cnt, rec))
    print(f"{label:<24} n={n:<6} "
          f"notjudged={cnt['not_centre_judged']:<5}{100*cnt['not_centre_judged']/n:>5.1f}%  "
          f"ref={cnt['judged_reference']:<5} wrong={cnt['judged_wrong']:<6} "
          f"noout={cnt['judged_no_output']:<4}")

print("\n" + "=" * 96)
print("POOLED (v2)")
tot = {k: 0 for k in ("not_centre_judged", "judged_reference", "judged_wrong", "judged_no_output")}
totrec = dict.fromkeys(tot, 0)
N = 0
for label, n, cnt, rec in summary:
    N += n
    for k in tot:
        tot[k] += cnt[k]
        totrec[k] += rec[k]
print(f"{'class':<22}{'n':>8}{'share':>9}{'recovered':>11}{'rate':>9}")
for k in ("not_centre_judged", "judged_reference", "judged_wrong", "judged_no_output"):
    print(f"{k:<22}{tot[k]:>8,}{100*tot[k]/N:>8.2f}%{totrec[k]:>11,}{100*totrec[k]/max(1,tot[k]):>8.2f}%")
print(f"{'TOTAL':<22}{N:>8,}")

with open(os.path.join(OUT, "per_site_classification_v2.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(detail_rows[0].keys()))
    w.writeheader()
    w.writerows(detail_rows)
print(f"\nwrote {len(detail_rows):,} rows -> results_v2/per_site_classification_v2.csv")
