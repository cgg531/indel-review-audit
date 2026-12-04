# -*- coding: utf-8 -*-
"""Batch 3: M6 cost-per-recovery table and M1 discordant-site characterisation."""
import csv
import glob
import gzip
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bisect
from collections import Counter

import _paths  # noqa: E402
B = _paths.root()

BED_DIR = os.path.join(B, "hg002-modern", "calls", "tmp", "full_alignment_output", "candidate_bed")
INJ = os.path.join(B, "hg002-modern", "results", "miss_all_chr20_outcomes.csv")

# ---------------------------------------------------------------- M6
ARMS = [
    ("0.1 (default)", 18630, 9219, 501, 0.8795),
    ("0.2",           37303, 9344, 550, 0.8842),
    ("0.3",           56025, 9388, 571, 0.8856),
    ("0.5",           93366, 9403, 577, 0.8862),
]
base_rev, base_tp, base_fp, base_f1 = 18630, 9219, 501, 0.8795

print("=" * 94)
print("M6  COST PER RECOVERY  (HG002 chr20, indel)")
print("=" * 94)
print(f"{'setting':<14}{'reviews':>9}{'dRev':>9}{'TP':>7}{'dTP':>6}{'FP':>6}{'dFP':>6}"
      f"{'dF1':>8}{'rev/TP':>9}{'FP/TP':>8}")
for lab, rev, tp, fp, f1 in ARMS:
    dr, dtp, dfp = rev - base_rev, tp - base_tp, fp - base_fp
    df1 = 100 * (f1 - base_f1)
    rpt = f"{dr/dtp:.0f}" if dtp > 0 else "-"
    fpt = f"{dfp/dtp:.2f}" if dtp > 0 else "-"
    print(f"{lab:<14}{rev:>9,}{dr:>9,}{tp:>7,}{dtp:>6}{fp:>6}{dfp:>6}{df1:>8.2f}{rpt:>9}{fpt:>8}")

print("\ncomparison with other levers (same dataset):")
print(f"{'lever':<26}{'TP':>7}{'dTP':>6}{'FP':>6}{'dFP':>6}{'dF1':>8}")
for lab, tp, fp, f1 in [("--indel_min_af 0.05", 9399, 577, 0.8859),
                        ("nPoRe realignment", 9227, None, None)]:
    if fp is not None:
        print(f"{lab:<26}{tp:>7,}{tp-base_tp:>6}{fp:>6}{fp-base_fp:>6}{100*(f1-base_f1):>8.2f}")
    else:
        print(f"{lab:<26}{tp:>7,}{tp-base_tp:>6}{'-':>6}{'-':>6}{'-':>8}")

# ---------------------------------------------------------------- M1 discordance
centres = set()
for f in glob.glob(os.path.join(BED_DIR, "chr20.*_13")):
    with open(f) as fh:
        for line in fh:
            p = line.split()
            if len(p) >= 3:
                centres.add(int(p[1]) + 17)
cs = sorted(centres)


def nearest(p):
    i = bisect.bisect_left(cs, p)
    cand = []
    if i < len(cs):
        cand.append(cs[i] - p)
    if i > 0:
        cand.append(cs[i - 1] - p)
    return min(cand, key=abs)


rows = list(csv.DictReader(open(INJ, encoding="utf-8-sig")))
disc = [r for r in rows if r["fa_baseline"] != "absent" and nearest(int(r["pos"])) != 0]

print("\n" + "=" * 94)
print("M1  DISCORDANT SITES: VCF says 'reviewed', candidate BED has no centre")
print("=" * 94)
print(f"n = {len(disc)}\n")
print(f"{'pos':>10}{'allele':<18}{'VCF class':<10}{'nearest centre':>16}{'recovered':>11}")
for r in sorted(disc, key=lambda x: int(x["pos"])):
    d = nearest(int(r["pos"]))
    print(f"{r['pos']:>10}{r['ref']+'>'+r['alt']:<18}{r['fa_baseline']:<10}{d:>14} bp"
          f"{r['recovered']:>11}")

dst = [nearest(int(r["pos"])) for r in disc]
print(f"\n  distance to nearest centre: min {min(dst)}  max {max(dst)} bp")
print(f"  recovered among them      : {sum(int(r['recovered']) for r in disc)}")

# same for the reverse direction
rev = [r for r in rows if r["fa_baseline"] == "absent" and nearest(int(r["pos"])) == 0]
print(f"\n  reverse discordance (VCF absent but centre present): {len(rev)}")
