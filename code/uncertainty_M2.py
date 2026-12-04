# -*- coding: utf-8 -*-
"""M2: clustering-aware uncertainty, unique loci, and per-dataset forest data."""
import csv
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import math
import random
from collections import defaultdict

import _paths  # noqa: E402
B = _paths.root()

P = os.path.join(_paths.results(), "per_site_classification_v4.csv")
rows = list(csv.DictReader(open(P, encoding="utf-8-sig")))

never = [r for r in rows if r["class_v2"] == "not_centre_judged"]
judged = [r for r in rows if r["class_v2"] != "not_centre_judged"]

print(f"total sites          : {len(rows):,}")
print(f"not centre-judged    : {len(never):,}")
print(f"judged               : {len(judged):,}")

# ---- unique loci ----
loci_all = set((r["chrom"], r["pos"]) for r in rows)
loci_never = set((r["chrom"], r["pos"]) for r in never)
print(f"\nunique loci, all      : {len(loci_all):,}")
print(f"unique loci, never    : {len(loci_never):,}")

# how many configurations does each locus appear in?
occ = defaultdict(int)
for r in rows:
    occ[(r["chrom"], r["pos"])] += 1
dist = defaultdict(int)
for v in occ.values():
    dist[v] += 1
print("\nconfigurations per locus (all sites):")
for k in sorted(dist):
    print(f"  {k:>2} config(s): {dist[k]:>6,} loci")

occ_n = defaultdict(int)
for r in never:
    occ_n[(r["chrom"], r["pos"])] += 1
dist_n = defaultdict(int)
for v in occ_n.values():
    dist_n[v] += 1
print("\nconfigurations per locus (never-judged sites):")
for k in sorted(dist_n):
    print(f"  {k:>2} config(s): {dist_n[k]:>6,} loci")


def wilson(k, n, z=1.96):
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return p, (c - h) / d, (c + h) / d


k = sum(int(r["recovered"]) for r in never)
n = len(never)
p, lo, hi = wilson(k, n)
print(f"\n=== pooled never-judged recovery ===")
print(f"  naive Wilson        : {100*k/n:.2f}%  [{100*lo:.2f}, {100*hi:.2f}]   ({k:,}/{n:,})")

# ---- cluster bootstrap over datasets ----
by_ds = defaultdict(lambda: [0, 0])
for r in never:
    by_ds[r["dataset"]][0] += 1
    by_ds[r["dataset"]][1] += int(r["recovered"])
datasets = list(by_ds)
print(f"\n  datasets            : {len(datasets)}")

random.seed(20261201)
boots = []
for _ in range(20000):
    kk = nn = 0
    for _ in range(len(datasets)):
        d = random.choice(datasets)
        kk += by_ds[d][1]
        nn += by_ds[d][0]
    if nn:
        boots.append(kk / nn)
boots.sort()
blo, bhi = boots[int(0.025 * len(boots))], boots[int(0.975 * len(boots))]
print(f"  cluster bootstrap   : {100*k/n:.2f}%  [{100*blo:.2f}, {100*bhi:.2f}]  (20000 reps, resampling datasets)")

# ---- locus-level bootstrap ----
locus_rec = defaultdict(lambda: [0, 0])
for r in never:
    key = (r["chrom"], r["pos"])
    locus_rec[key][0] += 1
    locus_rec[key][1] += int(r["recovered"])
lk = list(locus_rec)
boots2 = []
for _ in range(20000):
    kk = nn = 0
    for _ in range(len(lk)):
        d = random.choice(lk)
        kk += locus_rec[d][1]
        nn += locus_rec[d][0]
    if nn:
        boots2.append(kk / nn)
boots2.sort()
l2lo, l2hi = boots2[int(0.025 * len(boots2))], boots2[int(0.975 * len(boots2))]
print(f"  locus bootstrap     : {100*k/n:.2f}%  [{100*l2lo:.2f}, {100*l2hi:.2f}]  (resampling unique loci)")

# ---- per dataset ----
print(f"\n=== per-dataset never-judged recovery (forest data) ===")
print(f"{'dataset':<24}{'n':>7}{'rec':>6}{'rate':>8}{'95% CI':>16}")
per = []
for d in sorted(by_ds):
    nn_, kk_ = by_ds[d]
    pp, ll, hh = wilson(kk_, nn_)
    per.append((d, nn_, kk_, 100 * pp, 100 * ll, 100 * hh))
    print(f"{d:<24}{nn_:>7}{kk_:>6}{100*pp:>7.2f}%   {100*ll:.1f}-{100*hh:.1f}")

with open(os.path.join(_paths.results(), "per_dataset_forest.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["dataset", "n_never_judged", "recovered", "rate_pct", "ci_lo", "ci_hi"])
    for row in per:
        w.writerow(row)

# ---- heterogeneity: Cochran Q / I^2 on the per-dataset rates ----
ws, ys = [], []
for d, nn_, kk_, pp, _, _ in per:
    p_ = kk_ / nn_
    se = math.sqrt(p_ * (1 - p_) / nn_)
    if se > 0:
        ws.append(1 / se ** 2)
        ys.append(p_)
W = sum(ws)
pooled_fe = sum(w * y for w, y in zip(ws, ys)) / W
Q = sum(w * (y - pooled_fe) ** 2 for w, y in zip(ws, ys))
df = len(ws) - 1
I2 = max(0.0, (Q - df) / Q) * 100 if Q > 0 else 0.0
print(f"\n=== heterogeneity across datasets ===")
print(f"  Cochran Q = {Q:.1f} (df = {df}), I^2 = {I2:.1f}%")
print(f"  fixed-effect pooled = {100*pooled_fe:.2f}%")
