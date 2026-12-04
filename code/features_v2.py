# -*- coding: utf-8 -*-
"""Corrected feature analysis: v2 class, full GQ bins, univariate AUC."""
import csv
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from collections import defaultdict

import _paths  # noqa: E402
B = _paths.root()

ANN = _paths.find("annotation_set_v4.csv")
if not os.path.exists(ANN):
    ANN = _paths.find("annotation_set.csv")
CLS = os.path.join(_paths.results(), "per_site_classification_v4.csv")

ann = {}
for r in csv.DictReader(open(ANN, encoding="utf-8-sig")):
    ann[(r["dataset"], r["pos"], r["ref"], r["alt"])] = r

rows = []
missing_key = 0
for r in csv.DictReader(open(CLS, encoding="utf-8-sig")):
    k = (r["dataset"], r["pos"], r["ref"], r["alt"])
    a = ann.get(k)
    if a is None:
        missing_key += 1
        continue
    rows.append({**r, **{f"a_{k2}": v for k2, v in a.items()}})

print(f"v2 rows                : {len(list(csv.DictReader(open(CLS, encoding='utf-8-sig')))):,}")
print(f"joined rows            : {len(rows):,}")
print(f"unmatched              : {missing_key}")

never = [r for r in rows if r["class_v2"] == "not_centre_judged"]
rec = [r for r in never if r["recovered"] == "1"]
nor = [r for r in never if r["recovered"] == "0"]
print(f"\nnever-judged           : {len(never):,}  (recovered {len(rec):,}, not {len(nor):,})")


def num(r, k):
    try:
        return float(r[k])
    except (TypeError, ValueError):
        return None


def med(v):
    v = sorted(x for x in v if x is not None)
    return v[len(v) // 2] if v else float("nan")


print("\n=== feature medians: recovered vs not (never-judged class) ===")
print(f"{'feature':<22}{'recovered':>12}{'not recovered':>16}{'AUC':>8}")
feats = [("a_pileup_gq", "pileup GQ"), ("a_pileup_dp", "pileup depth"),
         ("a_hp_len", "homopolymer length"), ("a_indel_len", "signed indel length")]


def auc(pos, neg):
    """Rank-based AUC with tie handling."""
    allv = [(v, 1) for v in pos if v is not None] + [(v, 0) for v in neg if v is not None]
    allv.sort()
    ranks = {}
    i = 0
    while i < len(allv):
        j = i
        while j + 1 < len(allv) and allv[j + 1][0] == allv[i][0]:
            j += 1
        avg = (i + j) / 2 + 1
        for k in range(i, j + 1):
            ranks.setdefault(allv[k][0], avg)
        i = j + 1
    n1 = sum(1 for v in pos if v is not None)
    n0 = sum(1 for v in neg if v is not None)
    if n1 == 0 or n0 == 0:
        return float("nan")
    r1 = sum(ranks[v] for v in pos if v is not None)
    return (r1 - n1 * (n1 + 1) / 2) / (n1 * n0)


for k, lab in feats:
    a = [num(r, k) for r in rec]
    b = [num(r, k) for r in nor]
    print(f"{lab:<22}{med(a):>12.2f}{med(b):>16.2f}{auc(a, b):>8.3f}")

print("\n=== GQ bins within the never-judged class (all bins shown) ===")
bins = defaultdict(lambda: [0, 0])
for r in never:
    v = num(r, "a_pileup_gq")
    if v is None:
        k = "missing"
    elif v >= 20:
        k = ">=20"
    elif v >= 15:
        k = "15-19"
    elif v >= 10:
        k = "10-14"
    else:
        k = "8-9"          # min GQ in this class is 8.0
    bins[k][0] += 1
    bins[k][1] += int(r["recovered"])
order = ["8-9", "10-14", "15-19", ">=20", "missing"]
print(f"{'bin':<10}{'n':>7}{'recovered':>11}{'rate':>9}")
for k in order:
    nn, kk = bins[k]
    if nn:
        print(f"{k:<10}{nn:>7}{kk:>11}{100*kk/nn:>8.1f}%")
tot = sum(v[0] for v in bins.values())
print(f"{'total':<10}{tot:>7}")
with_q = sum(bins[k][0] for k in order[:4])
print(f"\n  with GQ  : {with_q:,}   missing GQ: {bins['missing'][0]:,}")
vals = [num(r, 'a_pileup_gq') for r in never if num(r, 'a_pileup_gq') is not None]
print(f"  GQ range : {min(vals):.1f} - {max(vals):.1f}")

print("\n=== homopolymer ===")
hp = defaultdict(lambda: [0, 0])
for r in never:
    v = num(r, "a_hp_len")
    if v is None:
        continue
    k = min(int(v), 12)
    hp[k][0] += 1
    hp[k][1] += int(r["recovered"])
for k in sorted(hp):
    nn, kk = hp[k]
    if nn >= 20:
        print(f"  hp={k:<3} n={nn:>5} rate={100*kk/nn:>5.1f}%")
