# -*- coding: utf-8 -*-
"""Recompute recovery in the v2 class for all four --ref_pct_full arms."""
import csv
import glob
import gzip
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import _paths  # noqa: E402
B = _paths.root()

BED_DIR = os.path.join(B, "hg002-modern", "calls", "tmp", "full_alignment_output", "candidate_bed")
INJ = os.path.join(B, "hg002-modern", "results", "miss_all_chr20_outcomes.csv")

ARMS = [
    ("0.1 (default)", os.path.join(B, "hg002-modern", "evaluation", "pass_only", "happy.vcf.gz")),
    ("0.2", os.path.join(B, "hg002-modern", "evaluation", "ref0.2_pass", "happy.vcf.gz")),
    ("0.3", os.path.join(B, "hg002-modern", "evaluation", "ref0.3_pass", "happy.vcf.gz")),
    ("0.5", os.path.join(B, "hg002-modern", "evaluation", "ref50_pass", "happy.vcf.gz")),
]

centres = set()
for f in glob.glob(os.path.join(BED_DIR, "chr20.*_13")):
    with open(f) as fh:
        for line in fh:
            p = line.split()
            if len(p) >= 3:
                centres.add(int(p[1]) + 17)

miss = list(csv.DictReader(open(INJ, encoding="utf-8-sig")))
print(f"baseline misses           : {len(miss):,}")
ncj = [r for r in miss if int(r["pos"]) not in centres]
print(f"not centre-judged (v2)    : {len(ncj):,}")
print(f"judged                    : {len(miss)-len(ncj):,}\n")


def tp_positions(path):
    tp = set()
    if not os.path.exists(path):
        return None
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            fmt = f[8].split(":")
            tr = dict(zip(fmt, f[9].split(":")))
            if tr.get("BD") == "TP":
                tp.add(int(f[1]))
    return tp


print(f"{'--ref_pct_full':<16}{'TP sites':>10}{'recovered':>11}{'class rate':>12}{'share of all':>14}")
for lab, path in ARMS:
    tp = tp_positions(path)
    if tp is None:
        print(f"{lab:<16}{'MISSING':>10}")
        continue
    k = sum(1 for r in ncj if int(r["pos"]) in tp)
    n = len(ncj)
    print(f"{lab:<16}{len(tp):>10,}{k:>11}{100*k/n:>11.2f}%{100*k/len(miss):>13.2f}%")
