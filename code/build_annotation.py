# -*- coding: utf-8 -*-
"""Build the unified per-site annotation table with features.

For every baseline Indel miss across all datasets, attach:
  - dataset identity (sample / chemistry / depth / chromosome)
  - the baseline pipeline state and the interventional outcome
  - features: pileup GQ, pileup depth, pileup AF, homopolymer length, indel length
"""
import csv
import gzip
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _paths  # noqa: E402
BASE = _paths.root()


REFS = {
    "chr20": os.path.join(BASE, "hg002-modern", "data", "GRCh38_no_alt_chr20.fa"),
    "chr21": os.path.join(BASE, "hg002-chr21", "data", "chr21.fa"),
    "chr22": os.path.join(BASE, "hg002-chr22", "data", "chr22.fa"),
}

# label, sample, chemistry, depth, dir, pileup, outcomes, chrom
SPECS = [
    ("HG001_chr20_SUP_60x", "HG001", "SUP", 60, "hg001-chr20", "calls15/pileup.vcf.gz", "results/miss_all_hg001_outcomes.csv", "chr20"),
    ("HG002_chr20_SUP_38x", "HG002", "SUP", 38, "hg002-modern", "calls/pileup.vcf.gz", "results/miss_all_chr20_outcomes.csv", "chr20"),
    ("HG002_chr20_SUP_30x", "HG002", "SUP", 30, "hg002-modern", "calls15_d30/pileup.vcf.gz", "results/miss_all_d30_outcomes.csv", "chr20"),
    ("HG002_chr20_SUP_20x", "HG002", "SUP", 20, "hg002-modern", "calls15_d20/pileup.vcf.gz", "results/miss_all_d20_outcomes.csv", "chr20"),
    ("HG002_chr21_SUP_38x", "HG002", "SUP", 38, "hg002-chr21", "calls_af0.15/pileup.vcf.gz", "results/miss_all_chr21_outcomes.csv", "chr21"),
    ("HG002_chr22_SUP_38x", "HG002", "SUP", 38, "hg002-chr22", "calls15/pileup.vcf.gz", "results/miss_all_chr22_outcomes.csv", "chr22"),
    ("HG003_chr20_SUP_60x", "HG003", "SUP", 60, "hg003-chr20", "calls15/pileup.vcf.gz", "results/miss_all_hg003_outcomes.csv", "chr20"),
    ("HG003_chr20_HAC_60x", "HG003", "HAC", 60, "hg003-chr20", "calls_hac15/pileup.vcf.gz", "results/miss_all_hac_outcomes.csv", "chr20"),
    ("HG003_chr22_SUP_60x", "HG003", "SUP", 60, "hg003-chr20", "calls22/pileup.vcf.gz", "results/miss_all_hg003_c22_outcomes.csv", "chr22"),
    ("HG004_chr20_SUP_60x", "HG004", "SUP", 60, "hg004-chr20", "calls15/pileup.vcf.gz", "results/miss_all_hg004_outcomes.csv", "chr20"),
    ("HG003_chr20_SUP_82x", "HG003", "SUP", 82, "hg003-chr20", "calls80/pileup.vcf.gz", "results/miss_all_d80_outcomes.csv", "chr20"),
    ("HG002_chr20_HiFi_51x", "HG002", "HiFi", 51, "hg002-pacbio", "calls_hifi15/pileup.vcf.gz", "results/miss_all_hifi_outcomes.csv", "chr20"),
]

_cache = {}


def load_ref(chrom):
    if chrom in _cache:
        return _cache[chrom]
    seq = []
    for line in open(REFS[chrom]):
        if not line.startswith(">"):
            seq.append(line.strip())
    s = "".join(seq).upper()
    _cache[chrom] = s
    return s


def hp_run(R, i0):
    if i0 < 0 or i0 >= len(R):
        return 0
    b = R[i0]
    x = i0
    while x > 0 and R[x - 1] == b:
        x -= 1
    y = i0
    while y + 1 < len(R) and R[y + 1] == b:
        y += 1
    return y - x + 1


def core_pos_1based(pos, ref, alt):
    r, s = ref.upper(), alt.upper()
    p = 0
    while p < min(len(r), len(s)) and r[p] == s[p]:
        p += 1
    return pos - 1 + p


def load_pileup(path):
    d = {}
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            fmt = f[8].split(":")
            smp = dict(zip(fmt, f[9].split(":")))
            d[int(f[1])] = (smp.get("GQ", ""), smp.get("DP", ""), smp.get("AF", ""), f[6])
    return d


rows = []
for label, sample, chem, depth, d, pile, outc, chrom in SPECS:
    p_path = os.path.join(BASE, d, pile)
    o_path = os.path.join(BASE, d, outc)
    if not (os.path.exists(p_path) and os.path.exists(o_path)):
        print(f"SKIP {label}", file=sys.stderr)
        continue
    pileup = load_pileup(p_path)
    R = load_ref(chrom)
    n = 0
    with open(o_path, encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            pos = int(r["pos"])
            ref, alt = r["ref"], r["alt"].split(",")[0]
            gq, dp, af, flt = pileup.get(pos, ("", "", "", ""))
            cp = core_pos_1based(pos, ref, alt)
            rows.append(dict(
                dataset=label, sample=sample, chemistry=chem, depth=depth,
                chrom=chrom, pos=pos, ref=ref, alt=r["alt"],
                fa_baseline=r["fa_baseline"],
                pileup_gq=gq, pileup_dp=dp, pileup_af=af, pileup_filter=flt,
                hp_len=hp_run(R, cp - 1),
                indel_len=len(alt) - len(ref),
                recovered=r["recovered"],
            ))
            n += 1
    print(f"{label}: {n}", file=sys.stderr)

out = _paths.find("annotation_set.csv")
fields = ["dataset", "sample", "chemistry", "depth", "chrom", "pos", "ref", "alt",
          "fa_baseline", "pileup_gq", "pileup_dp", "pileup_af", "pileup_filter",
          "hp_len", "indel_len", "recovered"]
with open(out, "w", newline="", encoding="utf-8-sig") as fh:
    w = csv.DictWriter(fh, fieldnames=fields)
    w.writeheader()
    w.writerows(rows)

print(f"\nwrote {out}  ({len(rows):,} rows)")
from collections import Counter
c = Counter(r["fa_baseline"] for r in rows)
print("by state:")
for k, v in c.most_common():
    print(f"  {k:<10}{v:>7}")
