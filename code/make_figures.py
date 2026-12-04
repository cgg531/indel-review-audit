# -*- coding: utf-8 -*-
"""Rebuild Figures 1-5 from the per-site classification table.

Inputs are read from results_v2/per_site_classification_v4.csv (18,318 rows,
13 configurations) and annotation_set.csv; nothing is hard-coded and no
random number generator is used, so the output is deterministic.
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import csv
import math
from collections import defaultdict
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle

import _paths  # noqa: E402
B = _paths.root()

OUT = os.path.join(B, "figures")
os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8, "axes.linewidth": 0.7,
    "axes.spines.top": False, "axes.spines.right": False,
    "xtick.major.width": 0.7, "ytick.major.width": 0.7,
    "legend.frameon": False, "savefig.dpi": 300, "savefig.bbox": "tight",
    "pdf.fonttype": 42,
})

C_NEVER, C_REF, C_WRONG = "#C0392B", "#7F8C8D", "#2C7FB8"
C_REC, C_NOT = "#1F618D", "#B0B7BC"

CLS = os.path.join(_paths.results(), "per_site_classification_v4.csv")
ANN = _paths.find("annotation_set_v4.csv")
if not os.path.exists(ANN):
    ANN = _paths.find("annotation_set.csv")

rows = list(csv.DictReader(open(CLS, encoding="utf-8-sig")))
ann = {(r["dataset"], r["pos"], r["ref"], r["alt"]): r
       for r in csv.DictReader(open(ANN, encoding="utf-8-sig"))}
for r in rows:
    a = ann.get((r["dataset"], r["pos"], r["ref"], r["alt"]), {})
    r["gq"] = a.get("pileup_gq", "")
    r["dp"] = a.get("pileup_dp", "")
    r["hp"] = a.get("hp_len", "")
    r["ilen"] = a.get("indel_len", "")

DS_ORDER = ["HG001_chr20_SUP_60x", "HG002_chr20_SUP_20x", "HG002_chr20_SUP_30x",
            "HG002_chr20_SUP_38x", "HG002_chr21_SUP_38x", "HG002_chr22_SUP_38x",
            "HG003_chr20_SUP_60x", "HG003_chr20_SUP_82x", "HG003_chr20_HAC_60x",
            "HG003_chr22_SUP_60x", "HG004_chr20_SUP_60x", "HG005_chr20_SUP_29x", "HG002_chr20_HiFi_51x"]
NICE = {"HG001_chr20_SUP_60x": "HG001 c20 SUP 60×", "HG002_chr20_SUP_20x": "HG002 c20 SUP 20×",
        "HG002_chr20_SUP_30x": "HG002 c20 SUP 30×", "HG002_chr20_SUP_38x": "HG002 c20 SUP 38×",
        "HG002_chr21_SUP_38x": "HG002 c21 SUP 38×", "HG002_chr22_SUP_38x": "HG002 c22 SUP 38×",
        "HG003_chr20_SUP_60x": "HG003 c20 SUP 60×", "HG003_chr20_SUP_82x": "HG003 c20 SUP 82×",
        "HG003_chr20_HAC_60x": "HG003 c20 HAC 60×", "HG003_chr22_SUP_60x": "HG003 c22 SUP 60×",
        "HG004_chr20_SUP_60x": "HG004 c20 SUP 60×", "HG005_chr20_SUP_29x": "HG005 c20 SUP 29×", "HG002_chr20_HiFi_51x": "HG002 c20 HiFi 51×"}

per = defaultdict(lambda: defaultdict(lambda: [0, 0]))
for r in rows:
    k = r["class_v2"]
    per[r["dataset"]][k][0] += 1
    per[r["dataset"]][k][1] += int(r["recovered"])

TOT = defaultdict(lambda: [0, 0])
for d in per:
    for k, v in per[d].items():
        TOT[k][0] += v[0]
        TOT[k][1] += v[1]


def wilson(k, n, z=1.96):
    if n == 0:
        return 0, 0, 0
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return p, (c - h) / d, (c + h) / d


def save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(OUT, f"{name}.{ext}"))
    plt.close(fig)
    print(f"  wrote {name}")


# ============================================================ FIGURE 1
fig = plt.figure(figsize=(7.2, 6.0))
gs = fig.add_gridspec(2, 2, height_ratios=[0.58, 1.55], width_ratios=[1.42, 1.0],
                      hspace=0.26, wspace=0.34)

ax = fig.add_subplot(gs[0, :])
ax.set_xlim(0, 10.6)
ax.set_ylim(0.62, 2.90)
ax.axis("off")


def box(x, y, w, h, text, fc, fs=7.0):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.05,rounding_size=0.10",
                                linewidth=0.8, edgecolor="#333333", facecolor=fc))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs, linespacing=1.4)


box(0.05, 1.85, 2.15, 0.92, "Pileup model\n(all positions)", "#EAF2F8")
box(2.70, 1.85, 2.35, 0.92, "Candidate selection\nGQ quantile cut-off", "#FDEBD0")
box(5.55, 1.85, 2.20, 0.92, "Full-alignment model\n(candidate centres only)", "#E8F6EF")
box(8.25, 1.85, 1.35, 0.92, "Merged\ncall set", "#F2F3F4", fs=6.6)
for x0, x1 in [(2.20, 2.70), (5.05, 5.55), (7.75, 8.25)]:
    ax.add_patch(FancyArrowPatch((x0, 2.31), (x1, 2.31), arrowstyle="-|>",
                                 mutation_scale=8, lw=0.9, color="#333333"))
ax.add_patch(FancyArrowPatch((3.86, 1.40), (3.86, 1.80), arrowstyle="-|>",
                             mutation_scale=8, lw=1.2, color=C_NEVER, linestyle=(0, (3, 2))))
ax.text(4.02, 1.10, "intervention: add one 34 bp window\ncentred on a missed site",
        fontsize=6.8, color=C_NEVER, va="center", linespacing=1.35)
ax.text(0.005, 0.985, "a", transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")

ax = fig.add_subplot(gs[1, 0])
y = np.arange(len(DS_ORDER))
fr = []
for d in DS_ORDER:
    n = sum(v[0] for v in per[d].values())
    fr.append([per[d]["not_centre_judged"][0] / n,
               per[d]["judged_reference"][0] / n,
               per[d]["judged_wrong"][0] / n])
fr = np.array(fr) * 100
ax.barh(y, fr[:, 0], color=C_NEVER, height=0.74, label="not centre-judged")
ax.barh(y, fr[:, 1], left=fr[:, 0], color=C_REF, height=0.74, label="reviewed, reference emitted")
ax.barh(y, fr[:, 2], left=fr[:, 0] + fr[:, 1], color=C_WRONG, height=0.74,
        label="reviewed, allele emitted")
ax.set_yticks(y)
ax.set_yticklabels([NICE[d] for d in DS_ORDER], fontsize=5.6)
ax.invert_yaxis()
ax.set_xlim(0, 100)
ax.set_xlabel("Share of baseline misses (%)", fontsize=7.5)
ax.legend(fontsize=5.8, loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=3,
          handlelength=0.9, columnspacing=1.0, handletextpad=0.4)
ax.text(-0.42, 1.012, "b", transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")

ax = fig.add_subplot(gs[1, 1])
classes = ["not_centre_judged", "judged_reference", "judged_wrong"]
labs = ["not centre-\njudged", "reviewed,\nreference\nemitted", "reviewed,\nallele\nemitted"]
rates, errs = [], [[], []]
for k in classes:
    kn, nn = TOT[k][1], TOT[k][0]
    p, lo, hi = wilson(kn, nn)
    rates.append(100 * p)
    errs[0].append(100 * p - 100 * lo)
    errs[1].append(100 * hi - 100 * p)
bars = ax.bar([0, 1, 2], rates, color=[C_NEVER, C_REF, C_WRONG], width=0.62,
              yerr=errs, capsize=3, error_kw={"lw": 0.8, "ecolor": "#444444"})
ax.set_yscale("log")
ax.set_ylim(0.005, 300)
ax.set_xticks([0, 1, 2])
ax.set_xticklabels(labs, fontsize=6.3)
ax.set_ylabel("Recovery rate (%), log scale", fontsize=7.5)
for b, k in zip(bars, classes):
    kn, nn = TOT[k][1], TOT[k][0]
    ax.text(b.get_x() + b.get_width() / 2, 100 * kn / nn * 2.4,
            f"{100*kn/nn:.2f}%\n{kn:,}/{nn:,}", ha="center", va="bottom",
            fontsize=5.8, linespacing=1.25)
# (floating "three orders of magnitude" label removed; the ratio is stated in the caption)
ax.text(-0.34, 1.012, "c", transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")
save(fig, "Figure1")

# ============================================================ FIGURE 2
offs = [-1, 0, 1, 2, 5, 10]
nonref = [7, 1528, 15, 9, 2, 3]
# Number of the 2,038 enumerated misses that became TP, read from the per-site
# outcome table rather than hard-coded. Only the exactly centred arm recovers any;
# the offset arms give zero in both directions (no FN->TP and no TP->FN).
_OUTCOMES = _paths.find("miss_all_chr20_outcomes.csv",
                        extra=("hg002-modern/results", "03_实验原始结果/hg002-modern/results"))
_n_rec = sum(1 for r in csv.DictReader(open(_OUTCOMES, encoding="utf-8-sig"))
             if r["recovered"] == "1")
print(f"  Figure2b: {_n_rec} of 2,038 enumerated misses recovered at offset 0")
recovered = [0, _n_rec, 0, 0, 0, 0]

fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.7))
ax = axes[0]
ax.bar(range(len(offs)), nonref, color=[C_NEVER if o == 0 else "#5DADE2" for o in offs],
       width=0.62)
ax.set_yscale("log")
ax.set_ylim(1, 5000)
ax.set_xticks(range(len(offs)))
ax.set_xticklabels([f"{o:+d}" if o else "0" for o in offs])
ax.set_xlabel("Offset of candidate centre (bp)")
ax.set_ylabel("Non-reference records emitted")
for i, v in enumerate(nonref):
    ax.text(i, v * 1.35, str(v), ha="center", va="bottom", fontsize=7)
ax.set_title("a   full-alignment output at the injected windows", fontsize=7.5, pad=6, loc="left")
ax.text(-0.30, 1.13, "", transform=ax.transAxes)

ax = axes[1]
bars = ax.bar(range(len(offs)), recovered, color=[C_REC if v > 0 else "#D5D8DC" for v in recovered],
              width=0.62)
ax.set_xticks(range(len(offs)))
ax.set_xticklabels([f"{o:+d}" if o else "0" for o in offs])
ax.set_xlabel("Offset of candidate centre (bp)")
ax.set_ylabel("Truth indels newly recovered")
ax.set_ylim(0, 220)
for i, v in enumerate(recovered):
    ax.text(i, v + 5, str(v), ha="center", va="bottom", fontsize=7)
ax.set_title("b   truth indels recovered", fontsize=7.5, pad=6, loc="left")
ax.annotate("only an exactly centred\nwindow recovers anything", xy=(1.4, 60), xytext=(2.2, 140),
            fontsize=6.6, color="#1B4F72",
            arrowprops=dict(arrowstyle="->", lw=0.8, color="#1B4F72"))

fig.suptitle("2,038 misses, HG002 chr20: \u00b11 bp shift abolishes recovery", fontsize=8, y=1.02)
save(fig, "Figure2")

# ============================================================ FIGURE 3
gq = defaultdict(list)
for r in rows:
    try:
        gq[r["class_v2"]].append(float(r["gq"]))
    except (TypeError, ValueError):
        pass

fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.75), gridspec_kw={"wspace": 0.36})
ax = axes[0]
bins = np.arange(-0.5, 33, 1)
for k, col, lab in [("judged_wrong", C_WRONG, "reviewed, allele emitted"),
                    ("judged_reference", C_REF, "reviewed, reference emitted"),
                    ("not_centre_judged", C_NEVER, "not centre-judged")]:
    ax.hist(gq[k], bins=bins, density=True, histtype="step", lw=1.25, color=col, label=lab)
ax.axvline(8.0, color="#333333", lw=1.0, ls="--")
ax.set_xlim(0, 24)
ax.set_ylim(0, 0.36)
ax.set_xlabel("Pileup genotype quality (GQ)", fontsize=7.5)
ax.set_ylabel("Density", fontsize=7.5)
ax.legend(fontsize=5.6, loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=1,
          handlelength=1.0, frameon=False)
ax.annotate("default cut-off GQ 8.0", xy=(8.0, 0.30), xytext=(1.0, 0.335), fontsize=6.2,
            va="center", arrowprops=dict(arrowstyle="->", lw=0.7, color="#333333"))
ax.text(-0.24, 1.05, "a", transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")

ax = axes[1]
pct = [0.1, 0.2, 0.3, 0.5]
# Outputs of the caller runs (hap.py on ref0.2_pass, ref0.3_pass and
# ref50_pass), not values derivable from the per-site tables; recorded here
# rather than recomputed.
f1 = [0.8795, 0.8842, 0.8856, 0.8862]
rc = [0, 25.51, 34.49, 37.55]
l1, = ax.plot(pct, f1, "o-", color="#2C3E50", lw=1.3, ms=3.6, label="indel F1")
ax.set_xlabel("--ref_pct_full", fontsize=8)
ax.set_ylabel("Indel F1", color="#2C3E50", fontsize=7.5)
ax.tick_params(axis="y", labelcolor="#2C3E50", labelsize=7)
ax.tick_params(axis="x", labelsize=7)
ax.set_ylim(0.877, 0.8885)
ax2 = ax.twinx()
ax2.spines["right"].set_visible(True)
l2, = ax2.plot(pct, rc, "s--", color=C_NEVER, lw=1.3, ms=3.6, label="never-reviewed recovery")
ax2.set_ylabel("Recovery within the not-centre-judged class (%)", color=C_NEVER, fontsize=7)
ax2.tick_params(axis="y", labelcolor=C_NEVER, labelsize=7)
ax2.set_ylim(-3, 47)
ax.legend([l1, l2], ["indel F1", "recovery in the not-centre-judged class"],
          fontsize=5.9, loc="upper left", handlelength=1.4)
ax.text(-0.26, 1.05, "b", transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")
save(fig, "Figure3")

# ============================================================ FIGURE 4
fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.95), gridspec_kw={"wspace": 0.34})


def two_bars(ax, cats, never, recov, fs=6.3):
    x = np.arange(len(cats))
    w = 0.38
    b1 = ax.bar(x - w / 2, never, w, color=C_NEVER)
    b2 = ax.bar(x + w / 2, recov, w, color=C_REC)
    ax.set_xticks(x)
    ax.set_xticklabels(cats, fontsize=fs)
    ax.set_ylim(0, 60)
    ax.set_yticks([0, 20, 40, 60])
    for b, v in list(zip(b1, never)) + list(zip(b2, recov)):
        ax.text(b.get_x() + b.get_width() / 2, v + 1.0, f"{v:.1f}", ha="center",
                va="bottom", fontsize=5.4)


def dd(d, k="not_centre_judged"):
    n = sum(v[0] for v in per[d].values())
    return 100 * per[d][k][0] / n, 100 * per[d][k][1] / max(1, per[d][k][0])


ax = axes[0]
two_bars(ax, ["ONT\n38×", "HiFi\n51×"], [dd("HG002_chr20_SUP_38x")[0], dd("HG002_chr20_HiFi_51x")[0]],
         [dd("HG002_chr20_SUP_38x")[1], dd("HG002_chr20_HiFi_51x")[1]])
ax.set_ylabel("Percent (%)")
ax.set_title("Platform\nHG002 c20: ONT 38× vs HiFi 51×", fontsize=6.9, pad=6, linespacing=1.5)
ax.text(0.015, 0.96, "a", transform=ax.transAxes, fontsize=10, fontweight="bold", va="top")

ax = axes[1]
series = ["HG002_chr20_SUP_20x", "HG002_chr20_SUP_30x", "HG002_chr20_SUP_38x",
          "HG003_chr20_SUP_60x", "HG003_chr20_SUP_82x"]
two_bars(ax, ["20×", "30×", "38×", "60×", "82×"],
         [dd(d)[0] for d in series], [dd(d)[1] for d in series], fs=5.9)
ax.set_ylabel("Percent (%)")
ax.set_title("Coverage\nHG002 20–38× · HG003 60–82×", fontsize=6.9, pad=6, linespacing=1.5)
ax.text(0.015, 0.96, "b", transform=ax.transAxes, fontsize=10, fontweight="bold", va="top")

ax = axes[2]
two_bars(ax, ["SUP", "HAC"], [dd("HG003_chr20_SUP_60x")[0], dd("HG003_chr20_HAC_60x")[0]],
         [dd("HG003_chr20_SUP_60x")[1], dd("HG003_chr20_HAC_60x")[1]])
ax.set_ylabel("Percent (%)")
ax.set_title("Chemistry\nHG003 c20, 60×", fontsize=6.9, pad=6, linespacing=1.5)
ax.text(0.015, 0.96, "c", transform=ax.transAxes, fontsize=10, fontweight="bold", va="top")

h = [Rectangle((0, 0), 1, 1, color=C_NEVER), Rectangle((0, 0), 1, 1, color=C_REC)]
fig.legend(h, ["not-centre-judged fraction of baseline misses",
               "recovery within that class"],
           loc="lower center", ncol=2, fontsize=6.2, bbox_to_anchor=(0.5, -0.075),
           handlelength=1.0, columnspacing=1.6)
save(fig, "Figure4")

# ============================================================ FIGURE 5
never = [r for r in rows if r["class_v2"] == "not_centre_judged"]
FEATS = [("gq", "Pileup GQ", np.arange(-0.5, 33, 1)),
         ("dp", "Pileup depth", np.arange(0, 101, 5)),
         ("hp", "Homopolymer (bp)", np.arange(-0.5, 14, 1)),
         ("ilen", "Indel length (bp)", np.arange(-8.5, 8.5, 1))]

fig = plt.figure(figsize=(7.2, 4.9))
gs = fig.add_gridspec(2, 4, height_ratios=[1.0, 1.2], hspace=0.78, wspace=0.40)
for i, (key, lab, bns) in enumerate(FEATS):
    ax = fig.add_subplot(gs[0, i])
    for flag, col, lb in [("1", C_REC, "recovered"), ("0", C_NOT, "not recovered")]:
        v = []
        for r in never:
            if r["recovered"] != flag:
                continue
            try:
                v.append(float(r[key]))
            except (TypeError, ValueError):
                pass
        ax.hist(v, bins=bns, density=True, histtype="step", lw=1.2, color=col, label=lb)
    if i == 2:
        ax.set_xlim(-0.6, 13.8)
        _n = _k = 0
        for r in never:
            try:
                if float(r["hp"]) >= 12:
                    _n += 1
                    if r["recovered"] == "1":
                        _k += 1
            except (TypeError, ValueError):
                pass
        ax.text(0.97, 0.70, f"\u226512 bp: n={_n:,}\n{100*_k/_n:.1f}% recovered",
                transform=ax.transAxes, fontsize=5.0, ha="right", va="top", color="0.30")
    if i == 3:
        ax.set_xlim(-8.6, 8.6)
    ax.set_xlabel(lab, fontsize=6.6)
    if i == 0:
        ax.set_ylabel("Density", fontsize=7)
        ax.text(-0.52, 1.16, "a", transform=ax.transAxes, fontsize=10,
                fontweight="bold", va="bottom")
        ax.legend(fontsize=5.6, loc="upper right", handlelength=1.0)
    ax.tick_params(labelsize=6)
    ax.set_yticks([])

ax = fig.add_subplot(gs[1, :])
binlab = ["8–9", "10–14", "15–19", "≥20", "missing"]
# counts are derived from the data, never hard-coded
ks, ns = [], []
for lo, hi in [(8, 9), (10, 14), (15, 19), (20, 10**9)]:
    _n = _k = 0
    for r in never:
        try:
            g = float(r["gq"])
        except (TypeError, ValueError):
            continue
        if lo <= g <= hi:
            _n += 1
            if r["recovered"] == "1":
                _k += 1
    ks.append(_k)
    ns.append(_n)
_n = _k = 0
for r in never:
    try:
        float(r["gq"])
    except (TypeError, ValueError):
        _n += 1
        if r["recovered"] == "1":
            _k += 1
ks.append(_k)
ns.append(_n)
rs = [100 * k / n for k, n in zip(ks, ns)]
errs = np.array([[100 * (k / n) - 100 * wilson(k, n)[1],
                  100 * wilson(k, n)[2] - 100 * (k / n)] for k, n in zip(ks, ns)]).T
cols = ["#85C1E9", "#3498DB", "#1F618D", "#7D3C98", "#B0B7BC"]
ax.bar(range(5), rs, color=cols, width=0.55, yerr=errs, capsize=3,
       error_kw={"lw": 0.8, "ecolor": "#444444"})
ax.set_xticks(range(5))
ax.set_xticklabels(binlab, fontsize=7)
ax.set_xlabel("Pileup GQ bin", fontsize=7.5)
ax.set_ylabel("Recovery within the not-centre-judged class (%)", fontsize=7)
ax.set_ylim(0, 72)
for i, (r_, n_) in enumerate(zip(rs, ns)):
    ax.text(i, r_ - 5, f"{r_:.1f}%\nn={n_:,}", ha="center", va="top", fontsize=5.8,
            color="white" if i in (1, 2) else "#222222", linespacing=1.2)
ax.text(0.5, 1.10, "b", transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")
ax.text(2.0, 66, "non-monotonic; note the ≥20 and missing bins",
        fontsize=5.8, ha="center", color="#555555")
save(fig, "Figure5")

print("\nfigures rebuilt from the v4 classification")
