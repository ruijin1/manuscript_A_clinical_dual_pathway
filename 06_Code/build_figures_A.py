# -*- coding: utf-8 -*-
"""Figures for Paper A (clinical dual-pathway paper).

Artwork specification: minimum text 8.4 pt, figure width 17 cm or less,
600 dpi, PDF (vector) alongside PNG. Regenerate with FIGA set to the output
directory; the PNG and PDF in 03_Figures come from this script.
"""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import numpy as np

OUT = os.environ["FIGA"]
os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8.40,
    "axes.linewidth": 0.8, "pdf.fonttype": 42, "ps.fonttype": 42,
    "axes.spines.top": False, "axes.spines.right": False,
})
BLUE = "#2f6db5"
RED = "#b8433c"
GREY = "#6b7280"
DGREY = "#3f4650"


def save(fig, name):
    fig.savefig(os.path.join(OUT, name + ".png"), dpi=600, bbox_inches="tight")
    fig.savefig(os.path.join(OUT, name + ".pdf"), bbox_inches="tight")
    plt.close(fig)
    print("saved", name)


# ------------------------------------------------------------------ Figure 1
def fig1():
    fig = plt.figure(figsize=(6.60, 4.58))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.axis("off")

    def band(y, h, colour, light, tag, head, sub, lines):
        ax.add_patch(FancyBboxPatch((2, y), 96, h, boxstyle="round,pad=0.3,rounding_size=1.2",
                                    fc=light, ec=colour, lw=1.0))
        ax.add_patch(plt.Rectangle((2.6, y + 1.2), 1.1, h - 2.4, color=colour, lw=0))
        ax.text(6.0, y + h - 3.6, tag, fontsize=8.40, color=colour, weight="bold")
        ax.text(6.0, y + h - 8.0, head, fontsize=8.60, color="#20262e", weight="bold")
        ax.text(6.0, y + h - 12.0, sub, fontsize=8.40, color="#3f4650")
        for i, ln in enumerate(lines):
            ax.text(6.0, y + h - 16.6 - i * 3.6, ln, fontsize=8.40, color="#3f4650")

    band(69, 27, BLUE, "#eef3fa", "PRIMARY COHORT",
         "Chinese Neonatal Network, site 072 return, n = 384",
         "Infants born < 32 weeks or < 1,500 g; structured maternal variables",
         ["Neither 1,417 g (n = 268)   |   Diabetes only 1,561 g (n = 41)",
          "Hypertension/PE only 1,232 g (n = 56)   |   Both conditions 1,446 g (n = 19)",
          "Primary contrast: both exposures in one model (n = 373)"])

    band(37, 27, "#c58a2e", "#fbf6ee", "EXTERNAL CONSISTENCY",
         "MIMIC-III v1.4 and MIMIC-IV v1.0, infants of diabetic mothers",
         "Same construct, two data systems a decade apart, two coding eras",
         ["MIMIC-III: 149 of 182 exposed charted; +480 to +500 g after correction",
          "MIMIC-IV: 546 exposed, DRG birth-weight band; odds ratio 0.47 below 2,000 g",
          "Direction agrees; a banded outcome is not comparable in size to grams"])

    band(5, 27, "#3f7d4e", "#f1f6f2", "DIRECTIONAL SUPPORT",
         "Two-sample MR, genetic liability to gestational diabetes",
         "FinnGen R5-R11 to EGG maternal-effect birth weight, European ancestry",
         ["IVW +0.089 to +0.104 SD per log-OR; outlier-robust +0.114 to +0.122",
          "Positive in every release; weighted median and MR-Egger above the IVW",
          "Used for direction only; the estimate is not an effect size in grams"])

    ax.text(2.6, 35.4, "", fontsize=8.40)
    ax.text(50, 1.2, "Evidence per pathway:  UP  cohort + MIMIC-III/IV + MR (four sources)    |    "
                     "DOWN  cohort only", fontsize=8.40, ha="center", color="#3f4650")
    save(fig, "Fig1_Design")


# ------------------------------------------------------------------ Figure 2
def fig2():
    fig, ax = plt.subplots(figsize=(6.60, 3.20))
    labs = ["Neither\n(reference)", "Diabetes only\nn = 41",
            "Hypertension/PE only\nn = 56", "Both conditions\nn = 19"]
    eff = [0.0, 144.5, -184.8, 29.0]
    lo = [0.0, 37.5, -262.1, -114.7]
    hi = [0.0, 251.4, -107.5, 172.8]
    cols = [DGREY, BLUE, RED, "#7a5195"]
    y = np.arange(len(labs))[::-1]
    for yi, e, l, h, c in zip(y, eff, lo, hi, cols):
        ax.plot([l, h], [yi, yi], color=c, lw=1.6, solid_capstyle="butt", zorder=2)
        ax.plot(e, yi, "o", ms=7, color=c, zorder=3)
        ax.text(h + (18 if h >= 0 else -18), yi,
                f"{e:+.1f} g ({l:+.1f} to {h:+.1f})",
                va="center", ha="left" if h >= 0 else "right", fontsize=8.40, color=c)
    ax.axvline(0, color=DGREY, lw=0.9)
    # additivity prediction for the co-exposed group
    ax.plot(-40.4, y[3] - 0.32, "^", ms=6, mfc="white", mec="#7a5195", mew=1.2, zorder=4)
    ax.text(-40.4, y[3] - 0.40, "additivity\nprediction", ha="center", va="top",
            fontsize=8.40, color="#7a5195")
    ax.set_yticks(y); ax.set_yticklabels(labs, fontsize=8.40)
    ax.set_xlabel("Difference in birth weight versus the reference group (g)", fontsize=8.40)
    ax.set_xlim(-640, 640)
    ax.set_ylim(-1.15, 3.6)
    ax.set_xticks([-600, -400, -200, 0, 200, 400, 600])
    ax.tick_params(axis="x", labelsize=8.40, pad=3)
    save(fig, "Fig2_Four_group_birthweight")


# ------------------------------------------------------------------ Figure 3
def fig3():
    fig, ax = plt.subplots(figsize=(5.30, 2.90))
    rows = [
        ("Diabetes (simultaneous)", 146.0, 68.1, 224.0, BLUE),
        ("Hypertension/PE (simultaneous)", -261.5, -333.8, -189.1, RED),
        ("Pathway contrast (HTN minus diabetes)", -407.5, -512.1, -302.9, "#7a5195"),
        ("Diabetes x hypertension interaction", 198.5, 18.6, 378.4, GREY),
    ]
    y = np.arange(len(rows))[::-1]
    for yi, (lab, e, l, h, c) in zip(y, rows):
        ax.plot([l, h], [yi, yi], color=c, lw=1.6)
        ax.plot(e, yi, "D" if "contrast" in lab else "o", ms=6.5, color=c)
        ax.text(h + 14, yi, f"{e:+.1f} g", va="center", fontsize=8.40, color=c)
    ax.axvline(0, color=DGREY, lw=0.9)
    ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows], fontsize=8.40)
    ax.set_xlabel("Effect on birth weight (g), all exposures and covariates in one model (n = 373)", fontsize=8.40)
    ax.set_xlim(-640, 560)
    ax.tick_params(axis="x", labelsize=8.40)
    save(fig, "Fig3_Simultaneous_model")


# ------------------------------------------------------------------ Figure 4
def fig4():
    fig, axes = plt.subplots(1, 2, figsize=(6.60, 2.92),
                             gridspec_kw={"width_ratios": [1.55, 1.0]})
    ax = axes[0]
    mimic = [(26.0, 0.077, 0.579), (30.0, 0.544, 0.261),
             (34.5, 1.275, 0.131), (38.5, 0.781, 0.132)]
    for x, d, se in mimic:
        ax.plot([x, x], [d - 1.96 * se, d + 1.96 * se], color=GREY, lw=1.2)
        ax.plot(x, d, "o", ms=6, color=GREY)
    ax.plot(29.7 - 0.9, 0.407, "s", ms=6.5, mfc="white", mec=BLUE, mew=1.5, zorder=4)
    ax.plot([29.7 - 0.9] * 2, [0.407 - 1.96 * 0.142, 0.407 + 1.96 * 0.142],
            color=BLUE, lw=1.3, zorder=3)
    ax.axhline(0, color=DGREY, lw=0.8)
    ax.axvline(32, color="#c9ced6", lw=1.0, ls="--")
    ax.text(32.2, 1.62, "32 weeks", fontsize=8.40, color=GREY)
    ax.text(26.0, 1.55, "MIMIC-III\n(by stratum)", fontsize=8.40, color=GREY, ha="center")
    ax.text(29.0, -0.62, "CHNN\n< 32 weeks", fontsize=8.40, color=BLUE, ha="center")
    ax.set_xlabel("Gestational age (weeks)", fontsize=8.40)
    ax.set_ylabel("Standardised effect of maternal diabetes on birth weight (Cohen's d)", fontsize=8.40)
    ax.set_xlim(24, 40.5); ax.set_ylim(-0.85, 1.85)
    ax.set_xticks([24, 28, 32, 36, 40])
    ax.set_yticks([0.0, 0.5, 1.0, 1.5])
    ax.tick_params(labelsize=8.40, pad=3)

    ax = axes[1]
    labs = ["< 32 weeks\n(pooled)", ">= 32 weeks\n(MIMIC-III)"]
    d = [0.422, 1.030]
    se = [0.122, 0.093]
    y = [1, 0]
    for yi, dd, ss, c, lb in zip(y, d, se, [BLUE, GREY], labs):
        ax.plot([dd - 1.96 * ss, dd + 1.96 * ss], [yi, yi], color=c, lw=1.6)
        ax.plot(dd, yi, "o", ms=6.5, color=c)
        ax.text(dd, yi + 0.26, f"{dd:.3f}", ha="center", fontsize=8.40, color=c)
    ax.annotate("", xy=(0.422, 0.62), xytext=(1.030, 0.62),
                arrowprops=dict(arrowstyle="<->", color="#7a5195", lw=1.1))
    ax.text(0.726, 0.40, "Delta = 0.607\n(95% CI 0.307-0.908)", ha="center",
            fontsize=8.40, color="#7a5195")
    ax.axvline(0, color=DGREY, lw=0.8)
    ax.set_yticks(y); ax.set_yticklabels(labs, fontsize=8.40)
    ax.set_xlim(-0.15, 1.35); ax.set_ylim(-0.45, 1.45)
    ax.set_xlabel("Cohen's d", fontsize=8.40)
    ax.tick_params(labelsize=8.40)
    fig.tight_layout()
    save(fig, "Fig4_Effect_modification")


# ------------------------------------------------------------------ Figure 5
def fig5():
    fig, ax = plt.subplots(figsize=(6.60, 2.99))
    data = [
        ("R5", 5, 0.079, 0.063, 0.096, 3, 0.114, 0.095, 0.133),
        ("R9", 10, 0.104, 0.089, 0.120, 7, 0.122, 0.106, 0.138),
        ("R10", 14, 0.093, 0.078, 0.108, 9, 0.116, 0.101, 0.132),
        ("R11", 17, 0.089, 0.075, 0.103, 9, 0.116, 0.101, 0.132),
    ]
    y = np.arange(len(data))[::-1].astype(float)
    for (lab, k1, e1, l1, h1, k2, e2, l2, h2), yi in zip(data, y):
        ax.plot([l1, h1], [yi + 0.13] * 2, color=GREY, lw=1.3)
        ax.plot(e1, yi + 0.13, "o", ms=5.5, mfc="white", mec=GREY, mew=1.2)
        ax.plot([l2, h2], [yi - 0.13] * 2, color=BLUE, lw=1.5)
        ax.plot(e2, yi - 0.13, "D", ms=5, color=BLUE)
        ax.text(0.152, yi + 0.13, f"all, k = {k1}", va="center", fontsize=8.40, color=GREY)
        ax.text(0.152, yi - 0.13, f"robust, k = {k2}", va="center", fontsize=8.40, color=BLUE)
    ax.axvline(0, color=DGREY, lw=0.9)
    ax.set_yticks(y); ax.set_yticklabels([d[0] for d in data], fontsize=8.40)
    ax.set_ylabel("FinnGen release", fontsize=8.40)
    ax.set_xlabel("Birth weight (SD) per log-OR of genetic liability to gestational diabetes", fontsize=8.40)
    ax.set_xlim(0.03, 0.20)
    ax.set_ylim(-0.6, 3.6)
    ax.tick_params(labelsize=8.40)
    save(fig, "Fig5_MR_release_sensitivity")


# ------------------------------------------------------------------ Fig S1 flow
def figS1():
    fig = plt.figure(figsize=(6.60, 5.16))
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.axis("off")

    def bx(x, y, w, h, t, fc="#f7f8fa", ec="#9aa3ad", fs=7.2, bold_first=True):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.3,rounding_size=1.6",
                                    fc=fc, ec=ec, lw=0.9))
        lines = t.split("\n")
        for i, ln in enumerate(lines):
            ax.text(x + w / 2, y + h - 3.4 - i * 3.2, ln, ha="center", va="center",
                    fontsize=fs if i or not bold_first else fs + 0.4,
                    weight="bold" if (i == 0 and bold_first) else "normal", color=DGREY)

    def ar(x1, y1, x2, y2):
        ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>",
                                     mutation_scale=8, color=DGREY, lw=0.9))

    bx(28, 88, 44, 9, "MIMIC-III v1.4\n61,532 ICU stays, 2001-2012")
    bx(28, 74, 44, 10, "7,992 NICU stays")
    bx(6, 56, 36, 12, "182 infants of diabetic\nmothers (ICD-9 775.0)")
    bx(56, 56, 38, 12, "7,810 non-IDM")
    bx(6, 38, 36, 12, "birth weight recorded\n149 (81.9%)")
    bx(56, 38, 38, 12, "birth weight recorded\n4,799 (61.4%)")
    bx(6, 22, 36, 10, "4,948 in complete-case\nanalysis (149 IDM)", fs=6.8)
    bx(56, 22, 38, 10, "3,044 without a weight\n38.1% of NICU stays", fc="#fdf1f0", ec=RED, fs=6.8)
    bx(6, 4, 36, 12, "444 without a gestational-age\nband: excluded from adjusted\nmodels (n = 4,504)", fs=6.6)
    bx(56, 4, 38, 12, "multiple imputation (M = 20)\nand IPW used the full 7,992", fs=6.6)
    ar(50, 88, 50, 84.5); ar(50, 74, 44, 68.5); ar(50, 74, 68, 68.5)
    ar(24, 56, 24, 50.5); ar(75, 56, 75, 50.5)
    ar(24, 38, 24, 32.5); ar(75, 38, 75, 32.5)
    ar(24, 22, 24, 16.5)
    save(fig, "FigS1_Study_flow")


# ------------------------------------------------------------------ Fig S2
def figS2():
    fig, ax = plt.subplots(figsize=(6.60, 2.98))
    data = [
        ("R5", 0.079, 0.041, 0.52, 0.235),
        ("R9", 0.104, 0.036, 0.35, 0.009),
        ("R10", 0.093, 0.029, 0.31, 0.012),
        ("R11", 0.089, 0.025, 0.28, 0.001),
    ]
    x = np.arange(len(data)).astype(float)
    ax.plot(x, [d[1] for d in data], "o-", color=GREY, ms=6, lw=1.3, label="maternal genotype")
    ax.plot(x, [d[2] for d in data], "s--", color=BLUE, ms=5.5, lw=1.3, label="fetal genotype")
    for xi, d in zip(x, data):
        ax.text(xi, d[1] + 0.006, f"{d[1]:.3f}", ha="center", fontsize=8.40, color=GREY)
        ax.text(xi, d[2] - 0.010, f"{d[2]:.3f}", ha="center", fontsize=8.40, color=BLUE)
    ax.set_xticks(x); ax.set_xticklabels([d[0] for d in data], fontsize=8.40)
    ax.set_ylabel("Birth weight (SD) per log-OR", fontsize=8.40)
    ax.set_xlabel("FinnGen release (gestational diabetes arm)", fontsize=8.40)
    ax.set_ylim(-0.01, 0.125)
    ax.legend(frameon=False, fontsize=8.40, loc="upper right")
    ax.tick_params(labelsize=8.40)
    save(fig, "FigS2_Maternal_vs_fetal")


fig1(); fig2(); fig3(); fig4(); fig5(); figS1(); figS2()
