# -*- coding: utf-8 -*-
"""Figure S1 · 研究流程图（STROBE 13c）——全部数字来自冻结运行日志，不查库"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

UP, DN, NEU = "#c62828", "#2e7d32", "#5f6368"
OUT = r"D:\workbuddy工作空间\03-数据\eqtl_placenta\figs"

fig, ax = plt.subplots(figsize=(8.6, 7.0))
ax.set_xlim(0, 10); ax.set_ylim(0, 10); ax.axis("off")

def box(x, y, w, h, txt, fc, ec, fs=8.0):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.12",
                                fc=fc, ec=ec, lw=1.1))
    ax.text(x + w/2, y + h/2, txt, ha="center", va="center", fontsize=fs)

def arrow(x1, y1, x2, y2):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>",
                                 mutation_scale=11, lw=1.1, color=NEU))

def excl(x, y, txt):
    ax.text(x, y, txt, ha="left", va="center", fontsize=7.3, color=UP)

# Layer 1
box(1.2, 8.9, 7.6, 0.85,
    "Layer 1 · MR\nFinnGen R5 GDM: 310 genome-wide significant SNPs → 230 rsID-matched in EGG\n"
    "→ 5 independent instruments (F = 30–288);  PE: 0 SNP p<5e-8 → MR not feasible",
    "#ddf4ff", "#1a73e8", 7.3)
arrow(5, 8.9, 5, 8.45)

# Layer 2
box(1.2, 6.6, 7.6, 1.8,
    "Layer 2 · MIMIC-III (NICU)\n"
    "61,532 ICU stays → 7,992 NICU stays (182 infants of diabetic mothers, ICD-9 775.0)\n"
    "↓ excluded: no recorded birth weight (33 IDM + 3,011 non-IDM)",
    "#f6f8fa", NEU, 7.6)
excl(8.95, 7.85, "excluded\nn = 3,044\n(38.1% of\nNICU stays)")
arrow(5, 6.6, 5, 6.15)
box(1.2, 5.0, 7.6, 1.1,
    "Primary analysis set: n = 4,948 (IDM 149 / non-IDM 4,799)\n"
    "↓ excluded from gestational-age stratification: ICD-9 765.1x only, cannot band (n = 444; IDM 9)",
    "#f6f8fa", NEU, 7.6)
excl(8.95, 5.55, "excluded\nn = 444")
arrow(5, 5.0, 5, 4.55)
box(1.2, 3.6, 7.6, 0.9,
    "Stratified set: n = 4,511 → adjusted model (Model 2B) n = 4,504 (7 further missing covariates)",
    "#f6f8fa", NEU, 7.6)

arrow(5, 3.6, 5, 3.15)
# Layer 3
box(1.2, 1.85, 7.6, 1.25,
    "Layer 3 · CHNN site 072 (GA<32 w or BW<1,500 g)\n"
    "batch NEW n = 225 + batch OLD n = 159 = 384 (batch coefficient ns, p = 0.644)\n"
    "maternal exposures: diabetes 60 · hypertension/PE 75 · both 19",
    "#dafbe1", DN, 7.6)

box(1.2, 0.35, 7.6, 0.85,
    "All numbers from frozen run logs (SAP v1.1, 2026-09-29); every figure reproducible from submitted scripts",
    "#fff8c5", "#9a6700", 7.3)

ax.text(5, -0.15, "Figure S1 · Study flow (STROBE item 13c)",
        ha="center", fontsize=10.5, fontweight="bold")

fig.savefig(OUT + r"\FigS1_Study_flow.png", dpi=300, bbox_inches="tight")
fig.savefig(OUT + r"\FigS1_Study_flow.pdf", bbox_inches="tight")
print("OK", OUT)
