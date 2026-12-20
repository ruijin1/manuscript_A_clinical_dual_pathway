# -*- coding: utf-8 -*-
"""
Figure: the same instruments applied to the maternal and to the fetal
birth-weight GWAS.  Multiplicative random-effects intervals, matching the
convention stated in the manuscript's Methods.

Output: 17.0 cm wide, 600 dpi PNG (+ vector PDF).
"""
import os, math
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from PIL import Image

RES = r"D:\workbuddy工作空间\03-数据\mr_fetal_control"
FIG = r"D:\workbuddy工作空间\04-图片\MR_v1.4_母胎对比_20261130"
os.makedirs(FIG, exist_ok=True)

plt.rcParams.update({
    "font.family": "Arial", "font.size": 9,
    "axes.linewidth": 0.8, "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "xtick.direction": "out", "ytick.direction": "out",
    "pdf.fonttype": 42, "ps.fonttype": 42,
})

CM, CF = "#B3362B", "#2F5E8C"     # maternal (warm), fetal (cool)

d = pd.read_csv(os.path.join(RES, "maternal_vs_fetal_summary.csv"), encoding="utf-8-sig")
rows = []
for _, r in d.iterrows():
    k = r.k_paired
    if k < 3:
        continue
    facM = math.sqrt(max(r.Q_M / (k - 1), 1))
    facF = math.sqrt(max(r.Q_F / (k - 1), 1))
    rows.append(dict(tag=r.tag, k=k, M=r.ivw_M, Mlo=r.ivw_M - 1.96 * r.se_M * facM,
                     Mhi=r.ivw_M + 1.96 * r.se_M * facM,
                     F=r.ivw_F, Flo=r.ivw_F - 1.96 * r.se_F * facF,
                     Fhi=r.ivw_F + 1.96 * r.se_F * facF))
df = pd.DataFrame(rows)

gd = df[df.tag.str.contains("GEST_DIABETES")].copy()
pe = df[df.tag.str.contains("PRE_OR_ECLAMPSIA")].copy()
gd["rel"] = gd.tag.str.split("_").str[0]
pe["rel"] = pe.tag.str.split("_").str[0]
gd["ord"] = gd.rel.str.replace("R", "").astype(int)
pe["ord"] = pe.rel.str.replace("R", "").astype(int)
gd = gd.sort_values("ord"); pe = pe.sort_values("ord")

fig, (axA, axB) = plt.subplots(1, 2, figsize=(17.0 / 2.54, 8.6 / 2.54),
                               gridspec_kw=dict(width_ratios=[1, 1], wspace=0.40))


def panel(ax, sub, title, ylab):
    n = len(sub)
    ys = np.arange(n)[::-1]
    for y, (_, r) in zip(ys, sub.iterrows()):
        ax.plot([r.Flo, r.Fhi], [y - 0.13, y - 0.13], color=CF, lw=0.9, alpha=0.75,
                solid_capstyle="butt", zorder=2)
        ax.plot([r.Mlo, r.Mhi], [y + 0.13, y + 0.13], color=CM, lw=0.9, alpha=0.75,
                solid_capstyle="butt", zorder=2)
        ax.scatter(r.F, y - 0.13, s=13, marker="s", facecolor="white",
                   edgecolor=CF, linewidth=0.9, zorder=3)
        ax.scatter(r.M, y + 0.13, s=15, marker="o", facecolor=CM,
                   edgecolor=CM, linewidth=0.7, zorder=3)
        ax.annotate("%d" % r.k, xy=(1.0, y), xycoords=("axes fraction", "data"),
                    xytext=(4, 0), textcoords="offset points", va="center",
                    ha="left", fontsize=7.5, color="#555555")
    ax.axvline(0, color="#888888", lw=0.7, ls=(0, (3, 2)), zorder=1)
    ax.set_yticks(ys)
    ax.set_yticklabels(["%s" % r.rel for _, r in sub.iterrows()], fontsize=9)
    ax.set_ylim(-0.7, n - 0.3)
    ax.set_xlim(-0.19, 0.19)
    ax.set_xlabel(ylab, fontsize=9)
    ax.set_title(title, fontsize=9.5, loc="left", pad=6, fontweight="bold")
    ax.text(1.02, 1.015, "k", transform=ax.transAxes, fontsize=7.5,
            color="#555555", ha="left", va="bottom")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(axis="y", length=0, pad=2)
    ax.grid(axis="x", color="#EAEAEA", lw=0.5, zorder=0)
    ax.set_axisbelow(True)


panel(axA, gd, "a  Gestational diabetes", "Effect on birth weight (SD per log-OR)")
panel(axB, pe, "b  Hypertension / pre-eclampsia", "Effect on birth weight (SD per log-OR)")

handles = [Line2D([0], [0], marker="o", color=CM, lw=0.9, markersize=4.5, label="Maternal outcome"),
           Line2D([0], [0], marker="s", color=CF, lw=0.9, markersize=4.5,
                  markerfacecolor="white", label="Fetal outcome")]
fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False,
           bbox_to_anchor=(0.5, 0.005), fontsize=8.5, handletextpad=0.5, columnspacing=1.6)

fig.subplots_adjust(left=0.075, right=0.955, top=0.885, bottom=0.20)

png = os.path.join(FIG, "Fig_maternal_vs_fetal.png")
pdf = os.path.join(FIG, "Fig_maternal_vs_fetal.pdf")
fig.savefig(png, dpi=600, facecolor="white", bbox_inches="tight", pad_inches=0.02)
fig.savefig(pdf, facecolor="white", bbox_inches="tight", pad_inches=0.02)
plt.close(fig)

# force the physical width to exactly 17.0 cm at 600 dpi
target = int(round(17.0 / 2.54 * 600))
im = Image.open(png)
h = int(round(im.size[1] * target / im.size[0]))
im = im.convert("RGB").resize((target, h), Image.LANCZOS)
im.save(png, dpi=(600, 600))
print("PNG %d x %d px = %.2f x %.2f cm @600dpi" % (im.size[0], im.size[1],
      17.0, im.size[1] / 600 * 2.54))
print("written:", png)
print("written:", pdf)
