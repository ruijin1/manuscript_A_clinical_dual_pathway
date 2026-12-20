# -*- coding: utf-8 -*-
"""B5 出图/出表：FinnGen 版本敏感性（R5→R11）与两通路 MR 效应。"""
import os, json
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT = r"D:\workbuddy工作空间\03-数据\mr_upgrade"
FIG = "Fig7_FinnGen_release_sensitivity"

scan = pd.read_csv(os.path.join(OUT, "scan_summary.csv"))
mr = pd.read_csv(os.path.join(OUT, "mr_version_sensitivity.csv"))
scan = scan.rename(columns={"n_tophits": "n_tophits_scan"})
mr = mr.rename(columns={"n_tophits": "n_tophits_used"})
mv = {r: json.load(open(os.path.join(OUT, f"mvmr_{r}.json")))
      for r in ["R9", "R10", "R11"] if os.path.exists(os.path.join(OUT, f"mvmr_{r}.json"))}
rels = ["R5", "R9", "R10", "R11"]

# ---------- 表 ----------
tab = scan.drop(columns=["column_map"], errors="ignore").merge(
    mr, on=["release", "endpoint"], how="left")
keep = ["release", "endpoint", "arm", "n_variants", "n_tophits_scan", "min_p", "n_tophits_used",
        "k", "F_med", "ivw", "ivw_lo", "ivw_hi", "Q_p", "k_noMHC", "ivw_noMHC",
        "ivw_noMHC_lo", "ivw_noMHC_hi", "Q_noMHC_p", "wmed", "egger_slope", "egger_int_p", "egg_n_med"]
tab = tab[[c for c in keep if c in tab.columns]]
tab.to_csv("AdditionalTable_S10_FinnGen_release_sensitivity.csv", index=False, encoding="utf-8-sig")
print(tab.to_string(index=False))

# ---------- 图 ----------
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8.6,
                     'axes.linewidth': .8, 'pdf.fonttype': 42, 'ps.fonttype': 42})
fig, axes = plt.subplots(1, 2, figsize=(6.9, 3.5), dpi=300,
                         gridspec_kw=dict(width_ratios=[1, 1.25], wspace=.32))

# A：工具变量数
ax = axes[0]
x = np.arange(len(rels))
for arm, c, lab, mk in [("up", "#c62828", "Gestational diabetes", "o"),
                        ("down", "#2e7d32", "Pre-eclampsia/eclampsia", "s")]:
    y = [int(scan[(scan.release == r) & (scan.endpoint == ('GEST_DIABETES' if arm == 'up' else 'O15_PRE_OR_ECLAMPSIA'))].n_tophits_scan.iloc[0]) for r in rels]
    ax.plot(x, y, color=c, marker=mk, ms=5.5, lw=1.7, label=lab)
    for xi, yi in zip(x, y):
        if yi == 0:
            ax.annotate("0\n(infeasible)", (xi, yi), xytext=(xi, yi + 90), ha='center',
                        fontsize=7.2, color=c)
        else:
            ax.annotate(str(yi), (xi, yi), xytext=(0, 6), textcoords='offset points',
                        ha='center', fontsize=7.4, color=c)
ax.set_xticks(x); ax.set_xticklabels(rels)
ax.set_xlabel('FinnGen release'); ax.set_ylabel('Genome-wide significant instruments (n)')
ax.set_ylim(-60, 1750)
ax.legend(frameon=False, fontsize=7.6, loc='upper left')
ax.spines[['top', 'right']].set_visible(False)
ax.set_title('A  Instrument availability is release-dependent', fontsize=8.8, loc='left', pad=6)

# B：IVW 森林图（全工具变量 vs 剔除离群值，后者为本稿主结果）
ax = axes[1]
rob = pd.read_csv(os.path.join(OUT, "mr_robust_summary.csv"))
rows = []
for arm, c in [("up", "#c62828"), ("down", "#2e7d32")]:
    for r in rels:
        s = rob[(rob.release == r) & (rob.arm.astype(str).str.startswith(arm))]
        if len(s):
            d = s.iloc[0]
            rows.append(dict(r=r, arm=arm, c=c,
                             b_all=float(d.ivw_fe_all), lo_all=float(d.fe_lo_all), hi_all=float(d.fe_hi_all),
                             k_all=int(d.k_all), b_rob=float(d.ivw_fe_robust),
                             lo_rob=float(d.fe_lo_robust), hi_rob=float(d.fe_hi_robust),
                             k_rob=int(d.k_robust)))
        else:
            rows.append(dict(r=r, arm=arm, c=c, b_all=np.nan, lo_all=np.nan, hi_all=np.nan,
                             k_all=0, b_rob=np.nan, lo_rob=np.nan, hi_rob=np.nan, k_rob=0))
ypos = []
yc = 0
labs = []
for arm in ["up", "down"]:
    for r in rels:
        ypos.append(yc); labs.append(f"{r}"); yc -= 1
    yc -= 0.9
for i, d in enumerate(rows):
    y = ypos[i]
    if np.isfinite(d["b_all"]):
        ax.plot([d["lo_all"], d["hi_all"]], [y + .16, y + .16], color='#c3c3c3', lw=1.3)
        ax.plot([d["b_all"]], [y + .16], marker='o', mfc='white', mec='#9e9e9e', ms=4.0, mew=.9)
        if np.isfinite(d["b_rob"]):
            ax.plot([d["lo_rob"], d["hi_rob"]], [y - .16, y - .16], color=d["c"], lw=1.9)
            ax.plot([d["b_rob"]], [y - .16], marker='D', color=d["c"], ms=4.6)
        ax.text(0.152, y + .16, f"all k={d['k_all']}: {d['b_all']:+.3f}", fontsize=6.2, va='center', color='#9e9e9e')
        ax.text(0.152, y - .16, f"robust k={d['k_rob']}: {d['b_rob']:+.3f} ({d['lo_rob']:+.3f}, {d['hi_rob']:+.3f})",
                fontsize=6.2, va='center', color=d["c"])
    else:
        ax.text(-0.075, y, "no instrument → not estimable  (k = 0)", fontsize=6.9, va='center', color='#9e9e9e')
ax.axvline(0, color='#9e9e9e', lw=.9, ls='--')
ax.set_yticks(ypos); ax.set_yticklabels(labs, fontsize=8)
ax.set_xlim(-0.11, 0.40); ax.set_ylim(min(ypos) - .8, max(ypos) + .8)
ax.set_xticks([-0.10, -0.05, 0, 0.05, 0.10])
ax.set_xlabel('IVW estimate, SD of birth weight per log-OR (95% CI)')
h1 = ax.plot([], [], color='#c3c3c3', lw=1.3, marker='o', mfc='white', mec='#9e9e9e', ms=4,
             label='All instruments after distance pruning')[0]
h2 = ax.plot([], [], color='#333333', lw=1.9, marker='D', ms=4.6,
             label='After removal of instruments driving heterogeneity (primary)')[0]
ax.text(-0.098, ypos[3] - 0.45,
        'open circles = all instruments · filled diamonds = outlier-robust (primary)',
        fontsize=6.0, color='#5f6368', va='top')
ax.spines[['top', 'right']].set_visible(False)
ax.text(-0.098, max(ypos) + .42, '↑ pathway', fontsize=8, color='#c62828', fontweight='bold')
ax.text(-0.098, ypos[4] + .42, '↓ pathway', fontsize=8, color='#2e7d32', fontweight='bold')
ax.set_title('B  Effect estimates: all instruments vs outlier-robust', fontsize=8.4, loc='left', pad=6)

fig.tight_layout()
fig.savefig(FIG + '.png', dpi=300, bbox_inches='tight', pad_inches=0.04)
fig.savefig(FIG + '.pdf', bbox_inches='tight', pad_inches=0.04)
print(f"\n[fig] {FIG}.png / .pdf")

# ---------- 控制台日志 ----------
with open("mr_upgrade_run_log.txt", "w", encoding="utf-8") as f:
    f.write("B5 FinnGen 版本敏感性 MR —— 运行日志\n")
    f.write("=" * 78 + "\n\n")
    f.write("数据来源：FinnGen public bucket R5/R9/R10/R11，终点 GEST_DIABETES 与 O15_PRE_OR_ECLAMPSIA\n")
    f.write("结局：EGG Maternal_BW_European_meta.NG2019（z 分数单位；EGG 官网：All birth weight\n"
            "      measures were z-score transformed prior to analysis）\n\n")
    f.write("【各 release 扫描结果】\n")
    for _, r in scan.iterrows():
        f.write(f"  {r.release:4s} {r.endpoint:24s} 变异 {int(r.n_variants):>11,}  "
                f"p<5e-8 {int(r.n_tophits_scan):>5}  全文件最小 p = {r.min_p:.3e}\n")
    f.write("\n【MR 估计（单位：出生体重 SD / GDM 或 PE 遗传易感性 log-OR）】\n")
    for _, r in mr.iterrows():
        if pd.isna(r.get('ivw')):
            f.write(f"  {r.release} {r.endpoint}: 无工具变量，不可估计\n"); continue
        f.write(f"  {r.release} {r.endpoint}: k={int(r.k)}  IVW={r.ivw:+.4f} "
                f"({r.ivw_lo:+.4f}~{r.ivw_hi:+.4f})  Q p={r.Q_p:.3g}  "
                f"| 去 MHC k={int(r.k_noMHC)} IVW={r.ivw_noMHC:+.4f} ({r.ivw_noMHC_lo:+.4f}~{r.ivw_noMHC_hi:+.4f}) Q p={r.Q_noMHC_p:.3g} "
                f"| 加权中位数={r.wmed:+.4f} | Egger 斜率={r.egger_slope:+.4f} 截距 p={r.egger_int_p:.3g}\n")
    f.write("\n【MVMR-IVW（两通路同框，条件效应）】\n")
    for rel, d in mv.items():
        for k, v in d.items():
            f.write(f"  {rel} {k:24s} {v['beta']:+.4f} ({v['lo']:+.4f}~{v['hi']:+.4f}) p={v['p']:.3g}\n")
    f.write("\n【稳健性：剔除驱动异质性的工具变量后（本稿 MR 主结果）】\n")
    f.write("  方法：迭代剔除对 Cochran Q 贡献最大的工具变量，直至 Q p > 0.05（MR-PRESSO 式）；\n"
            "        同一剔除集下重估固定效应与随机效应 IVW。\n")
    for _, r in rob.iterrows():
        tag = "↑ GDM " if str(r.arm).startswith("up") else "↓ PE  "
        f.write(f"  {tag}{r.release}: k {int(r.k_all)}→{int(r.k_robust)}  剔除 {r.dropped_rsids or '—'}\n"
                f"        全工具 FE IVW={r.ivw_fe_all:+.4f} ({r.fe_lo_all:+.4f}~{r.fe_hi_all:+.4f}) I²={r.I2_all:.0f}% Q p={r.Q_p_all:.2e}\n"
                f"        剔离群 FE IVW={r.ivw_fe_robust:+.4f} ({r.fe_lo_robust:+.4f}~{r.fe_hi_robust:+.4f}) I²={r.I2_robust:.0f}% Q p={r.Q_p_robust:.3g}\n"
                f"        剔离群 RE IVW={r.ivw_re_robust:+.4f} ({r.re_lo_robust:+.4f}~{r.re_hi_robust:+.4f})\n")
    f.write("\n注意：MVMR 以两通路工具变量之并集为工具，未达显著的一侧按 0 填充（标准 MVMR-IVW 做法）；\n"
            "      未纳入两暴露间的条件 LD 相关性，属近似实现。\n"
            "      离群值剔除为数据驱动的稳健性分析（非预先指定），与全工具变量结果并列报告。\n")
print("[log] mr_upgrade_run_log.txt")
