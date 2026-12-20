# -*- coding: utf-8 -*-
"""
B5 诊断：对每个 release × 通路的工具变量集做
  · IVW 固定效应 / 乘性随机效应、Higgins I²
  · 逐工具变量 Wald 比与对 Cochran Q 的贡献
  · leave-one-out（逐一剔除后 IVW 的变动范围）
  · 类 MR-PRESSO 的离群值迭代剔除（按标准化残差最大者逐个剔除，直至 Q p>0.05）
输出：MR_diagnostics_table.csv、MR_perSNP_table.csv、FigS2_MR_diagnostics.png/.pdf
"""
import os, glob, json, math
import numpy as np, pandas as pd
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT = r"D:\workbuddy工作空间\03-数据\mr_upgrade"
EGG_N = 197947

ARM_LABEL = {"GEST_DIABETES": "up (gestational diabetes)", "O15_PRE_OR_ECLAMPSIA": "down (pre-eclampsia)"}


def wald_se(b_exp, se_exp, b_out, se_out):
    b = b_out / b_exp
    se = np.sqrt((se_out ** 2) / (b_exp ** 2) + (b_out ** 2 * se_exp ** 2) / (b_exp ** 4))
    return b, se


def ivw(b, se, random=True):
    w = 1.0 / se ** 2
    est = float((w * b).sum() / w.sum())
    k = len(b)
    if k < 2:
        return est, float(math.sqrt(1 / w.sum())), 0.0, np.nan, np.nan
    Q = float((w * (b - est) ** 2).sum())
    qp = float(1 - stats.chi2.cdf(Q, k - 1))
    # 乘性随机效应（Burgess & Bowden 做法）
    se_fe = math.sqrt(1 / w.sum())
    phi = Q / (k - 1)
    se = se_fe * math.sqrt(phi) if (random and phi > 1) else se_fe
    I2 = max(0.0, (Q - (k - 1)) / Q) if Q > 0 else 0.0
    return est, se, Q, qp, I2


def analyse(df, label):
    b, se = wald_se(df.b_exp.values, df.se_exp.values, df.b_out.values, df.se_out.values)
    est, sed, Q, qp, I2 = ivw(b, se, random=False)
    est_r, sed_r, _, _, _ = ivw(b, se, random=True)
    w = 1.0 / se ** 2
    q_contrib = w * (b - est) ** 2 / Q if Q > 0 else np.zeros(len(b))
    rows = []
    for i, r in enumerate(df.itertuples()):
        lo, hi = b[i] - 1.96 * se[i], b[i] + 1.96 * se[i]
        # leave-one-out
        m = np.ones(len(b), bool); m[i] = False
        loo_e, loo_s, _, _, _ = ivw(b[m], se[m], random=True) if m.sum() >= 2 else (np.nan, np.nan, 0, 0, 0)
        rows.append(dict(release=label.split("_")[0], arm=ARM_LABEL[label.split("_", 1)[1]],
                         rsid=r.rsid, chr=r.chr, pos=r.pos, gene=r.gene, p_exp=r.p_exp, F=r.F,
                         b_exp=r.b_exp, se_exp=r.se_exp, b_out=r.b_out, se_out=r.se_out,
                         wald=b[i], wald_lo=lo, wald_hi=hi, Q_contrib_pct=100 * q_contrib[i],
                         loo_ivw=loo_e, loo_ivw_se=loo_s))
    # 迭代剔除离群值（类 MR-PRESSO）
    keep = np.ones(len(b), bool); dropped = []
    while keep.sum() >= 3:
        bb, ss = b[keep], se[keep]
        e, s, Qc, qpc, _ = ivw(bb, ss, random=False)
        if qpc > 0.05:
            break
        ww = 1 / ss ** 2
        resid = (bb - e) / np.sqrt(1 / ww)
        idx = np.where(keep)[0][np.argmax(np.abs(resid))]
        dropped.append(df.rsid.iloc[idx]); keep[idx] = False
    e2, s2, Q2, qp2, I22 = ivw(b[keep], se[keep], random=False) if keep.sum() >= 2 else (np.nan,) * 5
    summ = dict(release=label.split("_")[0], arm=ARM_LABEL[label.split("_", 1)[1]],
                k=len(b), F_min=df.F.min(), F_med=df.F.median(),
                ivw_fixed=est, ivw_fe_se=sed, ivw_fe_lo=est - 1.96 * sed, ivw_fe_hi=est + 1.96 * sed,
                ivw_rand=est_r, ivw_re_lo=est_r - 1.96 * sed_r, ivw_re_hi=est_r + 1.96 * sed_r,
                Q=Q, Q_p=qp, I2_pct=100 * I2,
                loo_min=np.nanmin([r['loo_ivw'] for r in rows]),
                loo_max=np.nanmax([r['loo_ivw'] for r in rows]),
                n_outliers=len(dropped), outliers=",".join(dropped),
                ivw_after_outlier_removal=e2, Q_p_after=qp2, k_after=int(keep.sum()))
    return pd.DataFrame(rows), summ


def main():
    per, sums = [], []
    for f in sorted(glob.glob(os.path.join(OUT, "harmonised_*.csv"))):
        label = os.path.basename(f)[len("harmonised_"):-len(".csv")]
        df = pd.read_csv(f)
        if len(df) < 2:
            continue
        p, s = analyse(df, label)
        per.append(p); sums.append(s)
    P = pd.concat(per, ignore_index=True)
    S = pd.DataFrame(sums)
    P.to_csv("MR_perSNP_table.csv", index=False, encoding="utf-8-sig")
    S.to_csv("MR_diagnostics_table.csv", index=False, encoding="utf-8-sig")
    pd.set_option("display.width", 250)
    print(S[["release", "arm", "k", "F_min", "F_med", "ivw_fixed", "ivw_fe_lo", "ivw_fe_hi",
             "ivw_rand", "ivw_re_lo", "ivw_re_hi", "Q_p", "I2_pct", "loo_min", "loo_max",
             "n_outliers", "outliers", "ivw_after_outlier_removal", "Q_p_after", "k_after"]].round(4).to_string(index=False))

    # ---------- 图：逐工具变量森林图 + leave-one-out ----------
    labels = S.apply(lambda r: f"{r.release} · {r.arm.split(' ')[0]} (k={r.k})", axis=1).tolist()
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 7.6,
                         'axes.linewidth': .8, 'pdf.fonttype': 42})
    fig, axes = plt.subplots(1, 2, figsize=(6.9, 4.6), dpi=300, gridspec_kw=dict(width_ratios=[1, 1]))
    # 左：leave-one-out 范围 vs 全模型
    ax = axes[0]
    y = np.arange(len(S))
    col = ['#c62828' if 'up' in a else '#2e7d32' for a in S.arm]
    ax.hlines(y, S.loo_min, S.loo_max, color=col, lw=6, alpha=.35)
    ax.plot(S.ivw_fixed, y, 'D', color='#0b57d0', ms=5, label='IVW (all instruments)')
    ax.plot(S.ivw_after_outlier_removal, y, 'x', color='#000', ms=5,
            label='IVW after outlier removal')
    ax.axvline(0, color='#9e9e9e', ls='--', lw=.9)
    ax.set_yticks(y); ax.set_yticklabels(labels, fontsize=7.2)
    ax.invert_yaxis()
    ax.set_xlabel('SD of birth weight per log-OR')
    ax.set_title('A  Leave-one-out range (bars) vs full model', fontsize=8.4, loc='left')
    ax.legend(frameon=False, fontsize=6.8, loc='lower right')
    ax.spines[['top', 'right']].set_visible(False)
    # 右：I² 与 Q p
    ax = axes[1]
    ax.barh(y - .18, S.I2_pct, height=.34, color=col, alpha=.85, label='I² (%)')
    ax.set_yticks(y); ax.set_yticklabels(labels, fontsize=7.2); ax.invert_yaxis()
    ax.set_xlabel('I² (%)'); ax.set_xlim(0, 100)
    for i, (i2, qp, k) in enumerate(zip(S.I2_pct, S.Q_p, S.k)):
        ax.text(min(i2 + 2, 92), i - .18, f"I²={i2:.0f}%  Q p={qp:.1e}  k={k}", fontsize=6.4, va='center')
    ax.set_title('B  Heterogeneity is universal', fontsize=8.4, loc='left')
    ax.spines[['top', 'right']].set_visible(False)
    fig.tight_layout(); fig.savefig('FigS2_MR_diagnostics.png', dpi=300)
    fig.savefig('FigS2_MR_diagnostics.pdf')
    print('\n[fig] FigS2_MR_diagnostics.png / .pdf')
    print('[table] MR_diagnostics_table.csv / MR_perSNP_table.csv')


if __name__ == '__main__':
    main()
