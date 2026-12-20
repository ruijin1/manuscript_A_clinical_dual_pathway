# -*- coding: utf-8 -*-
"""
MR 稳健性重算：对每个 release × 通路
  · 全工具变量集：固定效应 IVW、随机效应 IVW、Cochran Q、I²
  · 迭代剔除离群值（MR-PRESSO 式，Q p > 0.05 停）后的同一套统计量（含 SE 与 95% CI）
输出：
  mr_robust_summary.csv                —— 每个 release×通路一行（含区间）
  AdditionalTable_S11_MR_diagnostics.csv
  AdditionalTable_S12_MR_perSNP.csv
"""
import os, glob, math
import numpy as np, pandas as pd
from scipy import stats

DATA = r"D:\workbuddy工作空间\03-数据\mr_upgrade"
ARM = {"GEST_DIABETES": "up (gestational diabetes)",
       "O15_PRE_OR_ECLAMPSIA": "down (pre-eclampsia)"}


def wald(df):
    b = df.b_out.values / df.b_exp.values
    se = np.sqrt((df.se_out.values ** 2) / (df.b_exp.values ** 2)
                 + (df.b_out.values ** 2 * df.se_exp.values ** 2) / (df.b_exp.values ** 4))
    return b, se


def ivw(b, se, random=False):
    w = 1.0 / se ** 2
    est = float((w * b).sum() / w.sum())
    k = len(b)
    se_fe = math.sqrt(1.0 / w.sum())
    if k < 2:
        return est, se_fe, np.nan, np.nan, np.nan
    Q = float((w * (b - est) ** 2).sum())
    qp = float(1 - stats.chi2.cdf(Q, k - 1))
    phi = Q / (k - 1)
    sed = se_fe * math.sqrt(phi) if (random and phi > 1) else se_fe
    I2 = max(0.0, (Q - (k - 1)) / Q) * 100 if Q > 0 else 0.0
    return est, sed, Q, qp, I2


def analyse(df, label):
    rel = label.split("_")[0]
    arm = ARM[label.split("_", 1)[1]]
    b, se = wald(df)
    e_fe, s_fe, Q, qp, I2 = ivw(b, se, random=False)
    e_re, s_re, *_ = ivw(b, se, random=True)

    # 迭代剔除离群值：先看 Q p，若 < 0.05 则剔一个最大标准化残差的工具，重复
    keep = np.ones(len(b), bool)
    dropped = []
    while keep.sum() >= 3:
        bb, ss = b[keep], se[keep]
        e, s, Qc, qpc, _ = ivw(bb, ss, random=False)
        if qpc > 0.05:
            break
        ww = 1.0 / ss ** 2
        resid = (bb - e) / np.sqrt(1.0 / ww)
        idx = np.where(keep)[0][int(np.argmax(np.abs(resid)))]
        dropped.append((df.rsid.iloc[idx], df.gene.iloc[idx], df.chr.iloc[idx], int(df.pos.iloc[idx])))
        keep[idx] = False
    br, sr = b[keep], se[keep]
    e_fe_r, s_fe_r, Q_r, qp_r, I2_r = ivw(br, sr, random=False)
    e_re_r, s_re_r, *_ = ivw(br, sr, random=True)

    row = dict(
        release=rel, arm=arm,
        k_all=len(b), F_min=float(df.F.min()), F_med=float(df.F.median()),
        ivw_fe_all=e_fe, fe_lo_all=e_fe - 1.96 * s_fe, fe_hi_all=e_fe + 1.96 * s_fe,
        ivw_re_all=e_re, re_lo_all=e_re - 1.96 * s_re, re_hi_all=e_re + 1.96 * s_re,
        Q_p_all=qp, I2_all=I2,
        k_robust=int(keep.sum()), n_dropped=len(dropped),
        dropped_rsids=",".join(d[0] for d in dropped),
        dropped_genes=",".join(str(d[1]) for d in dropped),
        ivw_fe_robust=e_fe_r, fe_lo_robust=e_fe_r - 1.96 * s_fe_r, fe_hi_robust=e_fe_r + 1.96 * s_fe_r,
        ivw_re_robust=e_re_r, re_lo_robust=e_re_r - 1.96 * s_re_r, re_hi_robust=e_re_r + 1.96 * s_re_r,
        Q_p_robust=qp_r, I2_robust=I2_r)
    # 逐工具变量明细
    per = []
    w = 1.0 / se ** 2
    contrib = w * (b - e_fe) ** 2 / Q * 100 if Q > 0 else np.zeros(len(b))
    for i, r in enumerate(df.itertuples()):
        m = np.ones(len(b), bool); m[i] = False
        lo_e, lo_s, *_ = ivw(b[m], se[m], random=True) if m.sum() >= 2 else (np.nan, np.nan, 0, 0, 0)
        per.append(dict(release=rel, arm=arm, rsid=r.rsid, chr=r.chr, pos=r.pos,
                        nearest_gene=r.gene, p_exp=r.p_exp, F=r.F,
                        b_exp=r.b_exp, se_exp=r.se_exp, b_out=r.b_out, se_out=r.se_out,
                        wald=b[i], wald_lo=b[i] - 1.96 * se[i], wald_hi=b[i] + 1.96 * se[i],
                        Q_contrib_pct=contrib[i],
                        is_outlier=r.rsid in set(d[0] for d in dropped),
                        loo_ivw=lo_e, loo_ivw_se=lo_s))
    return row, pd.DataFrame(per)


def main():
    rows, pers = [], []
    for f in sorted(glob.glob(os.path.join(DATA, "harmonised_*.csv"))):
        label = os.path.basename(f)[len("harmonised_"):-len(".csv")]
        df = pd.read_csv(f)
        if len(df) < 2:
            print(f"[skip] {label}: k={len(df)}（不可估计）")
            continue
        r, p = analyse(df, label)
        rows.append(r); pers.append(p)

    S = pd.DataFrame(rows)
    order = {"R5": 0, "R9": 1, "R10": 2, "R11": 3}
    S["__o"] = S.release.map(order)
    S["__a"] = S.arm.str.startswith("up").map({True: 0, False: 1})
    S = S.sort_values(["__a", "__o"]).drop(columns=["__o", "__a"]).reset_index(drop=True)
    S.to_csv(os.path.join(DATA, "mr_robust_summary.csv"), index=False, encoding="utf-8-sig")

    P = pd.concat(pers, ignore_index=True)
    cols = ["release", "arm", "k_all", "F_min", "F_med", "ivw_fe_all", "fe_lo_all", "fe_hi_all",
            "ivw_re_all", "re_lo_all", "re_hi_all", "Q_p_all", "I2_all",
            "k_robust", "n_dropped", "dropped_rsids", "dropped_genes",
            "ivw_fe_robust", "fe_lo_robust", "fe_hi_robust",
            "ivw_re_robust", "re_lo_robust", "re_hi_robust", "Q_p_robust", "I2_robust"]
    S[cols].to_csv("AdditionalTable_S11_MR_diagnostics.csv", index=False, encoding="utf-8-sig")
    P.to_csv("AdditionalTable_S12_MR_perSNP.csv", index=False, encoding="utf-8-sig")

    pd.set_option("display.width", 260); pd.set_option("display.max_columns", 40)
    print("=== 全工具变量 vs 剔除离群值后（IVW）===")
    for _, r in S.iterrows():
        tag = "↑" if r.arm.startswith("up") else "↓"
        print(f"\n{tag} {r.release}  k: {r.k_all} → {r.k_robust}   (剔 {r.n_dropped}: {r.dropped_rsids or '—'})")
        print(f"   全工具 FE IVW {r.ivw_fe_all:+.4f} ({r.fe_lo_all:+.4f}, {r.fe_hi_all:+.4f})  "
              f"RE {r.ivw_re_all:+.4f} ({r.re_lo_all:+.4f}, {r.re_hi_all:+.4f})  I²={r.I2_all:.0f}%  Q p={r.Q_p_all:.2e}")
        print(f"   剔离群 FE IVW {r.ivw_fe_robust:+.4f} ({r.fe_lo_robust:+.4f}, {r.fe_hi_robust:+.4f})  "
              f"RE {r.ivw_re_robust:+.4f} ({r.re_lo_robust:+.4f}, {r.re_hi_robust:+.4f})  I²={r.I2_robust:.0f}%  Q p={r.Q_p_robust:.3f}")
    print("\n[table] AdditionalTable_S11_MR_diagnostics.csv / AdditionalTable_S12_MR_perSNP.csv")
    print("[data]  mr_robust_summary.csv")


if __name__ == "__main__":
    main()
