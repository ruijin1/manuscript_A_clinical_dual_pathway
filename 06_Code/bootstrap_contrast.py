# -*- coding: utf-8 -*-
"""
Inference for the maternal-vs-fetal contrast.

Two estimands, both built from the same paired instrument set so that the
sharing of b_exp between the two arms is preserved:

  ratio  = beta_fetal / beta_maternal
           A purely maternal effect leaves a mirror on the fetal side of about
           0.5 (maternal and fetal genotypes correlate at r = 0.5); a purely
           fetal effect gives about 1.0.

  delta  = (2 * beta_fetal - beta_maternal) / 1.5
           Solving  M = alpha + 0.5*delta ,  F = delta + 0.5*alpha  gives
           delta = (2F - M)/1.5 , i.e. the fetal-genotype component itself.
           delta = 0  <=>  no fetal component.

Confidence intervals come from resampling instruments with replacement
(10,000 draws), which keeps the correlation between the two arms.
"""
import os, sys, math, json
import numpy as np
import pandas as pd
from scipy import stats

RES = r"D:\workbuddy工作空间\03-数据\mr_fetal_control"
B = 10000
rng = np.random.default_rng(20261130)


def ivw_point(b, se):
    w = 1.0 / se ** 2
    return (w * b).sum() / w.sum()


rows = []
for f in sorted(os.listdir(RES)):
    if not f.startswith("paired_") or not f.endswith(".csv"):
        continue
    tag = f.replace("paired_", "").replace(".csv", "")
    d = pd.read_csv(os.path.join(RES, f), encoding="utf-8-sig")
    k = len(d)
    if k < 3:
        rows.append(dict(tag=tag, k=k, note="k<3, not bootstrapped"))
        continue
    be, see = d.b_exp.values, d.se_exp.values
    bM = d.b_out_M.values / be
    sM = np.sqrt(d.se_out_M.values ** 2 / be ** 2 +
                 (d.b_out_M.values ** 2 * see ** 2) / be ** 4)
    bF = d.b_out_F.values / be
    sF = np.sqrt(d.se_out_F.values ** 2 / be ** 2 +
                 (d.b_out_F.values ** 2 * see ** 2) / be ** 4)

    eM = ivw_point(bM, sM)
    eF = ivw_point(bF, sF)
    ratio = eF / eM
    delta = (2 * eF - eM) / 1.5

    r_bs = np.empty(B)
    d_bs = np.empty(B)
    for i in range(B):
        j = rng.integers(0, k, k)
        m = ivw_point(bM[j], sM[j])
        ff = ivw_point(bF[j], sF[j])
        r_bs[i] = ff / m
        d_bs[i] = (2 * ff - m) / 1.5

    r_lo, r_hi = np.percentile(r_bs, [2.5, 97.5])
    d_lo, d_hi = np.percentile(d_bs, [2.5, 97.5])
    # bootstrap p for H0: ratio = 0.5 and H0: delta = 0
    pr_05 = 2 * min((r_bs <= 0.5).mean(), (r_bs >= 0.5).mean())
    pd_0 = 2 * min((d_bs <= 0).mean(), (d_bs >= 0).mean())

    rows.append(dict(tag=tag, k=k, ivw_M=eM, ivw_F=eF,
                     ratio=ratio, ratio_lo=r_lo, ratio_hi=r_hi,
                     ratio_le_1=(r_hi < 1.0), p_ratio_eq_0p5=min(pr_05, 1.0),
                     delta=delta, delta_lo=d_lo, delta_hi=d_hi,
                     p_delta_eq_0=min(pd_0, 1.0)))

out = pd.DataFrame(rows)
out.to_csv(os.path.join(RES, "contrast_inference.csv"), index=False, encoding="utf-8-sig")

pd.set_option("display.width", 220); pd.set_option("display.max_columns", 40)
print("=== ratio (fetal/maternal) and fetal component delta, 10,000 instrument bootstraps ===")
print("%-24s %2s %9s %9s %18s %7s %9s %20s %8s" %
      ("tag", "k", "M", "F", "ratio (95% CI)", "p=.5", "delta", "delta (95% CI)", "p=0"))
for _, r in out.iterrows():
    if r.get("note"):
        print("%-24s %2d  %s" % (r.tag, r.k, r.note)); continue
    print("%-24s %2d %+9.4f %+9.4f %+.3f (%.3f~%.3f) %7.3f %+9.4f (%+.4f~%+.4f) %8.3f"
          % (r.tag, r.k, r.ivw_M, r.ivw_F, r.ratio, r.ratio_lo, r.ratio_hi,
             r.p_ratio_eq_0p5, r.delta, r.delta_lo, r.delta_hi, r.p_delta_eq_0))
print()
sub = out[out.note.isna()] if "note" in out.columns else out
print("combinations with ratio CI entirely below 1 (fetal clearly weaker): %d / %d"
      % (int(sub.ratio_hi.lt(1).sum()), len(sub)))
print("combinations whose CI includes 0.5 (compatible with pure maternal mirror): %d / %d"
      % (int(((sub.ratio_lo <= 0.5) & (sub.ratio_hi >= 0.5)).sum()), len(sub)))
print("combinations with delta CI including 0 (no detectable fetal component): %d / %d"
      % (int(((sub.delta_lo <= 0) & (sub.delta_hi >= 0)).sum()), len(sub)))
