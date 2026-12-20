# -*- coding: utf-8 -*-
"""
Robust companion to bootstrap_contrast.py.

The ratio is unstable when the maternal estimate passes near zero (the PE arm),
so the primary contrast is the plain difference  M - F : it needs no assumption
about the coefficient with which a maternal effect leaks into the fetal-genotype
analysis.  Positive and excluding zero => the maternal arm is stronger.

Also reports, for the fetal arm alone, whether it is distinguishable from zero.
"""
import os
import numpy as np
import pandas as pd

RES = r"D:\workbuddy工作空间\03-数据\mr_fetal_control"
B = 20000
rng = np.random.default_rng(7)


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
    be, see = d.b_exp.values, d.se_exp.values
    bM = d.b_out_M.values / be
    sM = np.sqrt(d.se_out_M.values ** 2 / be ** 2 + (d.b_out_M.values ** 2 * see ** 2) / be ** 4)
    bF = d.b_out_F.values / be
    sF = np.sqrt(d.se_out_F.values ** 2 / be ** 2 + (d.b_out_F.values ** 2 * see ** 2) / be ** 4)

    eM, eF = ivw_point(bM, sM), ivw_point(bF, sF)
    df_bs = np.empty(B); f_bs = np.empty(B)
    for i in range(B):
        j = rng.integers(0, k, k)
        m = ivw_point(bM[j], sM[j]); ff = ivw_point(bF[j], sF[j])
        df_bs[i] = m - ff; f_bs[i] = ff
    lo, hi = np.percentile(df_bs, [2.5, 97.5])
    flo, fhi = np.percentile(f_bs, [2.5, 97.5])
    p_diff = min(2 * min((df_bs <= 0).mean(), (df_bs >= 0).mean()), 1.0)
    p_f = min(2 * min((f_bs <= 0).mean(), (f_bs >= 0).mean()), 1.0)
    rows.append(dict(tag=tag, k=k, M=eM, F=eF, diff_M_minus_F=eM - eF,
                     diff_lo=lo, diff_hi=hi, p_diff=p_diff,
                     F_lo=flo, F_hi=fhi, p_F=p_f,
                     maternal_clearly_stronger=(lo > 0)))

out = pd.DataFrame(rows)
out.to_csv(os.path.join(RES, "contrast_diff.csv"), index=False, encoding="utf-8-sig")
pd.set_option("display.width", 200)
print("=== maternal minus fetal, 20,000 instrument bootstraps ===")
print("%-24s %2s %9s %9s %22s %8s %22s %8s" %
      ("tag", "k", "M", "F", "M - F (95% CI)", "p", "F alone (95% CI)", "p"))
for _, r in out.iterrows():
    print("%-24s %2d %+9.4f %+9.4f %+.4f (%+.4f~%+.4f) %8.3f %+.4f (%+.4f~%+.4f) %8.3g"
          % (r.tag, r.k, r.M, r.F, r.diff_M_minus_F, r.diff_lo, r.diff_hi, r.p_diff,
             r.F, r.F_lo, r.F_hi, r.p_F))
gd = out[out.tag.str.contains("GEST_DIABETES")]
print()
print("GD arm: maternal stronger in %d / %d releases" % (int(gd.maternal_clearly_stronger.sum()), len(gd)))
print("GD arm: fetal estimate > 0 in %d / %d releases" % (int((gd.F_lo > 0).sum()), len(gd)))
print("GD arm: fetal >> maternal (diff < 0) in %d / %d releases" % (int((gd.diff_hi < 0).sum()), len(gd)))
