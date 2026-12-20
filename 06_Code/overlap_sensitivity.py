# -*- coding: utf-8 -*-
"""Overlap sensitivity for the MR layer.

Sample overlap between the FinnGen exposure GWAS and the EGG outcome GWAS cannot be
excluded.  Overlap correlates the per-instrument ratio estimates with one another,
so the IVW standard error computed under independence is too small.  Rather than
imputing an overlap fraction we bound the consequence: assume a constant correlation
rho among all pairs of ratio estimates and inflate the IVW variance accordingly.

    Var_rho = [ sum_j w_j^2 s_j^2 + rho * sum_{j != k} w_j w_k s_j s_k ] / (sum_j w_j)^2

with w_j = 1/s_j^2 the IVW weight and s_j the delta-method SE of ratio j.
rho = 0 reproduces the reported interval; rho = 1 is the degenerate case in which
every instrument carries the same error (design effect = k).
"""
import os, sys, json, math
import numpy as np
import pandas as pd

OUT = "D:/workbuddy工作空间/03-数据/mr_upgrade"
RES = "D:/workbuddy工作空间/03-数据/mr_overlap_sensitivity"
os.makedirs(RES, exist_ok=True)

ARMS = [
    ("R5",  "GEST_DIABETES"),
    ("R9",  "GEST_DIABETES"),
    ("R10", "GEST_DIABETES"),
    ("R11", "GEST_DIABETES"),
    ("R9",  "O15_PRE_OR_ECLAMPSIA"),
    ("R10", "O15_PRE_OR_ECLAMPSIA"),
    ("R11", "O15_PRE_OR_ECLAMPSIA"),
]
RHO = [0.0, 0.1, 0.2, 0.3, 0.5]

robust = pd.read_csv(os.path.join(OUT, "mr_robust_summary.csv"), encoding="utf-8-sig")


def ratio_sigma(d):
    """Delta-method SE of each Wald ratio (exposure measurement error included)."""
    b = d.b_exp.values
    bo = d.b_out.values
    se_e = d.se_exp.values
    se_o = d.se_out.values
    return np.sqrt(se_o ** 2 / b ** 2 + bo ** 2 * se_e ** 2 / b ** 4)


def ivw(d):
    s = ratio_sigma(d)
    w = 1.0 / s ** 2
    est = float((w * (d.b_out.values / d.b_exp.values)).sum() / w.sum())
    return est, s, w


def inflate(s, w, rho):
    """Variance ratio relative to the independence case."""
    base = float((w ** 2 * s ** 2).sum())          # = sum w
    cross = float((w * s).sum() ** 2 - (w ** 2 * s ** 2).sum())
    var = (base + rho * cross) / float(w.sum() ** 2)
    var0 = base / float(w.sum() ** 2)
    return var, math.sqrt(var / var0)


rows = []
for rel, ep in ARMS:
    f = os.path.join(OUT, "harmonised_%s_%s.csv" % (rel, ep))
    if not os.path.exists(f):
        continue
    d = pd.read_csv(f, encoding="utf-8-sig")
    arm = "up" if ep == "GEST_DIABETES" else "down"

    sel = robust[(robust.release == rel) & (robust.arm.str.startswith(arm))]
    dropped = []
    if len(sel):
        raw = str(sel.iloc[0].dropped_rsids)
        if raw and raw != "nan":
            dropped = [x for x in raw.replace(";", ",").split(",") if x.strip()]
    dropped = [x.strip() for x in dropped]

    for label, dd in (("all", d), ("robust", d[~d.rsid.isin(dropped)] if dropped else d)):
        if len(dd) < 2:
            continue
        est, s, w = ivw(dd)
        for rho in RHO:
            var, fac = inflate(s, w, rho)
            se = math.sqrt(var)
            rows.append(dict(release=rel, arm=arm, spec=label, k=len(dd), rho=rho,
                             est=est, se=se, lo=est - 1.96 * se, hi=est + 1.96 * se,
                             inflator=fac, excludes_zero=(est - 1.96 * se > 0) or (est + 1.96 * se < 0)))

o = pd.DataFrame(rows)
o.to_csv(os.path.join(RES, "overlap_sensitivity.csv"), index=False, encoding="utf-8-sig")

pd.set_option("display.width", 250)
for label in ("all", "robust"):
    sub = o[(o.spec == label) & (o.arm == "up")]
    if not len(sub):
        continue
    print("=== gestational diabetes, %s-instrument IVW ===" % label)
    print("%-5s %2s %5s %9s %9s %9s %7s %s" % ("rel", "k", "rho", "est", "lo", "hi", "infl", "excl0"))
    for _, r in sub.iterrows():
        print("%-5s %2d %5.1f %+9.4f %+9.4f %+9.4f %7.2f %s"
              % (r.release, r.k, r.rho, r.est, r.lo, r.hi, r.inflator, "yes" if r.excludes_zero else "NO"))
    print()

for label in ("all",):
    sub = o[(o.spec == label) & (o.arm == "down")]
    if not len(sub):
        continue
    print("=== pre-eclampsia, all-instrument IVW ===")
    print("%-5s %2s %5s %9s %9s %9s %7s %s" % ("rel", "k", "rho", "est", "lo", "hi", "infl", "excl0"))
    for _, r in sub.iterrows():
        print("%-5s %2d %5.1f %+9.4f %+9.4f %+9.4f %7.2f %s"
              % (r.release, r.k, r.rho, r.est, r.lo, r.hi, r.inflator, "yes" if r.excludes_zero else "NO"))
    print()

print("=== headline: largest rho at which every GD release still excludes zero ===")
for label in ("all", "robust"):
    sub = o[(o.spec == label) & (o.arm == "up")]
    if not len(sub):
        continue
    ok = []
    for rho in RHO:
        s2 = sub[sub.rho == rho]
        if len(s2) and s2.excludes_zero.all():
            ok.append(rho)
    print("  %-7s max rho with all releases excluding zero: %s" % (label, max(ok) if ok else "none"))
