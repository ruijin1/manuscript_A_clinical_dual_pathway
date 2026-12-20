# -*- coding: utf-8 -*-
"""Sensitivity analyses for Paper A: unknown exposure status, and mother-clustered SEs.

Reads the site-level Chinese Neonatal Network return (site 072) from two submission
batches and reproduces the four-group comparison plus the simultaneous model.

Usage:
    python clustering_and_unknown_exposure_A.py <new_dir> <old_dir>

The wide tables are used: <new_dir>/site_72_Total.csv and <old_dir>/site_72_Total.csv.
Only the columns named below are read; no other field is touched.
"""
import sys
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import t as tdist

NEW, OLD = sys.argv[1], sys.argv[2]


def read(path):
    # the files are mixed-encoding; latin-1 never fails and only numeric columns are used
    return pd.read_csv(path, encoding="latin-1", low_memory=False)


n = read(f"{NEW}/site_72_Total.csv")
o = read(f"{OLD}/site_72_Total.csv")

a = pd.DataFrame({"bw": n["BirthWeight"], "ga": n["GA"], "sex": n["sex"],
                  "diab": n["Diabetics"], "htn": n["HypertensionPreclampsia"],
                  "batch": 0, "mw": n["motherid"]})
b = pd.DataFrame({"bw": o["BirthWeight"], "ga": o["GestationalAgeWeeks"], "sex": o["Sex"],
                  "diab": o["Diabetics"], "htn": o["HypertensionPreclampsia"],
                  "batch": 1, "mw": o["MotherId"]})
d = pd.concat([a, b], ignore_index=True)
d = d[(d.ga < 32) | (d.bw < 1500)].copy()          # entry criterion

# exposure coded 999 or missing = unknown status
d["unknown"] = (d["diab"].isin([999]) | d["htn"].isin([999])
                | d["diab"].isna() | d["htn"].isna()).astype(int)
d["diab_i"] = d["diab"].replace({999: 0}).fillna(0)
d["htn_i"] = d["htn"].replace({999: 0}).fillna(0)

print(f"included {len(d)}; unknown exposure {int(d.unknown.sum())}; "
      f"unknown mean birth weight {d[d.unknown == 1].bw.mean():.1f} g")

base = d.dropna(subset=["bw"])
for label, dd in [("primary, unknown counted as unexposed", base),
                  ("sensitivity, unknown excluded", base[base.unknown == 0])]:
    ref = dd[(dd.diab_i == 0) & (dd.htn_i == 0)]
    print(f"\n{label}  n = {len(dd)}  reference n = {len(ref)}  "
          f"{ref.bw.mean():.1f} +/- {ref.bw.std():.1f}")
    for (x, y), nm in [((1, 0), "diabetes only"), ((0, 1), "hypertension/PE only"), ((1, 1), "both")]:
        s = dd[(dd.diab_i == x) & (dd.htn_i == y)]
        diff = s.bw.mean() - ref.bw.mean()
        se = np.sqrt(s.bw.var(ddof=1) / len(s) + ref.bw.var(ddof=1) / len(ref))
        df = len(s) + len(ref) - 2
        p = 2 * (1 - tdist.cdf(abs(diff / se), df))
        print(f"  {nm:22s} n = {len(s):3d}  {s.bw.mean():7.1f} +/- {s.bw.std():5.1f}  "
              f"diff {diff:+7.1f}  CI {diff - 1.96 * se:+7.1f} to {diff + 1.96 * se:+7.1f}  p = {p:.4f}")

model = d[~d["diab"].isin([999]) & ~d["htn"].isin([999])]
model = model.dropna(subset=["bw", "ga", "sex", "diab", "htn", "mw"]).copy()
model["mw"] = model["mw"].astype("int64")
print(f"\nmodelled n = {len(model)}; mother clusters = {model.mw.nunique()}; "
      f"clusters of two = {int((model.mw.value_counts() == 2).sum())}")

f = "bw ~ diab + htn + batch + sex + ga"
conv = smf.ols(f, data=model).fit()
clus = smf.ols(f, data=model).fit(cov_type="cluster", cov_kwds={"groups": model.mw})


def contrast(fit):
    c = fit.cov_params()
    est = fit.params["htn"] - fit.params["diab"]
    se = np.sqrt(c.loc["htn", "htn"] + c.loc["diab", "diab"] - 2 * c.loc["htn", "diab"])
    return est, se


for nm, fit in [("conventional", conv), ("clustered on mother", clus)]:
    est, se = contrast(fit)
    print(f"{nm:22s} contrast {est:7.1f}  SE {se:5.2f}  CI {est - 1.96 * se:7.1f} to {est + 1.96 * se:7.1f}")
    for k in ("diab", "htn"):
        print(f"    {k:5s} {fit.params[k]:7.1f}  SE {fit.bse[k]:5.2f}")

inter = smf.ols("bw ~ diab*htn + batch + sex + ga", data=model).fit(
    cov_type="cluster", cov_kwds={"groups": model.mw})
print(f"interaction (clustered) {inter.params['diab:htn']:.1f}  SE {inter.bse['diab:htn']:.1f}  "
      f"p = {inter.pvalues['diab:htn']:.3f}")
