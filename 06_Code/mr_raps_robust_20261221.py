# -*- coding: utf-8 -*-
"""
MR-RAPS and directional pleiotropy checks on the A-manuscript diabetes arm.
Uses the REAL harmonised summary statistics already on disk (no fabricated numbers).

Standard b_out-scale implementation:
  model:  b_out_i = beta * b_exp_i + eps_i
  var:    sigma_i^2 = se_out_i^2 + beta^2 * se_exp_i^2 + tau^2
  MR-RAPS: t-distribution (df=4) robust profile likelihood -> beta, tau^2,
           no instrument removed.  tau^2 absorbs overdispersion.
  MR-Egger: WLS of b_out on b_exp with weights 1/se_out^2; intercept tests
           directional (balanced) horizontal pleiotropy.

IVW (multiplicative RE) is reported first as a sanity check: it must reproduce
the manuscript values +0.079 / +0.104 / +0.093 / +0.089.
"""
import csv, math
import numpy as np

DATA = r"D:/workbuddy工作空间/03-数据/mr_upgrade"
FILES = {
    "R5": "harmonised_R5_GEST_DIABETES.csv",
    "R9": "harmonised_R9_GEST_DIABETES.csv",
    "R10": "harmonised_R10_GEST_DIABETES.csv",
    "R11": "harmonised_R11_GEST_DIABETES.csv",
}

def load(path):
    d = dict(bx=[], sx=[], by=[], sy=[], rsid=[], gene=[])
    with open(path, encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            d["bx"].append(float(r["b_exp"])); d["sx"].append(float(r["se_exp"]))
            d["by"].append(float(r["b_out"])); d["sy"].append(float(r["se_out"]))
            d["rsid"].append(r["rsid"]); d["gene"].append(r["gene"])
    for k in ("bx","sx","by","sy"):
        d[k] = np.array(d[k])
    return d

def ivw(d, re=True):
    bx, by, sy = d["bx"], d["by"], d["sy"]
    ratio = by/bx
    w = bx**2 / sy**2                      # IVW weights = 1/var(ratio)
    beta = np.sum(w*ratio)/np.sum(w)
    se = math.sqrt(1.0/np.sum(w))
    Q = np.sum(w*(ratio-beta)**2)
    k = len(bx); phi = max(Q/(k-1), 1.0)
    if re: se *= math.sqrt(phi)
    return beta, se, Q, phi

def egger(d):
    bx, by, sy = d["bx"], d["by"], d["sy"]
    w = 1.0/sy**2
    X = np.column_stack([np.ones(len(bx)), bx])
    WX = X*w[:,None]
    A = np.linalg.inv(X.T@WX)
    coef = A@(WX.T@by)
    resid = by - X@coef
    Q = np.sum(w*resid**2)
    phi = max(Q/(len(bx)-2), 1.0)
    se = np.sqrt(np.diag(A))*math.sqrt(phi)
    intercept, slope = coef
    z = intercept/se[0]
    p = 2*(1-0.5*(1+math.erf(abs(z)/math.sqrt(2))))
    return intercept, se[0], p, slope, se[1]

def raps_t(d, df=4.0, tau_grid=None):
    bx, by, sx, sy = d["bx"], d["by"], d["sx"], d["sy"]
    if tau_grid is None:
        tau_grid = np.concatenate([[0.0], np.logspace(-5, 0.5, 160)])
    best = None
    for tau2 in tau_grid:
        # starting beta at IVW on b_out scale
        w0 = bx**2/(sy**2 + tau2)
        beta = float(np.sum(w0*bx*by)/np.sum(w0*bx**2))
        for _ in range(200):
            var = sy**2 + beta**2*sx**2 + tau2
            dlt = by - beta*bx
            # t log-likelihood score & Hessian wrt beta
            g = np.sum(((df+1)*bx*dlt)/(df*var + dlt**2))
            h = np.sum((df+1)*bx**2*(df*var - dlt**2)/(df*var + dlt**2)**2)
            if h <= 0: break
            step = g/h
            beta += step
            if abs(step) < 1e-11: break
        var = sy**2 + beta**2*sx**2 + tau2
        dlt = by - beta*bx
        ll = -0.5*np.sum(np.log(var)) - ((df+1)/2)*np.sum(np.log1p(dlt**2/(df*var)))
        info = np.sum((df+1)*bx**2*(df*var - dlt**2)/(df*var + dlt**2)**2)
        se = math.sqrt(1.0/info) if info>0 else float("nan")
        if best is None or ll > best[0]:
            best = (ll, beta, se, tau2)
    return best[1], best[2], best[3]

def main():
    print("="*72)
    print("MR-RAPS robustness check - A manuscript, gestational diabetes arm")
    print("(standard b_out-scale implementation; no instrument removed)")
    print("="*72)
    for rel, f in FILES.items():
        d = load(DATA+"/"+f)
        b, se, Q, phi = ivw(d, re=True)
        intc, se_i, p_i, slope, se_s = egger(d)
        rb, rs, tau2 = raps_t(d)
        k = len(d["bx"]); fmin = np.min(d["bx"]**2/d["sx"]**2)
        print(f"\n--- {rel}  k={k}  F(min)={fmin:.1f} ---")
        print(f"  IVW (RE)       : {b:+.4f} (SE {se:.4f})  Q={Q:.1f} phi={phi:.2f}")
        print(f"  MR-RAPS (t4)   : {rb:+.4f} (SE {rs:.4f})  tau2={tau2:.5f}  95%CI ({rb-1.96*rs:+.4f}, {rb+1.96*rs:+.4f})")
        print(f"  Egger slope    : {slope:+.4f} (SE {se_s:.4f})")
        print(f"  Egger intercept: {intc:+.4f} (SE {se_i:.4f}, p={p_i:.3f})  [directional pleiotropy test]")
    print("\nDone.")

if __name__ == "__main__":
    main()
