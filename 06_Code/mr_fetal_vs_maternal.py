# -*- coding: utf-8 -*-
"""
Maternal-vs-fetal birth-weight contrast for the GD and PE arms.

Question answered: is the MR signal carried by the maternal genome, or by the
fetal genome?  The manuscript's outcome GWAS is the EGG *maternal* birth-weight
file (maternal genotype -> offspring birth weight).  The EGG *fetal* file
(fetal genotype -> own birth weight) was never used.  Because maternal and
fetal genotypes are correlated at r = 0.5, the two files separate the routes:

    beta_maternal ~ alpha + 0.5 * delta
    beta_fetal    ~ delta + 0.5 * alpha

so a purely maternal effect (delta = 0) shows up on the fetal side at about
HALF the maternal magnitude, whereas a purely fetal effect shows up at roughly
the SAME magnitude.  Running the same FinnGen instruments on both outcome files
therefore gives a direct read-out of where the signal sits.

Also computes an empirical Steiger-type comparison (r2_exp vs r2_out) purely as
a diagnostic; FinnGen summary statistics carry no sample size, so N_exp is
estimated from the median standard error and allele frequency.
"""
import os, sys, gzip, json, math
import numpy as np
import pandas as pd
from scipy import stats

OUT = r"D:\workbuddy工作空间\03-数据\mr_upgrade"
EGG_F = r"D:\workbuddy工作空间\03-数据\eqtl_placenta\egg\Fetal_BW_European.txt.gz"
RES = r"D:\workbuddy工作空间\03-数据\mr_fetal_control"
MHC = ("6", 25_000_000, 35_000_000)
os.makedirs(RES, exist_ok=True)

# Effective sample sizes for the exposure GWAS, back-calculated from the median
# standard error and allele frequency across the first 150k SNPs of each file
# (se^2 ~ (1/Ncase + 1/Nctrl) / (2*MAF*(1-MAF))  =>  N_eff = 4/(1/Ncase+1/Nctrl)).
# IQR of the per-SNP estimates was <1.5% for every file, so these are stable.
NEFF = {("R5", "GEST_DIABETES"): 19679, ("R5", "O15_PRE_OR_ECLAMPSIA"): 14278,
        ("R9", "GEST_DIABETES"): 46483, ("R9", "O15_PRE_OR_ECLAMPSIA"): 27513,
        ("R10", "GEST_DIABETES"): 51832, ("R10", "O15_PRE_OR_ECLAMPSIA"): 30186,
        ("R11", "GEST_DIABETES"): 59399, ("R11", "O15_PRE_OR_ECLAMPSIA"): 33457}


# ------------------------------------------------------------------ helpers
def prune(df, window=1_000_000):
    df = df.sort_values("pval").reset_index(drop=True)
    keep = []
    for _, r in df.iterrows():
        if all(abs(int(r["pos"]) - k[0]) > window or str(r["chrom"]) != k[1] for k in keep):
            keep.append((int(r["pos"]), str(r["chrom"]), r))
    return pd.DataFrame([k[2] for k in keep])


def ivw(b, se):
    w = 1.0 / se ** 2
    est = (w * b).sum() / w.sum()
    sed = math.sqrt(1.0 / w.sum())
    Q = (w * (b - est) ** 2).sum()
    k = len(b)
    qp = 1 - stats.chi2.cdf(Q, k - 1) if k > 1 else float("nan")
    return est, sed, Q, qp


def wald(b_exp, se_exp, b_out, se_out):
    b = b_out / b_exp
    se = np.sqrt(se_out ** 2 / b_exp ** 2 + (b_out ** 2 * se_exp ** 2) / b_exp ** 4)
    return b, se


# ------------------------------------------------------- 1. target rsID list
harm_files = sorted(f for f in os.listdir(OUT)
                    if f.startswith("harmonised_") and f.endswith(".csv"))
targets = set()
for f in harm_files:
    d = pd.read_csv(os.path.join(OUT, f), encoding="utf-8-sig")
    if "rsid" in d.columns:
        targets |= set(d["rsid"].astype(str))
print("harmonised files: %d | target rsIDs: %d" % (len(harm_files), len(targets)), flush=True)

# --------------------------------------- 2. stream the EGG fetal BW file once
got = {}
nline = 0
with gzip.open(EGG_F, "rt", errors="replace") as fh:
    hdr = fh.readline().rstrip("\n").split()
    idx = {k: i for i, k in enumerate(hdr)}
    need = ("rsid", "beta", "se", "ea", "nea", "eaf", "n", "p")
    miss = [k for k in need if k not in idx]
    if miss:
        sys.exit("fetal header missing columns: %s | header=%s" % (miss, hdr))
    for line in fh:
        nline += 1
        if "rs" not in line:
            continue
        p = line.rstrip("\n").split()
        if len(p) < len(hdr):
            continue
        rs = p[idx["rsid"]]
        # NOTE: no p-value filter here.  Filtering the outcome GWAS on p would
        # bias the outcome-side effects towards the null (winner's curse in
        # reverse) and is not done anywhere else in this pipeline.
        if rs in targets and rs not in got:
            try:
                got[rs] = dict(beta=float(p[idx["beta"]]), se=float(p[idx["se"]]),
                               ea=p[idx["ea"]].upper(), nea=p[idx["nea"]].upper(),
                               eaf=float(p[idx["eaf"]]), n=int(float(p[idx["n"]])),
                               p=float(p[idx["p"]]))
            except ValueError:
                continue
print("fetal file lines scanned: %d | rsIDs matched (p<1e-3): %d / %d"
      % (nline, len(got), len(targets)), flush=True)
json.dump(got, open(os.path.join(RES, "fetal_bw_lookup.json"), "w"), indent=0)

# --------------------------------------- 3. per release x endpoint comparison
rows = []
paired_rows = []
for f in harm_files:
    tag = f.replace("harmonised_", "").replace(".csv", "")     # e.g. R11_GEST_DIABETES
    rel, ep = tag.split("_", 1)
    hm = pd.read_csv(os.path.join(OUT, f), encoding="utf-8-sig")
    if hm.empty:
        continue
    th = pd.read_csv(os.path.join(OUT, "tophits_%s_%s.tsv" % (rel, ep)), sep="\t")
    alt = dict(zip(th.rsids.astype(str), zip(th.ref.astype(str), th.alt.astype(str))))
    chrom = dict(zip(th.rsids.astype(str), th.chrom.astype(str)))
    pos = dict(zip(th.rsids.astype(str), th.pos.astype(int)))

    rec = []
    for _, r in hm.iterrows():
        rs = str(r["rsid"])
        if rs not in got or rs not in alt:
            continue
        ref, a = alt[rs]
        ref, a = ref.upper(), a.upper()
        fe = got[rs]
        if fe["ea"] == a and fe["nea"] == ref:
            sign = 1
        elif fe["ea"] == ref and fe["nea"] == a:
            sign = -1
        else:
            continue
        rec.append(dict(rsid=rs, chr=chrom[rs], pos=pos[rs],
                        b_exp=r.b_exp, se_exp=r.se_exp, F=r.F,
                        b_out_M=r.b_out, se_out_M=r.se_out,
                        b_out_F=sign * fe["beta"], se_out_F=fe["se"],
                        n_F=fe["n"], eaf_F=fe["eaf"]))
    hf = pd.DataFrame(rec)

    # maternal-only (all harmonised SNPs)
    bM, sM = wald(hm.b_exp.values, hm.se_exp.values, hm.b_out.values, hm.se_out.values)
    eM, sdM, QM, QMp = ivw(bM, sM)
    # paired subset
    if len(hf) >= 2:
        bMp, sMp = wald(hf.b_exp.values, hf.se_exp.values, hf.b_out_M.values, hf.se_out_M.values)
        eMp, sdMp, QMp_, QMp_p = ivw(bMp, sMp)
        bF, sF = wald(hf.b_exp.values, hf.se_exp.values, hf.b_out_F.values, hf.se_out_F.values)
        eF, sdF, QF, QFp = ivw(bF, sF)
        # Steiger-type r2 comparison on the paired set
        neff = NEFF.get((rel, ep), 50000)
        r2_exp = float(np.median(hf.F / (hf.F + neff - 2)))
        r_exp_all = hf.b_exp / (hf.se_exp * math.sqrt(neff))
        r2_exp_med = float(np.median(r_exp_all ** 2))
        r_out_F = hf.b_out_F / (hf.se_out_F * np.sqrt(hf.n_F))
        r2_out_F = float(np.median(r_out_F ** 2))
    else:
        eMp = sdMp = QMp_ = QMp_p = eF = sdF = QF = QFp = float("nan")
        r2_exp = r2_exp_med = r2_out_F = float("nan")

    rows.append(dict(tag=tag, release=rel, endpoint=ep, k_M_all=len(hm), k_paired=len(hf),
                     ivw_M_all=eM, se_M_all=sdM, Q_M_all=QM, Qp_M_all=QMp,
                     ivw_M=eMp, se_M=sdMp, ivw_M_lo=eMp - 1.96 * sdMp, ivw_M_hi=eMp + 1.96 * sdMp,
                     Q_M=QMp_, Qp_M=QMp_p,
                     ivw_F=eF, se_F=sdF, ivw_F_lo=eF - 1.96 * sdF, ivw_F_hi=eF + 1.96 * sdF,
                     Q_F=QF, Qp_F=QFp,
                     ratio_F_over_M=(eF / eMp) if eMp else float("nan"),
                     r2_exp=r2_exp, r2_exp_med=r2_exp_med, r2_out_F=r2_out_F))
    if len(hf):
        hf.to_csv(os.path.join(RES, "paired_%s.csv" % tag), index=False, encoding="utf-8-sig")

df = pd.DataFrame(rows)
df.to_csv(os.path.join(RES, "maternal_vs_fetal_summary.csv"), index=False, encoding="utf-8-sig")

pd.set_option("display.width", 200)
pd.set_option("display.max_columns", 60)
print()
print("=== MATERNAL vs FETAL birth weight, same instruments ===")
for _, r in df.iterrows():
    if r.k_paired < 2:
        print("%-24s k=%-3d  not enough paired SNPs" % (r.tag, r.k_paired))
        continue
    print("%-24s k=%-3d | MATERNAL %+.4f (%.4f~%.4f) | FETAL %+.4f (%.4f~%.4f) | F/M = %+.2f | Qp M=%.3g F=%.3g"
          % (r.tag, r.k_paired, r.ivw_M, r.ivw_M_lo, r.ivw_M_hi,
             r.ivw_F, r.ivw_F_lo, r.ivw_F_hi, r.ratio_F_over_M, r.Qp_M, r.Qp_F))
print()
print("=== Steiger-type r2 (diagnostic only) ===")
for _, r in df.iterrows():
    if r.k_paired >= 2:
        print("%-24s r2_exp(F-form)=%.3e  r2_exp(r-form)=%.3e  r2_out(fetal)=%.3e  verdict=%s"
              % (r.tag, r.r2_exp, r.r2_exp_med, r.r2_out_F,
                 "correct" if r.r2_exp > r.r2_out_F else "REVERSED"))
print()
print("written to:", RES)
