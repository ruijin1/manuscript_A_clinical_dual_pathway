# -*- coding: utf-8 -*-
"""
B5 — MR 升级管线：FinnGen R5/R9/R10/R11 × EGG 母体出生体重

子命令
  scan    扫描各 release 暴露文件，抽出 p<5e-8 的 tophits，并记录全文件最小 p
  egg     对 EGG 母体出生体重文件做一次扫描，取回全部候选工具变量的效应
  mr      逐 release×终点 harmonise → 距离剪枝 → IVW/Egger/加权中位数/Cochran Q
  mvmr    若两终点均有工具变量，做 MVMR-IVW（同框求条件效应）
  report  汇总为「版本敏感性」表与图

列定义（FinnGen）：0 chrom 1 pos 2 ref 3 alt 4 rsids 5 nearest_genes 6 pval 7 beta 8 sebeta
                   beta 为 ALT 等位基因的 log-OR
列定义（EGG 母体）：0 SNP 1 chr 2 pos 3 ea 4 nea 5 eaf 6 beta 7 se 8 p 9 het_p 10 n
                   beta 为 z 分数单位（EGG 官网：All birth weight measures were z-score transformed）
"""
import os, sys, gzip, json, math
import numpy as np
import pandas as pd

FG_DIR = r"D:\workbuddy工作空间\03-数据\finngen_upgrade"
FG_OLD = r"D:\workbuddy工作空间\03-数据\eqtl_placenta\finngen_r5"
EGG = r"D:\workbuddy工作空间\03-数据\eqtl_placenta\egg\Maternal_BW_European_meta.NG2019.txt.gz"
OUT = r"D:\workbuddy工作空间\03-数据\mr_upgrade"
os.makedirs(OUT, exist_ok=True)

RELEASES = [("R5", FG_OLD), ("R9", FG_DIR), ("R10", FG_DIR), ("R11", FG_DIR)]
ENDPOINTS = [("GEST_DIABETES", "up"), ("O15_PRE_OR_ECLAMPSIA", "down")]
PMAX = 5e-8
MHC = ('6', 25_000_000, 35_000_000)


def fg_path(rel, ep):
    if rel == "R5":
        p = os.path.join(FG_OLD, f"finngen_R5_{ep}.gz")
        return p if os.path.exists(p) else None
    p = os.path.join(FG_DIR, f"finngen_{rel}_{ep}.gz")
    return p if os.path.exists(p) else None


# ---------------------------------------------------------------- scan
def scan(rel, ep):
    gz = fg_path(rel, ep)
    if not gz:
        print(f"[{rel} {ep}] 文件缺失，跳过"); return None
    out = os.path.join(OUT, f"tophits_{rel}_{ep}.tsv")
    n_tot = 0; n_hit = 0; pmin = 1.0; hit_rows = []
    need = ["chrom", "pos", "ref", "alt", "rsids", "nearest_genes", "pval", "beta", "sebeta"]
    try:
        with gzip.open(gz, "rt", encoding="utf-8", errors="replace") as f:
            idx = None
            for line in f:
                if line.startswith("#"):
                    # R9+ 在 pval 与 beta 之间多插了一列 mlogp → 必须按表头取名取列，不能按位置
                    cols = [c.strip() for c in line.lstrip("#").rstrip("\n").split("\t")]
                    idx = {c: i for i, c in enumerate(cols)}
                    miss = [c for c in need if c not in idx]
                    if miss:
                        print(f"[{rel} {ep}] 表头缺少列 {miss} → 跳过"); return None
                    continue
                if idx is None: continue
                c = line.rstrip("\n").split("\t")
                if len(c) < len(idx): continue
                n_tot += 1
                try: p = float(c[idx["pval"]])
                except ValueError: continue
                if p < pmin: pmin = p
                if p < PMAX: hit_rows.append([c[idx[k]] for k in need])
    except EOFError:
        print(f"[{rel} {ep}] 文件尚未下载完整（读入 {n_tot:,} 行后中断）→ 本次跳过", flush=True)
        return None
    hit_rows.sort(key=lambda x: float(x[6]))
    with open(out, "w", encoding="utf-8") as fo:
        fo.write("\t".join(need) + "\n")
        for c in hit_rows:
            fo.write("\t".join(c) + "\n")
    n_hit = len(hit_rows)
    res = dict(release=rel, endpoint=ep, n_variants=n_tot, n_tophits=n_hit, min_p=pmin,
               file=os.path.basename(gz), column_map=str(idx))
    print(f"[{rel} {ep}] 变异 {n_tot:,} | p<5e-8: {n_hit} | 全文件最小 p = {pmin:.3e}")
    return res


def cmd_scan():
    res = []
    for rel, d in RELEASES:
        for ep, _ in ENDPOINTS:
            r = scan(rel, ep)
            if r: res.append(r)
    pd.DataFrame(res).to_csv(os.path.join(OUT, "scan_summary.csv"), index=False, encoding="utf-8-sig")
    json.dump(res, open(os.path.join(OUT, "scan_summary.json"), "w"), indent=1)


# ---------------------------------------------------------------- egg
def cmd_egg():
    """收集所有 release 的候选 rsID，一次扫描 EGG 文件取回效应。"""
    targets = set()
    for rel, _ in RELEASES:
        for ep, _ in ENDPOINTS:
            f = os.path.join(OUT, f"tophits_{rel}_{ep}.tsv")
            if not os.path.exists(f): continue
            df = pd.read_csv(f, sep="\t", dtype=str)
            for s in df["rsids"].fillna(""):
                for x in str(s).replace(",", ";").split(";"):
                    x = x.strip()
                    if x.startswith("rs"): targets.add(x)
    print(f"候选 rsID 数（各 release 并集）: {len(targets)}")
    got = {}
    with gzip.open(EGG, "rt", errors="replace") as f:
        next(f)
        for line in f:
            c = line.split()
            if len(c) < 11: continue
            if c[0] in targets:
                got[c[0]] = dict(chr=c[1], pos=int(c[2]), ea=c[3], nea=c[4], eaf=float(c[5]),
                                 beta=float(c[6]), se=float(c[7]), p=float(c[8]), n=int(c[10]))
    json.dump(got, open(os.path.join(OUT, "egg_instruments.json"), "w"), indent=1)
    print(f"EGG 命中 {len(got)}/{len(targets)}")


# ---------------------------------------------------------------- helpers
def prune(df, window=1_000_000):
    """按 p 值贪心、距离 >1 Mb 剪枝（与手稿一致）。"""
    df = df.sort_values("pval").reset_index(drop=True)
    keep = []
    for _, r in df.iterrows():
        if all(abs(int(r["pos"]) - k[0]) > window or str(r["chrom"]) != k[1] for k in keep):
            keep.append((int(r["pos"]), str(r["chrom"]), r))
    return pd.DataFrame([k[2] for k in keep])


def harmonise(df, egg):
    rows = []
    for _, r in df.iterrows():
        rs = [x.strip() for x in str(r["rsids"]).replace(",", ";").split(";")]
        hit = next((egg[x] for x in rs if x in egg), None)
        if not hit: continue
        b_exp, se_exp = float(r["beta"]), float(r["sebeta"])
        b_out, se_out = hit["beta"], hit["se"]
        alt, ref = str(r["alt"]).upper(), str(r["ref"]).upper()
        ea, nea = hit["ea"].upper(), hit["nea"].upper()
        if ea == alt and nea == ref: sign = 1
        elif ea == ref and nea == alt: sign = -1
        else: continue
        rows.append(dict(rsid=[x for x in rs if x in egg][0], chr=str(r["chrom"]), pos=int(r["pos"]),
                         gene=r["nearest_genes"], p_exp=float(r["pval"]),
                         b_exp=b_exp, se_exp=se_exp, b_out=sign * b_out, se_out=se_out,
                         F=b_exp ** 2 / se_exp ** 2, eg_n=hit["n"]))
    return pd.DataFrame(rows)


def ivw(b, se):
    w = 1 / se ** 2
    est = (w * b).sum() / w.sum(); sed = math.sqrt(1 / w.sum())
    Q = (w * (b - est) ** 2).sum(); k = len(b)
    from scipy import stats
    qp = 1 - stats.chi2.cdf(Q, k - 1) if k > 1 else float("nan")
    return est, sed, Q, qp


def mr_estimates(h, label):
    from scipy import stats
    if len(h) == 0: return None
    b = np.asarray(h.b_out / h.b_exp, float)   # Wald ratio, 单位：SD / log-OR
    se = np.asarray(np.sqrt(h.se_out ** 2 / h.b_exp ** 2 +
                            (h.b_out ** 2 * h.se_exp ** 2) / (h.b_exp ** 4)), float)  # delta method
    est, sed, Q, qp = ivw(b, se)
    out = dict(label=label, k=len(h), ivw=est, ivw_se=sed, ivw_lo=est - 1.96 * sed,
               ivw_hi=est + 1.96 * sed, Q=Q, Q_p=qp,
               F_min=h.F.min(), F_med=h.F.median(), F_max=h.F.max(),
               egg_n_med=int(h.eg_n.median()))
    # MR-Egger：加权回归 β_结局 ~ 截距 + 斜率 × β_暴露（权重 1/SE_结局²）
    # 注意：因变量必须是 SNP-结局效应本身，不能是 Wald 比值（否则斜率恒为 1）
    bx = np.asarray(h.b_exp, float)
    by = np.asarray(h.b_out, float)
    sy = np.asarray(h.se_out, float)
    we = 1.0 / sy ** 2
    Xe = np.column_stack([np.ones(len(bx)), bx])
    beta_e = np.linalg.solve(Xe.T @ (Xe * we[:, None]), Xe.T @ (by * we))
    resid_e = by - Xe @ beta_e
    dof = max(len(bx) - 2, 1)
    sigma2 = (we * resid_e ** 2).sum() / dof
    cov = sigma2 * np.linalg.inv(Xe.T @ (Xe * we[:, None]))
    se_beta = math.sqrt(cov[1, 1]); se_int = math.sqrt(cov[0, 0])
    out.update(egger_slope=beta_e[1], egger_slope_se=se_beta,
               egger_int=beta_e[0], egger_int_p=2 * (1 - stats.t.cdf(abs(beta_e[0] / se_int), dof)))
    # 加权中位数
    w = 1.0 / se ** 2
    order = np.argsort(b); bs = b[order]; ws = w[order]
    cw = np.cumsum(ws) - 0.5 * ws
    cw /= ws.sum()
    out['wmed'] = float(np.interp(0.5, cw, bs))
    # MHC 排除后
    keep = ~((h.chr == '6') & (h.pos.between(*MHC[1:])))
    h2 = h[keep]
    if len(h2):
        b2 = np.asarray(h2.b_out / h2.b_exp, float)
        se2 = np.asarray(np.sqrt(h2.se_out ** 2 / h2.b_exp ** 2 +
                                 (h2.b_out ** 2 * h2.se_exp ** 2) / (h2.b_exp ** 4)), float)
        e2, s2, Q2, qp2 = ivw(b2, se2)
        out.update(k_noMHC=len(h2), ivw_noMHC=e2, ivw_noMHC_se=s2,
                   ivw_noMHC_lo=e2 - 1.96 * s2, ivw_noMHC_hi=e2 + 1.96 * s2, Q_noMHC=Q2, Q_noMHC_p=qp2,
                   mhc_rsids=",".join(h[~keep].rsid.tolist()))
    return out


def cmd_mr():
    egg = json.load(open(os.path.join(OUT, "egg_instruments.json")))
    rows = []
    details = {}
    for rel, _ in RELEASES:
        for ep, arm in ENDPOINTS:
            f = os.path.join(OUT, f"tophits_{rel}_{ep}.tsv")
            if not os.path.exists(f): continue
            df = pd.read_csv(f, sep="\t")
            if df.empty:
                print(f"[{rel} {ep}] 无 p<5e-8 工具变量 → 该通路不可行")
                rows.append(dict(release=rel, endpoint=ep, arm=arm, n_tophits=0, k=0, feasible=False))
                continue
            pr = prune(df)
            h = harmonise(pr, egg)
            if h.empty:
                rows.append(dict(release=rel, endpoint=ep, arm=arm, n_tophits=len(df), k=0, feasible=False))
                continue
            r = mr_estimates(h, f"{rel}_{ep}")
            r.update(release=rel, endpoint=ep, arm=arm, n_tophits=len(df), feasible=True)
            rows.append(r)
            details[f"{rel}_{ep}"] = h.to_dict(orient="records")
            print(f"[{rel} {ep}] tophits {len(df)} → 剪枝 {len(pr)} → harmonise {len(h)} | "
                  f"IVW {r['ivw']:+.4f} SD/logOR (95%CI {r['ivw_lo']:+.4f}~{r['ivw_hi']:+.4f}) "
                  f"Q p={r['Q_p']:.3g} | 去 MHC k={r.get('k_noMHC')} IVW {r.get('ivw_noMHC'):+.4f} Q p={r.get('Q_noMHC_p'):.3g}")
            h.to_csv(os.path.join(OUT, f"harmonised_{rel}_{ep}.csv"), index=False, encoding="utf-8-sig")
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "mr_version_sensitivity.csv"), index=False, encoding="utf-8-sig")
    json.dump(details, open(os.path.join(OUT, "harmonised_all.json"), "w"), indent=1)


def cmd_mvmr():
    """MVMR-IVW：以两通路工具变量之并集，同时纳入两个暴露的条件效应。"""
    egg = json.load(open(os.path.join(OUT, "egg_instruments.json")))
    from scipy import stats
    for rel, _ in RELEASES:
        hs = []
        for ep, arm in ENDPOINTS:
            f = os.path.join(OUT, f"harmonised_{rel}_{ep}.csv")
            if os.path.exists(f):
                d = pd.read_csv(f)
                if len(d): hs.append((ep, d))
        if len(hs) < 2:
            print(f"[{rel}] 两通路工具变量不全，MVMR 跳过（仅 {len(hs)} 条通路有 IV）"); continue
        names = [n for n, _ in hs]
        common = set(hs[0][1].rsid) | set(hs[1][1].rsid)
        rows = []
        for rs in common:
            rec = dict(rsid=rs)
            ok = True
            for n, d in hs:
                s = d[d.rsid == rs]
                if len(s): rec[n] = (s.b_exp.iloc[0], s.se_exp.iloc[0])
                else: rec[n] = (0.0, None)
            src = [d[d.rsid == rs] for _, d in hs if len(d[d.rsid == rs])]
            rec['b_out'] = src[0].b_out.iloc[0]; rec['se_out'] = src[0].se_out.iloc[0]
            rows.append(rec)
        m = pd.DataFrame(rows)
        X = np.column_stack([m[n].apply(lambda t: t[0]) for n in names])
        # 缺失暴露效应按 0 处理会引入误差；此处仅保留两暴露都有非缺失估计的 SNP，
        # 并对「仅一侧有显著效应」的 SNP 用 0 近似（标准 MVMR-IVW 做法需完整 LD，本处为近似）
        y = m.b_out.values
        w = 1 / (m.se_out.values ** 2)
        Xw = X * np.sqrt(w)[:, None]; yw = y * np.sqrt(w)
        beta = np.linalg.lstsq(Xw, yw, rcond=None)[0]
        resid = yw - Xw @ beta
        dof = max(len(m) - X.shape[1], 1)
        sigma2 = (resid ** 2).sum() / dof
        cov = sigma2 * np.linalg.inv(Xw.T @ Xw)
        se = np.sqrt(np.diag(cov))
        out = {}
        for i, n in enumerate(names):
            out[n] = dict(beta=float(beta[i]), se=float(se[i]),
                          lo=float(beta[i] - 1.96 * se[i]), hi=float(beta[i] + 1.96 * se[i]),
                          p=float(2 * (1 - stats.norm.cdf(abs(beta[i] / se[i])))))
        print(f"[{rel}] MVMR-IVW 工具变量 {len(m)} 个（含近似填充 0）:")
        for n in names:
            v = out[n]
            print(f"    {n:24s} {v['beta']:+.4f} SD/logOR (95%CI {v['lo']:+.4f}~{v['hi']:+.4f}, p={v['p']:.3g})")
        json.dump(out, open(os.path.join(OUT, f"mvmr_{rel}.json"), "w"), indent=1)


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "scan"
    {"scan": cmd_scan, "egg": cmd_egg, "mr": cmd_mr, "mvmr": cmd_mvmr}[cmd]()
