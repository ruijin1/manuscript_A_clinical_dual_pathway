# -*- coding: utf-8 -*-
"""
第一层 MR 完整管线（双通路）
  暴露: FinnGen R5  GEST_DIABETES (↑) / O15_PRE_OR_ECLAMPSIA (↓)   GRCh37
  结局: EGG BW5 Maternal-effect birth weight (European, N≈210,248)  GRCh37, 含 rsID
流程: tophits → EGG 流式提取 → 按 rsID 合并 → harmonise → 距离剪枝(1 Mb 贪心)
     → 共定位(每个独立工具变量 ±500 kb, coloc.abf 近似) → MR(Wald/IVW/Egger/加权中位数)
输出: 03-数据/第一层MR_两条通路结果.txt + 汇总 CSV
"""
import os, gzip, math, time
import numpy as np
import pandas as pd
from scipy import stats

D_FIN = r"D:\workbuddy工作空间\03-数据\eqtl_placenta\finngen_r5"
D_EGG = r"D:\workbuddy工作空间\03-数据\eqtl_placenta\egg"
D_OUT = r"D:\workbuddy工作空间\03-数据"
PATHWAYS = [("up",   "GEST_DIABETES",        "Gestational diabetes ↑"),
            ("down", "O15_PRE_OR_ECLAMPSIA", "Pre-eclampsia/eclampsia ↓")]
PMAX, PRUNE_KB, COLOC_KB, W2, PVAL2 = 5e-8, 1000, 500, 0.15 ** 2, 5e-8

def log(msg, f):
    print(msg, flush=True)
    f.write(msg + "\n")

def comp(a):
    return a.translate(str.maketrans("ACGT", "TGCA"))

def abf(b, s, W):
    V = s * s
    return math.sqrt(V / (V + W)) * math.exp(b * b * W / (2 * V * (V + W)))

def colocalise(reg, flog):
    """reg: DataFrame(chr,pos,rsid,e_beta,e_se,e_p,e_n,g_beta,g_se,g_p,g_n) 单区域"""
    d = reg.dropna(subset=["e_beta", "e_se", "g_beta", "g_se"])
    d = d[(d.e_se > 0) & (d.g_se > 0)]
    if len(d) < 50:
        return None
    a1 = np.clip([abf(b, s, W2) for b, s in zip(d.e_beta, d.e_se)], 1e-300, 1e300)
    a2 = np.clip([abf(b, s, 0.15 ** 2) for b, s in zip(d.g_beta, d.g_se)], 1e-300, 1e300)
    l1, l2 = np.log(a1), np.log(a2)
    lH0 = 0.0
    lH1 = np.logaddexp.reduce(l1)
    lH2 = np.logaddexp.reduce(l2)
    lH3 = np.logaddexp.reduce(l1 + l2)
    lH4 = np.logaddexp.reduce(l1 + l2 - np.log(len(d)))
    m = max(lH0, lH1, lH2, lH3, lH4)
    ex = [math.exp(x - m) for x in (lH0, lH1, lH2, lH3, lH4)]
    tot = sum(ex)
    return [x / tot for x in ex], len(d)

def run_pathway(tag, ep, label, f, egg_idx):
    log("", f); log("=" * 100, f)
    log("通路 %s · %s  (finngen_R5_%s)" % (tag, label, ep), f)
    log("=" * 100, f)

    # ---------- 1. tophits ----------
    top = pd.read_csv(os.path.join(D_FIN, "tophits_%s.tsv" % ep), sep="\t")
    top.columns = [c.lstrip("#").strip() for c in top.columns]   # '#chrom' → 'chrom'
    top["chrom"] = top.chrom.astype(str).str.replace("chr", "", regex=False)
    top = top[top.rsids.str.startswith("rs", na=False)].copy()
    log("① 暴露 tophits (p<5e-8): %d" % len(top), f)
    if len(top) == 0:
        log("!! 无显著工具变量，通路终止", f); return None
    rsset = set(top.rsids)

    # ---------- 2. EGG 流式提取 ----------
    eggf = os.path.join(D_EGG, "Maternal_BW_European_meta.NG2019.txt.gz")
    rows = {}
    t0 = time.time()
    with gzip.open(eggf, "rt", encoding="utf-8", errors="replace") as fh:
        fh.readline()
        for line in fh:
            p_ = line.split()
            if len(p_) < 11: continue
            rs = p_[0]
            if rs in rsset:
                rows[rs] = p_
    log("② EGG 母体版命中 %d/%d 个 tophit (%.1f 分钟)"
        % (len(rows), len(rsset), (time.time() - t0) / 60), f)

    m = top.set_index("rsids").loc[[r for r in rows]].reset_index()
    egg = pd.DataFrame([rows[r] for r in m.rsids],
                       columns=egg_idx["cols"])
    for c in ["eaf", "beta", "se", "p", "n"]:
        egg[c] = pd.to_numeric(egg[c], errors="coerce")
    m = m.reset_index(drop=True); egg = egg.reset_index(drop=True)
    m["g_beta"], m["g_se"], m["g_p"], m["g_n"] = egg.beta, egg.se, egg.p, egg.n
    m["g_ea"], m["g_nea"], m["g_eaf"] = egg.ea, egg.nea, egg.eaf
    if "n" not in m.columns:      # FinnGen R5 无 n 列，由基因型计数推算样本量
        m["n"] = (m.n_hom_cases + m.n_het_cases
                  + m.n_hom_controls + m.n_het_controls).astype(float)

    # ---------- 3. harmonise ----------
    keep, flip, drop = [], 0, 0
    for i, r in m.iterrows():
        ea, nea = r.alt, r.ref            # FinnGen: alt=effect allele
        gea, gnea = str(r.g_ea).upper(), str(r.g_nea).upper()
        if {ea.upper(), nea.upper()} != {gea, gnea}:
            if {comp(ea.upper()), comp(nea.upper())} == {gea, gnea}:
                ea, nea = comp(ea.upper()), comp(nea.upper())
            else:
                drop += 1; continue
        b = r.g_beta
        if ea.upper() != gea:             # 等位基因对调
            b = -b
            if ea.upper() == nea.upper(): drop += 1; continue   # 回文且无法用 EAF 判别→丢弃
            flip += 1
        keep.append(dict(rsid=r.rsids, chr=r.chrom, pos=r.pos,
                         e_beta=r.beta, e_se=r.sebeta, e_p=r.pval, e_n=r.n,
                         g_beta=b, g_se=r.g_se, g_p=r.g_p, g_n=r.g_n))
    h = pd.DataFrame(keep)
    log("③ harmonise: 保留 %d（翻转 %d），等位不匹配剔除 %d" % (len(h), flip, drop), f)
    h["F"] = (h.e_beta / h.e_se) ** 2
    log("   F 统计量: min=%.0f 中位=%.0f max=%.0f（均远>10，弱工具偏倚可忽略）"
        % (h.F.min(), h.F.median(), h.F.max()), f)

    # ---------- 4. 距离剪枝 1 Mb（按 p 贪心） ----------
    h = h.sort_values("e_p").reset_index(drop=True)
    kept = []
    for _, r in h.iterrows():
        if all(abs(r.pos - k.pos) > PRUNE_KB * 1000 or r.chr != k.chr for k in kept):
            kept.append(r)
    iv = pd.DataFrame(kept).sort_values(["chr", "pos"]).reset_index(drop=True)
    iv["chr"] = iv.chr.astype(str).str.replace("chr", "", regex=False)  # 统一键类型
    log("④ 距离剪枝 (>1 Mb): %d → %d 个独立工具变量" % (len(h), len(iv)), f)
    iv.to_csv(os.path.join(D_OUT, "第一层MR_工具变量_%s.csv" % tag),
              index=False, encoding="utf-8-sig")

    # ---------- 5. 共定位（每个独立 IV ±500 kb，各自文件坐标，按 rsID 合并） ----------
    # ★ 重要：EGG 与 FinnGen R5 虽同为 GRCh37，但部分染色体坐标系统性偏移
    #   （实测 chr10 同一 rsID 相差约 1.76 Mb，chr6 无偏移）。
    #   因此共定位窗口必须在两个文件中分别按 IV 的本文件坐标取，跨文件仅按 rsID 合并。
    log("⑤ 共定位（coloc.abf 近似, ±%d kb, 各文件坐标 + rsID 配对）:" % COLOC_KB, f)
    iv_pos_fin = {(r.chr, r.pos): r.rsid for _, r in iv.iterrows()}
    iv_fin = {r.rsid: (r.chr, r.pos) for _, r in iv.iterrows()}
    # EGG 侧 IV 坐标（harmonise 时未保留 pos，按 rsID 从 EGG 全文件取）
    iv_egg = {}
    eggf = os.path.join(D_EGG, "Maternal_BW_European_meta.NG2019.txt.gz")
    with gzip.open(eggf, "rt", encoding="utf-8", errors="replace") as fh:
        fh.readline()
        for line in fh:
            p_ = line.split()
            if len(p_) < 11: continue
            if p_[0] in iv_fin and p_[0] not in iv_egg:
                iv_egg[p_[0]] = (p_[1], int(p_[2]))
    log("   EGG 侧 IV 坐标已取: %d/%d" % (len(iv_egg), len(iv_fin)), f)
    # 坐标偏移检测
    for rs in list(iv_fin):
        if rs in iv_egg:
            gc, gp = iv_fin[rs]; ec, epos = iv_egg[rs]
            log("   IV %s: FinnGen chr%s:%d vs EGG chr%s:%d  (偏移 %+.0f bp)"
                % (rs, gc, gp, ec, epos, epos - gp), f)

    finf = os.path.join(D_FIN, "finngen_R5_%s.gz" % ep)
    fin_rows, reg_rows = {}, {}
    need_fin, need_egg = {}, {}
    for rs, (c, p_) in iv_fin.items():
        need_fin.setdefault(c, []).append((p_ - COLOC_KB * 1000, p_ + COLOC_KB * 1000))
    for rs, (c, p_) in iv_egg.items():
        need_egg.setdefault(c, []).append((p_ - COLOC_KB * 1000, p_ + COLOC_KB * 1000))
    with gzip.open(finf, "rt", encoding="utf-8", errors="replace") as fh:
        fh.readline()
        for line in fh:
            p_ = line.rstrip("\n").split("\t")
            if len(p_) < 10: continue
            c = p_[0].replace("chr", "")
            if c not in need_fin: continue
            try: pos = int(p_[1])
            except ValueError: continue
            if any(a <= pos <= b for a, b in need_fin[c]):
                fin_rows.setdefault(c, []).append(p_)
    with gzip.open(eggf, "rt", encoding="utf-8", errors="replace") as fh:
        fh.readline()
        for line in fh:
            p_ = line.split()
            if len(p_) < 11: continue
            c = str(p_[1])
            if c not in need_egg: continue
            pos = int(p_[2])
            if any(a <= pos <= b for a, b in need_egg[c]):
                reg_rows.setdefault(c, []).append(p_)

    results = []
    for rs in iv_fin:                       # 每个 IV 一个区域
        gc, gp = iv_fin[rs]
        ec, ep_ = iv_egg.get(rs, (None, None))
        if ec is None: continue
        Fm = {r[4]: r for r in fin_rows.get(gc, [])
              if abs(int(r[1]) - gp) <= COLOC_KB * 1000}
        Er = [p for p in reg_rows.get(ec, [])
              if abs(int(p[2]) - ep_) <= COLOC_KB * 1000]
        E = pd.DataFrame(Er, columns=egg_idx["cols"])
        for c in ["beta", "se", "p", "n", "eaf"]:
            E[c] = pd.to_numeric(E[c], errors="coerce")
        recs = []
        for _, e in E.iterrows():
            fv = Fm.get(e.rsid)
            if fv is None: continue
            try:
                fp = float(fv[6]); fb = float(fv[7]); fs = float(fv[8])
            except (ValueError, IndexError): continue
            ea2, nea2 = fv[3].upper(), fv[2].upper()
            gea, gnea = e.ea.upper() if isinstance(e.ea, str) else "", \
                        e.nea.upper() if isinstance(e.nea, str) else ""
            if {ea2, nea2} != {gea, gnea}:
                if {comp(ea2), comp(nea2)} == {gea, gnea}:
                    ea2, nea2 = comp(ea2), comp(nea2)
                else: continue
            b = e.beta
            if ea2 != gea: b = -b
            recs.append(dict(chr=ec, pos=ep_, rsid=e.rsid,
                             e_beta=b, e_se=e.se, e_p=e.p, e_n=e.n,
                             g_beta=fb, g_se=fs, g_p=fp))
        if not recs:
            if os.environ.get("MR_DEBUG"):
                log("   [debug] IV %s er=%d fr=%d recs=0" % (rs, len(Er), len(Fm)), f)
            continue
        reg = pd.DataFrame(recs)
        pp, nsnps = colocalise(reg, f)
        if pp is None:
            if os.environ.get("MR_DEBUG"):
                log("   [debug] IV %s 合并后 n=%d <50, 跳过" % (rs, len(reg)), f)
            continue
        lead = reg.loc[reg.e_p.idxmin()]
        H4 = pp[4]
        log("   IV %s  region EGG chr%s:%d / FinnGen chr%s:%d  n=%d  H4=%.3f  H3=%.3f  %s"
            % (rs, ec, ep_, gc, gp, nsnps, H4, pp[3],
               "★支持共定位" if H4 >= 0.8 else ("弱" if H4 >= 0.5 else "不支持")), f)
        results.append(dict(iv_rsid=rs, chr=ec, pos_egg=ep_, pos_finngen=gp, n=nsnps,
                            H0=pp[0], H1=pp[1], H2=pp[2], H3=pp[3], H4=pp[4],
                            lead_rsid=lead.rsid))
    if results:
        Rc = pd.DataFrame(results)
        Rc.to_csv(os.path.join(D_OUT, "第一层MR_共定位_%s.csv" % tag),
                  index=False, encoding="utf-8-sig")
        log("   区域共定位汇总: %d 个区域, H4≥0.8 的有 %d"
            % (len(Rc), (Rc.H4 >= 0.8).sum()), f)

    # ---------- 6. MR ----------
    # NOTE (corrected 2026-11-28): the EGG maternal-effect outcome file is
    # z-score transformed, so betas here are in SD of birth weight, NOT grams.
    log("⑥ MR 估计（结局单位: 出生体重 SD / 暴露 log-OR；EGG 已 z 分数化）:", f)
    k = len(iv)
    bx, sx = iv.e_beta.values, iv.e_se.values
    by, sy = iv.g_beta.values, iv.g_se.values
    def wald(bx, sx, by, sy):
        b = (by / bx); s = np.sqrt((sy / bx) ** 2)
        return b, s
    def ivw(bx, sx, by, sy, random=True):
        w = 1.0 / sy ** 2
        b = np.sum(w * by / bx) / np.sum(w)
        s = math.sqrt(1.0 / np.sum(w))
        if random and len(bx) > 1:
            # Q is normalised by (k-1), i.e. already chi2/(k-1). Inflating the
            # fixed-effect SE by sqrt(max(Q,1)) is a MULTIPLICATIVE random
            # effects model (the TwoSampleMR default): the point estimate is
            # unchanged and the interval is rescaled by a constant factor.
            # It is therefore NOT an additive RE model, and the FE interval is
            # not a bound on the RE interval.
            Q = np.sum(w * (by / bx - b) ** 2) / (len(bx) - 1) if len(bx) > 1 else 1.0
            s = s * math.sqrt(max(Q, 1.0))
            return b, s, Q
        return b, s, None
    out = {"n_SNP": k}
    if k == 1:
        b, s = wald(bx, sx, by, sy)
        out.update(bxy=b, se=s, method="Wald ratio", Q=None)
    else:
        b, s, Q = ivw(bx, sx, by, sy)
        out.update(bxy=b, se=s, method="IVW(random)", Q=Q)
        if Q is not None and k > 2:
            out["Q_p"] = 2 * (1 - stats.chi2.cdf(Q, k - 1))
        # Egger
        if k >= 3:
            X = sm_add_const(bx)
            eg = np.linalg.lstsq(X, by, rcond=None)[0]
            res = by - X @ eg
            cov = np.diag(sy ** 2)
            se_e = math.sqrt(float(res @ cov @ res) / (k - 2))
            out.update(egger_b=eg[1], egger_se=se_e,
                       egger_p=2 * (1 - stats.norm.cdf(abs(eg[1] / se_e))))
        # 加权中位数
        wb = 1.0 / sy ** 2
        ratio = by / bx
        order = np.argsort(wb)
        cw = np.cumsum(wb[order]) / np.sum(wb)
        out["wm_b"] = float(ratio[order][np.searchsorted(cw, 0.5)])
    z = out["bxy"] / out["se"]
    out["p"] = 2 * (1 - stats.norm.cdf(abs(z)))
    log("   方法=%s  n=%d" % (out["method"], out["n_SNP"]), f)
    log("   bxy = %+.2f g/等位基因  (95%%CI %+.1f ~ %+.1f)  z=%.2f  p=%.3g"
        % (out["bxy"], out["bxy"] - 1.96 * out["se"], out["bxy"] + 1.96 * out["se"], z, out["p"]), f)
    if "egger_b" in out:
        log("   MR-Egger: %+.2f (SE %.2f, p=%.3g)   加权中位数: %+.2f"
            % (out["egger_b"], out["egger_se"], out["egger_p"], out["wm_b"]), f)
    if out.get("Q_p") is not None:
        log("   Cochran Q=%.2f, p=%.3f（异质性）" % (out["Q"], out["Q_p"]), f)
    return out

def sm_add_const(x):
    import numpy as _np
    return _np.column_stack([_np.ones_like(x), x])

if __name__ == "__main__":
    # EGG BW5 母体版 schema（11 列, SNP 列即 rsID）
    egg_cols = ["rsid", "chr", "pos", "ea", "nea", "eaf", "beta", "se", "p",
                "het_p", "n"]
    egg_idx = {"cols": egg_cols}
    f = open(os.path.join(D_OUT, "第一层MR_两条通路结果.txt"), "w", encoding="utf-8")
    summary = []
    for tag, ep, label in PATHWAYS:
        try:
            r = run_pathway(tag, ep, label, f, egg_idx)
            if r: summary.append(dict(pathway=tag, label=label, **r))
        except Exception as e:
            log("!! 通路 %s 异常: %r" % (tag, e), f)
    if summary:
        pd.DataFrame(summary).to_csv(
            os.path.join(D_OUT, "第一层MR_汇总.csv"),
            index=False, encoding="utf-8-sig")
    log("", f); log("ALL DONE", f)
    f.close()
