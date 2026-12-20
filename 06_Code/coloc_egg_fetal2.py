# -*- coding: utf-8 -*-
"""
EGG 胎儿基因型结局 × 胎盘 eQTL 区域共定位（coloc.abf 近似）
用法: python coloc_egg_fetal2.py <EGG文件.gz> <结局标签> [quant|cc]

自动适配 EGG 两套 schema：
  A) Fetal_GA/*  : Chr Pos Rsid Effect_allele Non_effect_allele Effect StdErr P HetPVal [N | N_case N_control] SNP
  B) BW5/*       : SNP chr pos ea nea eaf beta se p het_p n rsid
两侧按 rsID 合并（避开 build 差异）；空格分隔。
"""
import sys, os, gzip, math
import numpy as np
import pandas as pd

OUT = r'D:\workbuddy工作空间\03-数据\eqtl_placenta'
EQTL_LOCAL = os.path.join(OUT, 'cis_raw_all.tsv')
GENES = {'CTSG': 'ENSG00000100448', 'MMP1': 'ENSG00000196611',
         'MMP2': 'ENSG00000087245', 'PTGES': 'ENSG00000148344',
         'TIMP3': 'ENSG00000100234'}

EGG_FILE = sys.argv[1]
LABEL = sys.argv[2]
TRAIT = sys.argv[3] if len(sys.argv) > 3 else 'cc'
W2 = 0.15 ** 2 if TRAIT == 'quant' else 0.20 ** 2

def comp(a):
    return a.translate(str.maketrans('ACGT', 'TGCA'))

# ---------------- 暴露侧 ----------------
d = pd.read_csv(EQTL_LOCAL, sep='\t', low_memory=False)
d.columns = [c.lstrip('\ufeff').strip('"').strip() for c in d.columns]
for c in ['position', 'pvalue', 'beta', 'se', 'maf']:
    d[c] = pd.to_numeric(d[c], errors='coerce')
d['rsid'] = (d['rsid'].astype(str).str.replace('\r', '', regex=False)
             .str.replace('"', '', regex=False).str.strip())
d = d[(d['type'] == 'SNP') & (d['maf'].between(0.01, 0.99)) & (d['rsid'].str.startswith('rs'))].copy()
want = set(d['rsid'])
print('eQTL 侧: %d 个 SNP, %d 个唯一 rsID' % (len(d), len(want)))

# ---------------- 结局侧：流式扫描 ----------------
print('流式扫描 %s ...' % os.path.basename(EGG_FILE))
with gzip.open(EGG_FILE, 'rt', encoding='utf-8', errors='replace') as f:
    hdr = f.readline().split()
    idx = {c.strip(): i for i, c in enumerate(hdr)}

    def pick(*names):
        for nm in names:
            for k, v in idx.items():
                if k.lower() == nm.lower():
                    return v
        return None

    i_rs = pick('Rsid', 'rsid')
    i_ea = pick('Effect_allele', 'ea')
    i_nea = pick('Non_effect_allele', 'nea')
    i_b = pick('Effect', 'beta')
    i_s = pick('StdErr', 'se')
    i_p = pick('P', 'p')
    i_n = pick('N', 'n')
    i_nc = pick('N_case'); i_nk = pick('N_control')
    if i_rs is None or i_ea is None:
        print('!! 无法识别表头:', hdr); sys.exit(1)
    print('  列映射: rsid=%s ea=%s nea=%s beta=%s se=%s p=%s n=%s (case=%s ctrl=%s)'
          % (i_rs, i_ea, i_nea, i_b, i_s, i_p, i_n, i_nc, i_nk))
    rows = []
    n_total = 0
    for line in f:
        n_total += 1
        q = line.split()
        if len(q) <= max(i_ea, i_b, i_s, i_p):
            continue
        if q[i_rs] not in want:
            continue
        try:
            nn = None
            if i_n is not None and len(q) > i_n:
                nn = float(q[i_n])
            elif i_nc is not None and i_nk is not None and len(q) > max(i_nc, i_nk):
                nn = float(q[i_nc]) + float(q[i_nk])
            rows.append((q[i_rs], q[i_ea].upper(), q[i_nea].upper(),
                         float(q[i_b]), float(q[i_s]), float(q[i_p]), nn))
        except (ValueError, IndexError):
            continue
print('扫描 %d 行，命中 %d 行' % (n_total, len(rows)))
if not rows:
    print('!! 无重叠'); sys.exit(0)

o = pd.DataFrame(rows, columns=['rsid', 'g_ea', 'g_nea', 'g_beta', 'g_se', 'g_p', 'g_n'])
o = o.sort_values('g_p').drop_duplicates('rsid')

# ---------------- 合并 + harmonise + coloc ----------------
def abf(b, s, W):
    z = b / s
    r = W / (W + s ** 2)
    return math.sqrt(max(1e-12, 1 - r)) * math.exp(min(700, r * z ** 2 / 2))

p1, p2, p12 = 1e-4, 1e-4, 1e-5
print()
print('=' * 108)
print('EGG 结局: %s（%s）   胎盘 eQTL: Peng_2018 QTD000394' % (LABEL, TRAIT))
print('=' * 108)
res = []
for g, ensg in GENES.items():
    e = d[d['molecular_trait_object_id'] == ensg][['rsid', 'position', 'ref', 'alt', 'maf',
                                                   'beta', 'se', 'pvalue']]
    m = e.merge(o, on='rsid', how='inner')
    if len(m) < 50:
        print('\n[%s] 重叠仅 %d 个 SNP，跳过' % (g, len(m))); continue
    keep = []
    for _, r in m.iterrows():
        ea, nea = r['alt'].upper(), r['ref'].upper()
        gea, gnea = r['g_ea'], r['g_nea']
        if ea == gea and nea == gnea:
            flip = False
        elif ea == gnea and nea == gea:
            flip = True
        elif ea == comp(gea) and nea == comp(gnea):
            flip = False
        elif ea == comp(gnea) and nea == comp(gea):
            flip = True
        else:
            continue
        keep.append(dict(rsid=r['rsid'], pos=r['position'], maf=r['maf'],
                         e_beta=r['beta'], e_se=r['se'], e_p=r['pvalue'],
                         g_beta=(-r['g_beta'] if flip else r['g_beta']),
                         g_se=r['g_se'], g_p=r['g_p'], g_n=r['g_n'], flip=flip))
    mm = pd.DataFrame(keep)
    if len(mm) < 50:
        print('\n[%s] 等位基因对齐后仅 %d 个 SNP，跳过' % (g, len(mm))); continue
    min_e, min_g = mm['e_p'].min(), mm['g_p'].min()
    n5, n1e5 = int((mm['g_p'] < 5e-8).sum()), int((mm['g_p'] < 1e-5).sum())
    print('\n[%s] 配对 SNP %d  |  区域最小 p: eQTL=%.3e  GWAS=%.3e  |  GWAS p<5e-8: %d, p<1e-5: %d, p<1e-3: %d'
          % (g, len(mm), min_e, min_g, n5, n1e5, int((mm['g_p'] < 1e-3).sum())))

    a1 = np.clip(np.array([abf(b, s, 0.15**2) for b, s in zip(mm['e_beta'], mm['e_se'])]), 1e-300, 1e300)
    a2 = np.clip(np.array([abf(b, s, W2) for b, s in zip(mm['g_beta'], mm['g_se'])]), 1e-300, 1e300)
    lH4 = float((a1 * a2).sum()); lH3 = float(a1.sum() * a2.sum() - lH4)
    pri = np.array([(1-p1)*(1-p2), p1*(1-p2), (1-p1)*p2, p1*p2, p12])
    post = pri * np.array([1.0, float(a1.sum()), float(a2.sum()), lH3, lH4]); post /= post.sum()
    print('  coloc.abf  H0=%.3f H1=%.3f H2=%.3f H3=%.3f H4=%.3f' % tuple(post))
    tg = mm.loc[mm['g_p'].idxmin()]; te = mm.loc[mm['e_p'].idxmin()]
    print('  GWAS 最强: %s p=%.3e（该 SNP eQTL p=%.3e）' % (tg['rsid'], tg['g_p'], tg['e_p']))
    print('  eQTL 最强: %s p=%.3e（该 SNP GWAS p=%.3e）' % (te['rsid'], te['e_p'], te['g_p']))
    mm.to_csv(os.path.join(OUT, 'egg_coloc_region_%s_%s.csv' % (g, LABEL)), index=False, encoding='utf-8-sig')
    res.append(dict(gene=g, outcome=LABEL, n_snp=len(mm), min_p_eqtl=min_e, min_p_gwas=min_g,
                    n_gws=n5, n_p1e5=n1e5, H0=post[0], H1=post[1], H2=post[2], H3=post[3], H4=post[4]))

r = pd.DataFrame(res)
sf = os.path.join(OUT, 'egg_coloc_summary.csv')
if os.path.exists(sf):
    old = pd.read_csv(sf)
    old = old[old['outcome'] != LABEL]
    r = pd.concat([old, r], ignore_index=True)
r.to_csv(sf, index=False, encoding='utf-8-sig')
print()
print(r.round(4).to_string(index=False))
print()
print('已更新 egg_coloc_summary.csv')
