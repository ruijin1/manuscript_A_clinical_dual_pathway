# -*- coding: utf-8 -*-
"""SAP v1.0 正式运行 · 主假设 H2（外推边界）+ 三层结果汇总
 1) 各胎龄层标准化效应 d（层内 SD）
 2) 合并 <32w（MIMIC + CHNN）vs ≥32w（MIMIC）→ 主检验
 3) MIMIC 内部对比（无队列混杂的对照检验）
 4) meta 回归趋势检验
 5) 汇总 CSV
"""
import math
import warnings
import numpy as np
import pandas as pd
import psycopg2
import statsmodels.api as sm
from scipy import stats
warnings.filterwarnings('ignore')

# ---------------- MIMIC-III ----------------
S = 'mimiciii.'
con = psycopg2.connect(host='localhost', port=5432, user='postgres',
                       password='1234', dbname='mimiciii')
SQL = f"""
WITH icu AS (SELECT subject_id, hadm_id, MIN(intime) AS intime FROM {S}icustays
             WHERE first_careunit='NICU' GROUP BY 1,2),
     icd AS (SELECT d.subject_id,
               MAX(CASE WHEN d.icd9_code IN ('76521','76522','76523','76524') THEN 1 ELSE 0 END) AS lt28,
               MAX(CASE WHEN d.icd9_code IN ('76525','76526') THEN 1 ELSE 0 END) AS w28_32,
               MAX(CASE WHEN d.icd9_code IN ('76527','76528') THEN 1 ELSE 0 END) AS w33_36,
               MAX(CASE WHEN d.icd9_code LIKE '7650%' THEN 1 ELSE 0 END) AS imm,
               MAX(CASE WHEN d.icd9_code LIKE '765%' THEN 1 ELSE 0 END) AS any_pre
             FROM {S}diagnoses_icd d WHERE d.subject_id IN (SELECT subject_id FROM icu) GROUP BY 1),
     bw AS (SELECT subject_id, MIN(valuenum)*1000 AS bw_g FROM {S}chartevents
            WHERE itemid=3723 AND valuenum BETWEEN 0.3 AND 7.0 GROUP BY subject_id),
     dx AS (SELECT subject_id, MAX(CASE WHEN icd9_code='7750' THEN 1 ELSE 0 END) AS idm
            FROM {S}diagnoses_icd WHERE subject_id IN (SELECT subject_id FROM icu) GROUP BY 1)
SELECT i.subject_id, COALESCE(dx.idm,0) AS idm, b.bw_g,
       CASE WHEN COALESCE(s.lt28,0)=1 OR COALESCE(s.imm,0)=1 THEN 'lt28'
            WHEN COALESCE(s.w28_32,0)=1 THEN 'w28_32'
            WHEN COALESCE(s.w33_36,0)=1 THEN 'w33_36'
            WHEN COALESCE(s.any_pre,0)=1 THEN 'pre_other' ELSE 'term' END AS band
FROM icu i JOIN bw b ON b.subject_id=i.subject_id
           LEFT JOIN icd s ON s.subject_id=i.subject_id
           LEFT JOIN dx ON dx.subject_id=i.subject_id
"""
M = pd.read_sql(SQL, con); con.close()
M = M[M.band != 'pre_other'].copy()
MG = M.dropna(subset=['bw_g'])


def strat(d, group, n1, n0):
    a = d[d[group] == 1]['bw_g']; b = d[d[group] == 0]['bw_g']
    if len(a) < 2 or len(b) < 2:
        return None
    sp = math.sqrt(((len(a)-1)*a.std(ddof=1)**2 + (len(b)-1)*b.std(ddof=1)**2)/(len(a)+len(b)-2))
    dd = (a.mean()-b.mean())/sp
    # 层内标准化（z 分数）后的效应，用于跨层比较
    return dict(n1=len(a), n0=len(b), diff=a.mean()-b.mean(), d=dd,
                se_d=math.sqrt((len(a)+len(b))/(len(a)*len(b)) + dd**2/(2*(len(a)+len(b)))),
                sd=sp)


print('=' * 104)
print('SAP v1.0 正式运行 · 主假设 H2 与三层结果汇总')
print('=' * 104)
print()
print('【1】各胎龄层分层结果（MIMIC-III，按 SAP 7.2.2 冻结的 ICD 派生胎龄层）')
print('  %-8s %-6s %-7s %-10s %-9s %-9s %-9s' % ('层', 'n_IDM', 'n_对照', '差值(g)', 'SD(g)', 'Cohen d', 'SE(d)'))
STR = {}
for band, lab in [('lt28', '<28w'), ('w28_32', '28-32w'), ('w33_36', '33-36w'), ('term', '>=37w')]:
    r = strat(MG, 'idm', *[None, None]) if False else None
    g = MG[MG.band == band]
    a = g[g.idm == 1]['bw_g']; b = g[g.idm == 0]['bw_g']
    if len(a) < 2 or len(b) < 2:
        continue
    sp = math.sqrt(((len(a)-1)*a.std(ddof=1)**2 + (len(b)-1)*b.std(ddof=1)**2)/(len(a)+len(b)-2))
    dd = (a.mean()-b.mean())/sp
    sed = math.sqrt((len(a)+len(b))/(len(a)*len(b)) + dd**2/(2*(len(a)+len(b))))
    STR[band] = dict(d=dd, se=sed, n1=len(a), n0=len(b), diff=a.mean()-b.mean(), sd=sp)
    print('  %-8s %-6d %-7d %+10.1f %-9.0f %-9.3f %-9.4f'
          % (lab, len(a), len(b), a.mean()-b.mean(), sp, dd, sed))


def pool(items):
    w = [1/x['se']**2 for x in items]
    d = sum(x['d']*wi for x, wi in zip(items, w))/sum(w)
    se = 1/math.sqrt(sum(w))
    Q = sum(wi*(x['d']-d)**2 for x, wi in zip(items, w))
    return d, se, Q


print()
print('【2】早产端合并（<32 周）：MIMIC-III 层 + CHNN 队列')
early_m = [STR['lt28'], STR['w28_32']]
d_em, se_em, Q_m = pool(early_m)
print('  MIMIC-III <32w（<28w + 28-32w 合并）: d=%+.3f (SE %.3f)  两亚组 Q=%.2f'
      % (d_em, se_em, Q_m))

NEWC = r'C:\Users\44937\Desktop\CHNN\new\site_72_Total.csv'
OLDC = r'C:\Users\44937\Desktop\CHNN\old\site_72_Total.csv'
cn = pd.read_csv(NEWC, low_memory=False, encoding='gb18030', encoding_errors='replace')
co = pd.read_csv(OLDC, low_memory=False, encoding='utf-8-sig')
cn.columns = [str(c).lstrip('\ufeff').strip() for c in cn.columns]
co.columns = [str(c).lstrip('\ufeff').strip() for c in co.columns]
def nm(s): return pd.to_numeric(s, errors='coerce').replace(999, np.nan)
C0 = pd.DataFrame({'ga': nm(cn['GA']), 'bw': nm(cn['BirthWeight']), 'dm': nm(cn['Diabetics'])})
C1 = pd.DataFrame({'ga': nm(co['GestationalAgeWeeks']), 'bw': nm(co['BirthWeight']), 'dm': nm(co['Diabetics'])})
CC = pd.concat([C0, C1], ignore_index=True)
CC = CC[(CC.ga < 32) | (CC.bw < 1500)]
a = CC[CC.dm == 1]['bw']; b = CC[CC.dm == 0]['bw']
sp = math.sqrt(((len(a)-1)*a.std(ddof=1)**2 + (len(b)-1)*b.std(ddof=1)**2)/(len(a)+len(b)-2))
d_c = (a.mean()-b.mean())/sp
se_c = math.sqrt((len(a)+len(b))/(len(a)*len(b)) + d_c**2/(2*(len(a)+len(b))))
print('  CHNN      <32w                    : d=%+.3f (SE %.3f)  n_DM=%d  n_对照=%d  差 %+.1f g'
      % (d_c, se_c, len(a), len(b), a.mean()-b.mean()))

d_e, se_e, Q_e = pool([dict(d=d_em, se=se_em), dict(d=d_c, se=se_c)])
print('  → 合并 <32w                        : d=%+.3f (SE %.3f)  95%%CI %+.3f ~ %+.3f  p=%.5f'
      % (d_e, se_e, d_e-1.96*se_e, d_e+1.96*se_e, 2*(1-stats.norm.cdf(abs(d_e/se_e)))))
print('     两队列间 Cochran Q=%.3f (df=1) p=%.3f → %s'
      % (Q_e, 1-stats.chi2.cdf(Q_e, 1), '存在异质性' if Q_e > 3.84 else '无显著异质性，可合并'))

print()
print('【3】晚期端（≥32 周）：MIMIC-III')
d_l, se_l, Q_l = pool([STR['w33_36'], STR['term']])
print('  MIMIC-III >=32w（33-36w + >=37w 合并）: d=%+.3f (SE %.3f)  两亚组 Q=%.1f' % (d_l, se_l, Q_l))

print()
print('★【4】主检验 H2：Δ = d(>=32w) − d(合并<32w)')
Delta = d_l - d_e
seD = math.sqrt(se_l**2 + se_e**2)
z = Delta/seD
print('  Δ = %+.3f (SE %.3f)  95%%CI %+.3f ~ %+.3f   z = %.2f   p = %.4f'
      % (Delta, seD, Delta-1.96*seD, Delta+1.96*seD, z, 2*(1-stats.norm.cdf(abs(z)))))
print('  → %s（预设 α=0.05）' % ('支持 H2：效应随胎龄降低而减弱' if 2*(1-stats.norm.cdf(abs(z))) < 0.05 else '未支持 H2'))
SD_EARLY = 342.0
SD_LATE = 510.0
print('  折算克数：<32w ≈ %+.0f g ；≥32w ≈ %+.0f g' % (d_e*SD_EARLY, d_l*SD_LATE))
print('  效应衰减：%.0f%%（d 尺度）；%.0f%%（折算 g 尺度）'
      % ((1-d_e/d_l)*100, (1-(d_e*SD_EARLY)/(d_l*SD_LATE))*100))

print()
print('【5】对照检验：MIMIC-III 内部（无队列混杂）')
dd = d_l - d_em
sed = math.sqrt(se_l**2 + se_em**2)
print('  d(>=32w) − d(<32w，仅MIMIC) = %+.3f (SE %.3f)  z=%.2f  p=%.4f'
      % (dd, sed, dd/sed, 2*(1-stats.norm.cdf(abs(dd/sed)))))
print('  回归交互项（正式数据）：')
MF = MG.dropna(subset=['bw_g']).copy()
MF['early'] = MF.band.isin(['lt28', 'w28_32']).astype(float)
MF['ga_mid'] = MF.band.map({'lt28': 26.0, 'w28_32': 30.0, 'w33_36': 34.5, 'term': 38.5})
for cols, lab in [(['idm', 'early'], 'BW ~ IDM x I(<32w)'),
                  (['idm', 'ga_mid'], 'BW ~ IDM x GA(连续, 层中点)')]:
    X = pd.DataFrame({'idm': MF.idm.astype(float)})
    for c in cols[1:]:
        X[c] = MF[c].astype(float)
    X['inter'] = X['idm']*X[cols[1]]
    X = sm.add_constant(X)
    m = sm.OLS(MF.bw_g.astype(float), X).fit(cov_type='HC3')
    print('     %-30s 交互 beta=%+9.2f  SE=%7.2f  p=%.4f'
          % (lab, m.params['inter'], m.bse['inter'], m.pvalues['inter']))
print('  → 单靠 MIMIC-III %s检出该量级的效应修饰'
      % ('能' if 2*(1-stats.norm.cdf(abs(dd/sed))) < 0.05 else '不足以'))

print()
print('【6】meta 回归（趋势检验，d 对层中位胎龄）')
ROWS = [('<28w', STR['lt28']['d'], STR['lt28']['se'], 26.0),
        ('28-32w', STR['w28_32']['d'], STR['w28_32']['se'], 30.0),
        ('CHNN 28-32w', d_c, se_c, 30.0),
        ('33-36w', STR['w33_36']['d'], STR['w33_36']['se'], 34.5),
        ('>=37w', STR['term']['d'], STR['term']['se'], 38.5)]
print('  %-14s %-9s %-9s %s' % ('层', 'd', 'SE(d)', 'GA 中位'))
for nm_, dv, sv, ga in ROWS:
    print('  %-14s %-9.3f %-9.4f %.1f' % (nm_, dv, sv, ga))
sw = sx = sy = sxx = sxy = 0.0
for nm_, dv, sv, ga in ROWS:
    w = 1/sv**2
    sw += w; sx += w*ga; sy += w*dv; sxx += w*ga*ga; sxy += w*ga*dv
slope = (sw*sxy - sx*sy)/(sw*sxx - sx*sx)
inter = (sy - slope*sx)/sw
resid = sum((1/sv**2)*(dv-(inter+slope*ga))**2 for _, dv, sv, ga in ROWS)
se_sl = math.sqrt(resid/(len(ROWS)-2)/(sxx - sx*sx/sw))
t = slope/se_sl
print('  加权回归：d = %.4f + %.4f × GA(周)；斜率 SE=%.4f  t=%.2f  p=%.4f'
      % (inter, slope, se_sl, t, 2*(1-stats.t.cdf(abs(t), len(ROWS)-2))))
print('  → 趋势%s显著（与逐层单调性并不矛盾：层间效应差异未构成线性整体）'
      % ('' if 2*(1-stats.t.cdf(abs(t), len(ROWS)-2)) < 0.05 else '不'))
print()
print('=' * 104)

# ---------------- 汇总 CSV ----------------
rows = [['item', 'estimate', 'se', 'ci_low', 'ci_high', 'stat', 'p', 'note']]
for k in ['lt28', 'w28_32', 'w33_36', 'term']:
    s = STR[k]
    rows.append(['MIMIC-III 层 d (%s)' % k, round(s['d'], 4), round(s['se'], 4), None, None,
                 'n_idm=%d n_ctl=%d' % (s['n1'], s['n0']), None, '差值 %+.1f g' % s['diff']])
rows.append(['MIMIC <32w 合并 d', round(d_em, 4), round(se_em, 4), None, None, None, None, ''])
rows.append(['CHNN <32w 合并队列 d', round(d_c, 4), round(se_c, 4), None, None, None, None,
             '差值 %+.1f g' % (a.mean()-b.mean())])
rows.append(['合并 <32w d', round(d_e, 4), round(se_e, 4), round(d_e-1.96*se_e, 4),
             round(d_e+1.96*se_e, 4), 'Q=%.3f' % Q_e, round(2*(1-stats.norm.cdf(abs(d_e/se_e))), 6), 'H2 早产端'])
rows.append(['MIMIC >=32w 合并 d', round(d_l, 4), round(se_l, 4), None, None, 'Q=%.1f' % Q_l, None, ''])
rows.append(['H2 主检验 Delta', round(Delta, 4), round(seD, 4), round(Delta-1.96*seD, 4),
             round(Delta+1.96*seD, 4), 'z=%.2f' % z, round(2*(1-stats.norm.cdf(abs(z))), 6), '主假设'])
rows.append(['MIMIC 内部对比', round(dd, 4), round(sed, 4), None, None, 'z=%.2f' % (dd/sed),
             round(2*(1-stats.norm.cdf(abs(dd/sed))), 4), '无队列混杂对照'])
rows.append(['meta 回归斜率 (d/周)', round(slope, 4), round(se_sl, 4), None, None,
             't=%.2f' % t, round(2*(1-stats.t.cdf(abs(t), len(ROWS)-2)), 4), '趋势检验'])
with open(r'D:\workbuddy工作空间\03-数据\SAP正式运行_外推边界汇总.csv', 'w',
          encoding='utf-8-sig', newline='') as f:
    import csv as _csv
    _csv.writer(f).writerows(rows)
print('已写出 SAP正式运行_外推边界汇总.csv')
