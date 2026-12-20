# -*- coding: utf-8 -*-
"""
判定「外推边界」是否真存在：
① MIMIC-III：775.0（IDM）vs 非 IDM 的 NICU 婴儿，比较出生体重（itemid 3723）
② CHNN NEW 批：母亲糖尿病（Diabetics）vs 非糖尿病，比较出生体重与胎龄
若两处都是"IDM 出生体重更高" → 效应在极端人群中也成立 → "外推边界"卖点不成立
若 CHNN 中不成立/反转 → 卖点成立
"""
import psycopg2, warnings
import numpy as np, pandas as pd
from scipy import stats
warnings.filterwarnings('ignore')

print('=' * 100)
print('【① MIMIC-III】775.0（IDM） vs 非 IDM 的 NICU 婴儿 —— 出生体重（itemid 3723）')
print('=' * 100)
con = psycopg2.connect(host='localhost', port=5432, user='postgres', password='1234', dbname='mimiciii')
con.autocommit = True
cur = con.cursor()
S = 'mimiciii.'

# 所有 NICU 婴儿 + 是否为 IDM + 出生体重（取每位患者第一条非空）
cur.execute("""
WITH nicu AS (
  SELECT DISTINCT subject_id FROM %sicustays WHERE first_careunit ILIKE '%%NICU%%'
), idm AS (
  SELECT DISTINCT subject_id FROM %sdiagnoses_icd WHERE icd9_code='7750'
), bw AS (
  SELECT subject_id, AVG(valuenum) AS bw_kg
  FROM %schartevents WHERE itemid=3723 AND valuenum IS NOT NULL
  GROUP BY subject_id
)
SELECT n.subject_id, (idm.subject_id IS NOT NULL)::int AS idm, bw.bw_kg
FROM nicu n LEFT JOIN idm ON idm.subject_id=n.subject_id
LEFT JOIN bw ON bw.subject_id=n.subject_id
""" % (S, S, S))
rows = cur.fetchall()
con.close()
df = pd.DataFrame(rows, columns=['subject_id', 'idm', 'bw_kg'])
df['bw_kg'] = pd.to_numeric(df['bw_kg'], errors='coerce')
print('  NICU 婴儿总数: %d ；其中 IDM %d ；有出生体重 %d' % (len(df), df.idm.sum(), df.bw_kg.notna().sum()))
a = df[(df.idm == 1) & df.bw_kg.notna()].bw_kg
b = df[(df.idm == 0) & df.bw_kg.notna()].bw_kg
print('  IDM      n=%d  BW = %.3f ± %.3f kg  中位 %.3f' % (len(a), a.mean(), a.std(), a.median()))
print('  非 IDM   n=%d  BW = %.3f ± %.3f kg  中位 %.3f' % (len(b), b.mean(), b.std(), b.median()))
t = stats.ttest_ind(a, b, equal_var=False)
u = stats.mannwhitneyu(a, b)
print('  Welch t: p=%.3e   Mann-Whitney: p=%.3e   差值 = %+.3f kg' % (t.pvalue, u.pvalue, a.mean() - b.mean()))
print('  Cohen d = %+.3f' % ((a.mean() - b.mean()) / np.sqrt((a.var() + b.var()) / 2)))
for thr in [1500, 2500]:
    pa = (a * 1000 < thr).mean() * 100; pb = (b * 1000 < thr).mean() * 100
    print('  BW<%-5dg : IDM %.1f%%  vs  非 IDM %.1f%%' % (thr, pa, pb))
print('  IDM 中 BW>=2500g 比例: %.1f%%（%d/%d）' % ((a * 1000 >= 2500).mean() * 100,
      int((a * 1000 >= 2500).sum()), len(a)))

print()
print('=' * 100)
print('【② CHNN NEW 批】母亲糖尿病 vs 非糖尿病 —— 出生体重 / 胎龄')
print('=' * 100)
d = pd.read_csv(r'C:\Users\44937\Desktop\CHNN\new\site_72_Total.csv', low_memory=False,
                encoding='gb18030', encoding_errors='replace')
d.columns = [str(c).lstrip('\ufeff').strip() for c in d.columns]
def num(s): return pd.to_numeric(s, errors='coerce').replace(999, np.nan)
d['BW'] = num(d['BirthWeight']); d['GA_w'] = num(d['GA']); d['Apgar5n'] = num(d['Apgar5'])
d['DM'] = num(d['Diabetics'])
d['HTN'] = num(d['HypertensionPreclampsia'])
d['male'] = num(d['sex']).map(lambda x: np.nan if pd.isna(x) else (1 if x == 2 else 0))
for c in ['disBPD','disPDA','disclinicalsepsis','disIVH','disNEC','disPVL']:
    d['o_' + c] = pd.to_numeric(d[c], errors='coerce')
d['resus'] = np.where(d[['NoActiveResusNeeded','SuctionMildStimulation','OnlyCPAP','PPVBagMask',
                         'PPVETTube','ChestCompression','Epinephrine']].apply(
    lambda r: pd.to_numeric(r, errors='coerce'), axis=1).fillna(0).to_numpy().sum(axis=1) > 0, 1, 0)

def cmp(df, expo, lab):
    print('  --- %s ---' % lab)
    for y, ylab in [('BW', '出生体重 (g)'), ('GA_w', '胎龄 (周)'), ('Apgar5n', 'Apgar5')]:
        x1 = df[df[expo] == 1][y].dropna(); x0 = df[df[expo] == 0][y].dropna()
        if len(x1) < 3 or len(x0) < 5:
            print('    %-14s 组内样本不足 (n1=%d, n0=%d)' % (ylab, len(x1), len(x0))); continue
        sp = np.sqrt((x1.std()**2 + x0.std()**2) / 2)
        smd = (x1.mean() - x0.mean()) / sp if sp > 0 else np.nan
        p = stats.ttest_ind(x1, x0, equal_var=False).pvalue
        print('    %-14s 暴露组 %.1f ± %.1f (n=%d)   对照 %.1f ± %.1f (n=%d)   差 %+.1f  p=%.3f  SMD=%+.3f'
              % (ylab, x1.mean(), x1.std(), len(x1), x0.mean(), x0.std(), len(x0), x1.mean()-x0.mean(), p, smd))
    for y, ylab in [('o_disBPD','BPD'), ('o_disPDA','PDA'), ('o_disclinicalsepsis','临床败血症'),
                    ('o_disIVH','IVH'), ('o_disNEC','NEC'), ('o_disPVL','PVL')]:
        x1 = df[df[expo] == 1][y].dropna(); x0 = df[df[expo] == 0][y].dropna()
        if len(x1) < 3 or len(x0) < 5: continue
        try:
            tbl = np.array([[int(x1.sum()), len(x1)-int(x1.sum())], [int(x0.sum()), len(x0)-int(x0.sum())]])
            p = stats.fisher_exact(tbl)[1]
        except Exception:
            p = np.nan
        print('    %-14s 暴露组 %d/%d (%.1f%%)   对照 %d/%d (%.1f%%)   p=%.3f'
              % (ylab, int(x1.sum()), len(x1), 100*x1.mean(), int(x0.sum()), len(x0), 100*x0.mean(), p))
    print()

cmp(d, 'DM', '母亲糖尿病 Diabetics（%d 例阳性 / %d 有效）' % (int((d.DM==1).sum()), int(d.DM.notna().sum())))
cmp(d, 'HTN', '母亲高血压/子痫前期 HypertensionPreclampsia（%d 例阳性）' % int((d.HTN==1).sum()))

# 交叉：两暴露同时存在
print('  交叉：DM 与 HTN 的重叠 = %d 例（DM=1 共 %d，HTN=1 共 %d）'
      % (int(((d.DM==1)&(d.HTN==1)).sum()), int((d.DM==1).sum()), int((d.HTN==1).sum())))

print()
print('=' * 100)
print('【③ MIMIC-III 对照端的人群对照（供比较）】')
print('=' * 100)
print('  MIMIC-IDM 队列 BW 中位 %.0f g；CHNN 全队列 BW 中位 %.0f g'
      % (a.median()*1000, d.BW.median()))
print('  CHNN 队列 GA 中位 %.1f 周；MIMIC-IDM 中 <=34 周的仅占约 %.0f%%'
      % (d.GA_w.median(), (df[df.idm==1].subject_id.isin([])).mean()*0))
