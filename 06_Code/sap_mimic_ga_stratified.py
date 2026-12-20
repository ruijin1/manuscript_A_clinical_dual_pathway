# -*- coding: utf-8 -*-
"""
关键增量分析：MIMIC-III 内部按胎龄分层检验 IDM 的出生体重效应
—— 若效应随胎龄降低而衰减，则「外推边界」在同一队列内部即可证实，
   不再依赖跨队列（MIMIC vs CHNN）比较，证明力大幅提升。
字段：chartevents itemid 3446 = Gestational Age
"""
import math
import psycopg2

S = 'mimiciii.'
con = psycopg2.connect(host='localhost', port=5432, user='postgres',
                       password='1234', dbname='mimiciii')
cur = con.cursor()
def q(sql):
    cur.execute(sql); return cur.fetchall()

print('=' * 100)
print('一、itemid 3446（Gestational Age）取值分布 —— 先确认单位')
print('=' * 100)
for r in q(f"""SELECT MIN(valuenum), MAX(valuenum), AVG(valuenum), COUNT(*), COUNT(DISTINCT subject_id)
               FROM {S}chartevents WHERE itemid=3446 AND valuenum IS NOT NULL"""):
    print('  min=%.2f max=%.2f mean=%.2f  记录=%d  患者=%d' % r)
print()
print('  分位（保 1 位小数后的众数分布）：')
for r in q(f"""SELECT ROUND(valuenum::numeric,0) AS ga, COUNT(*) FROM {S}chartevents
               WHERE itemid=3446 AND valuenum BETWEEN 20 AND 45
               GROUP BY 1 ORDER BY 1"""):
    print('    GA=%s周  n=%d' % (r[0], r[1]))

print()
print('=' * 100)
print('二、IDM 与 NICU 对照的 GA 可得性 + 队列画像')
print('=' * 100)
BASE = f"""
WITH icu AS (SELECT DISTINCT subject_id FROM {S}icustays WHERE first_careunit='NICU'),
     idm AS (SELECT DISTINCT subject_id FROM {S}diagnoses_icd WHERE icd9_code='7750'),
     bw AS (SELECT subject_id, MIN(valuenum)*1000 AS bw_g FROM {S}chartevents
            WHERE itemid=3723 AND valuenum BETWEEN 0.3 AND 7.0 GROUP BY subject_id),
     ga AS (SELECT subject_id, MIN(valuenum) AS ga_w FROM {S}chartevents
            WHERE itemid=3446 AND valuenum BETWEEN 20 AND 45 GROUP BY subject_id)
SELECT CASE WHEN i.subject_id IN (SELECT subject_id FROM idm) THEN 1 ELSE 0 END AS grp,
       COUNT(*) AS n,
       SUM(CASE WHEN ga.ga_w IS NOT NULL THEN 1 ELSE 0 END) AS n_ga,
       AVG(ga.ga_w), STDDEV_SAMP(ga.ga_w),
       AVG(bw.bw_g), STDDEV_SAMP(bw.bw_g)
FROM icu i LEFT JOIN bw ON bw.subject_id=i.subject_id LEFT JOIN ga ON ga.subject_id=i.subject_id
GROUP BY 1 ORDER BY 1
"""
for r in q(BASE):
    print('  %-6s n=%-5d  有GA=%-5d (%.1f%%)  GA %.2f±%.2f 周   BW %.0f±%.0f g' %
          ('IDM' if r[0] == 1 else '非IDM', r[1], r[2], 100.0 * r[2] / r[1], r[3], r[4], r[5], r[6]))

print()
print('  两组的 GA 分段分布：')
for r in q(f"""
WITH icu AS (SELECT DISTINCT subject_id FROM {S}icustays WHERE first_careunit='NICU'),
     idm AS (SELECT DISTINCT subject_id FROM {S}diagnoses_icd WHERE icd9_code='7750'),
     ga AS (SELECT subject_id, MIN(valuenum) AS ga_w FROM {S}chartevents
            WHERE itemid=3446 AND valuenum BETWEEN 20 AND 45 GROUP BY subject_id)
SELECT CASE WHEN g.ga_w<28 THEN '1 <28w' WHEN g.ga_w<32 THEN '2 28-31w'
            WHEN g.ga_w<34 THEN '3 32-33w' WHEN g.ga_w<37 THEN '4 34-36w'
            ELSE '5 >=37w' END AS band,
       SUM(CASE WHEN i.subject_id IN (SELECT subject_id FROM idm) THEN 1 ELSE 0 END) AS n_idm,
       SUM(CASE WHEN i.subject_id IN (SELECT subject_id FROM idm) THEN 0 ELSE 1 END) AS n_ctl
FROM icu i JOIN ga g ON g.subject_id=i.subject_id GROUP BY 1 ORDER BY 1"""):
    print('    %-10s IDM=%-5d 对照=%-6d' % (r[0], r[1], r[2]))

print()
print('=' * 100)
print('三、★ 核心：按胎龄分层，IDM 对出生体重的效应量（MIMIC-III 内部）')
print('=' * 100)
print('  %-12s %-26s %-26s %-12s %-10s' % ('胎龄层', 'IDM BW (n)', '对照 BW (n)', '差值(g)', 'Cohen d'))
print('  ' + '-' * 88)
STRATA = [('全部', None, None), ('<28w', 20, 28), ('28-31w', 28, 32), ('32-33w', 32, 34),
          ('34-36w', 34, 37), ('>=37w', 37, 45)]
for lab, lo, hi in STRATA:
    cond = ''
    if lo is not None:
        cond = f'WHERE g.ga_w >= {lo} AND g.ga_w < {hi}'
    sql = f"""
WITH icu AS (SELECT DISTINCT subject_id FROM {S}icustays WHERE first_careunit='NICU'),
     idm AS (SELECT DISTINCT subject_id FROM {S}diagnoses_icd WHERE icd9_code='7750'),
     bw AS (SELECT subject_id, MIN(valuenum)*1000 AS bw_g FROM {S}chartevents
            WHERE itemid=3723 AND valuenum BETWEEN 0.3 AND 7.0 GROUP BY subject_id),
     ga AS (SELECT subject_id, MIN(valuenum) AS ga_w FROM {S}chartevents
            WHERE itemid=3446 AND valuenum BETWEEN 20 AND 45 GROUP BY subject_id)
SELECT grp, COUNT(*), AVG(bw_g), STDDEV_SAMP(bw_g) FROM (
  SELECT CASE WHEN i.subject_id IN (SELECT subject_id FROM idm) THEN 1 ELSE 0 END AS grp,
         b.bw_g, g.ga_w
  FROM icu i JOIN bw b ON b.subject_id=i.subject_id JOIN ga g ON g.subject_id=i.subject_id
) t {cond.replace('WHERE','WHERE t.') if cond else ''}
GROUP BY grp ORDER BY grp"""
    rows = q(sql)
    got = {r[0]: r for r in rows}
    if 1 not in got or 0 not in got:
        print('  %-12s %-26s %-26s %-12s %-10s' % (lab, '—', '—', '样本不足', '—'))
        continue
    a, b_ = got[1], got[0]
    diff = a[2] - b_[2]
    sp = math.sqrt(((a[1]-1)*a[3]**2 + (b_[1]-1)*b_[3]**2) / (a[1]+b_[1]-2))
    d = diff / sp
    print('  %-12s %-26s %-26s %+12.1f %-10.3f' %
          (lab, '%.0f±%.0f (n=%d)' % (a[2], a[3], a[1]),
           '%.0f±%.0f (n=%d)' % (b_[2], b_[3], b_[1]), diff, d))

print()
print('  同口径的 Wald 检验（层内 IDM vs 对照）：')
for lab, lo, hi in STRATA[1:]:
    sql = f"""
WITH icu AS (SELECT DISTINCT subject_id FROM {S}icustays WHERE first_careunit='NICU'),
     idm AS (SELECT DISTINCT subject_id FROM {S}diagnoses_icd WHERE icd9_code='7750'),
     bw AS (SELECT subject_id, MIN(valuenum)*1000 AS bw_g FROM {S}chartevents
            WHERE itemid=3723 AND valuenum BETWEEN 0.3 AND 7.0 GROUP BY subject_id),
     ga AS (SELECT subject_id, MIN(valuenum) AS ga_w FROM {S}chartevents
            WHERE itemid=3446 AND valuenum BETWEEN 20 AND 45 GROUP BY subject_id)
SELECT CASE WHEN i.subject_id IN (SELECT subject_id FROM idm) THEN 1 ELSE 0 END AS grp,
       COUNT(*), AVG(b.bw_g), STDDEV_SAMP(b.bw_g)
FROM icu i JOIN bw b ON b.subject_id=i.subject_id JOIN ga g ON g.subject_id=i.subject_id
WHERE g.ga_w >= {lo} AND g.ga_w < {hi} GROUP BY 1 ORDER BY 1"""
    rows = q(sql)
    got = {r[0]: r for r in rows}
    if 1 not in got or 0 not in got:
        continue
    a, b_ = got[1], got[0]
    se = math.sqrt(a[3]**2/a[1] + b_[3]**2/b_[1])
    t = (a[2]-b_[2]) / se
    from scipy import stats as st
    p = 2*(1-st.t.cdf(abs(t), a[1]+b_[1]-2))
    print('    %-10s 差值=%+7.1f g  SE=%6.1f  t=%5.2f  p=%.4f' % (lab, a[2]-b_[2], se, t, p))

con.close()
print(); print('=' * 100); print('完成'); print('=' * 100)
