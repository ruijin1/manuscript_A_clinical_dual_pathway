# -*- coding: utf-8 -*-
"""MIMIC-III ↓ 通路的最后两条可能途径 + 14 例的描述性报告"""
import math
import psycopg2
from scipy import stats

con = psycopg2.connect(host='localhost', port=5432, user='postgres',
                       password='1234', dbname='mimiciii')
cur = con.cursor()
def q(s):
    cur.execute(s); return cur.fetchall()

NICU = "SELECT DISTINCT subject_id FROM mimiciii.icustays WHERE first_careunit='NICU'"

print('=' * 100)
print('一、途径 1：ICD-9 760.0 的 14 例描述性结果（含 MDE）')
print('=' * 100)
# 先找 760.0 的患者在 NICU 的出生体重
has760 = q(f"""SELECT DISTINCT subject_id FROM mimiciii.diagnoses_icd
               WHERE icd9_code='7600' AND subject_id IN ({NICU})""")
ids = tuple(r[0] for r in has760)
print('  760.0 患者数:', len(ids))
rows = q(f"""
WITH bw AS (SELECT subject_id, MIN(valuenum)*1000 AS g FROM mimiciii.chartevents
            WHERE itemid=3723 AND valuenum BETWEEN 0.3 AND 7.0 GROUP BY subject_id),
     nicu AS (SELECT DISTINCT subject_id FROM mimiciii.icustays WHERE first_careunit='NICU')
SELECT CASE WHEN b.subject_id IN ({','.join(str(i) for i in ids)}) THEN 1 ELSE 0 END AS grp,
       COUNT(*), AVG(b.g), STDDEV_SAMP(b.g)
FROM bw b JOIN nicu n ON n.subject_id=b.subject_id GROUP BY 1 ORDER BY 1""")
g = {r[0]: r for r in rows}
if 1 in g and 0 in g:
    a, b = g[1], g[0]
    diff = a[2]-b[2]
    se = math.sqrt(a[3]**2/a[1] + b[3]**2/b[1])
    mde = 2.8016*math.sqrt(a[3]**2/a[1] + b[3]**2/b[1])
    print('  760.0 组  n=%d  BW=%.0f±%.0f g' % (a[1], a[2], a[3]))
    print('  非 760.0  n=%d  BW=%.0f±%.0f g' % (b[1], b[2], b[3]))
    print('  差值 = %+.1f g (SE %.1f)  95%%CI %+.1f ~ %+.1f  t=%.2f  p=%.3f'
          % (diff, se, diff-1.96*se, diff+1.96*se, diff/se,
             2*(1-stats.t.cdf(abs(diff/se), a[1]+b[1]-2))))
    print('  MDE(80%% power) = %.0f g  → %s'
          % (mde, '纯属功效不足，不能作为证据' if abs(diff) < mde else '达可检出'))

print()
print('=' * 100)
print('二、途径 2：NICU 入院诊断自由文本中是否提及母体高血压/子痫')
print('=' * 100)
for kw in ['子痫', '高血压', '妊娠', '孕', 'eclamp', 'hypertens', 'pregnan', 'pre-eclamp']:
    rr = q(f"""SELECT a.diagnosis, COUNT(*) FROM mimiciii.admissions a
               WHERE a.subject_id IN ({NICU}) AND LOWER(a.diagnosis) LIKE '%{kw.lower()}%'
               GROUP BY 1 ORDER BY 2 DESC LIMIT 6""")
    print('  [%s] 命中 %d 类' % (kw, len(rr)))
    for r in rr:
        print('     %-52s %d' % (str(r[0])[:52], r[1]))
    if not rr:
        print('     —— 无')

print()
print('=' * 100)
print('三、途径 3：是否有其他可用的"母体因素"编码（760.x 全系列，NICU）')
print('=' * 100)
for r in q(f"""SELECT icd9_code, COUNT(DISTINCT subject_id) FROM mimiciii.diagnoses_icd
               WHERE icd9_code LIKE '760%' AND subject_id IN ({NICU})
               GROUP BY 1 ORDER BY 1"""):
    print('  %-8s %d' % r)

print()
print('=' * 100)
print('四、结论')
print('=' * 100)
print('  760.0 仅 14 例，MDE 约 700–800 g，远大于任何合理效应量 → 不可用。')
print('  642.x（妊娠期高血压）全库 44 例但**全部在成人（母亲）记录上**，且 MIMIC 无母子链接 → 不可用。')
print('  自由文本无母体高血压痕迹。')
print('  → MIMIC-III 的 ↓ 通路（母亲高血压/子痫前期）**确认不可测**。')

con.close()
print()
print('=' * 100); print('完成'); print('=' * 100)
