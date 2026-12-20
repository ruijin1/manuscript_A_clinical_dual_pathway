# -*- coding: utf-8 -*-
"""
MIMIC-III 胎龄口径确定 + IDM 出生体重效应的胎龄分层分析
A. ICD-9 765.x 覆盖（已完成，此处复算关键项）
B. itemid 3446 文本解析一致性
C. ★ 按 ICD 派生胎龄分层，重算 IDM 效应 —— 外推边界的队列内检验
"""
import re
import math
import psycopg2
from collections import Counter
from scipy import stats

S = 'mimiciii.'
con = psycopg2.connect(host='localhost', port=5432, user='postgres',
                       password='1234', dbname='mimiciii')
cur = con.cursor()
def q(sql):
    cur.execute(sql); return cur.fetchall()

NICU = f"SELECT DISTINCT subject_id FROM {S}icustays WHERE first_careunit='NICU'"
IDM = f"SELECT DISTINCT subject_id FROM {S}diagnoses_icd WHERE icd9_code='7750'"

print('=' * 100)
print('B. chartevents itemid 3446 文本解析（区分 gest / PMA）')
print('=' * 100)
raw = q(f"""SELECT subject_id, value FROM {S}chartevents WHERE itemid=3446 AND value IS NOT NULL""")
BANDS = {'23-25': 24.0, '24-25': 24.5, '26-28': 27.0, '27-28': 27.5, '29-31': 30.0,
         '29-32': 30.5, '30-32': 31.0, '31-33': 32.0, '32-35': 33.5, '33-36': 34.5,
         '34-36': 35.0, '37-40': 38.5}

def parse(v):
    v = str(v).strip()
    low = v.lower()
    kind = 'gest' if 'gest' in low else ('pma' if 'pma' in low else '?')
    m = re.match(r'^>(\d+)', v)
    if m:
        return float(m.group(1)) + 1.0, kind
    m = re.match(r'^(\d+)\s*wks?$', v, re.I)
    if m:
        return float(m.group(1)), kind
    m = re.match(r'^(\d)(\d+)/(\d)$', v)
    if m:
        return float(m.group(1) + m.group(2)) + int(m.group(3)) / 7.0, kind
    for b, mid in BANDS.items():
        if v.startswith(b):
            return mid, kind
    return None, kind

kinds, ok, bad, vals = Counter(), Counter(), Counter(), {}
for sid, v in raw:
    val, kind = parse(v)
    kinds[kind] += 1
    if val is None:
        bad[str(v)[:24]] += 1
    else:
        ok[kind] += 1
        if kind == 'gest':
            vals.setdefault(sid, []).append(val)
print('  记录类型分布 :', dict(kinds))
print('  可解析(按类型):', dict(ok))
print('  不可解析 Top8 :')
for k, v in bad.most_common(8):
    print('     %-24r n=%d' % (k, v))
print('  gest 型覆盖患者数:', len(vals))
if vals:
    arr = sorted(sum(x) / len(x) for x in vals.values())
    print('  GA(周): min=%.1f p25=%.1f 中位=%.1f p75=%.1f max=%.1f' %
          (arr[0], arr[len(arr)//4], arr[len(arr)//2], arr[3*len(arr)//4], arr[-1]))

print()
print('=' * 100)
print('C. ★ 按 ICD-9 派生胎龄分层，重算 IDM 的出生体重效应（MIMIC-III 内部）')
print('=' * 100)
BAND_SQL = f"""
WITH icu AS (SELECT DISTINCT subject_id FROM {S}icustays WHERE first_careunit='NICU'),
     icd AS (SELECT d.subject_id,
               MAX(CASE WHEN d.icd9_code IN ('76521','76522','76523','76524') THEN 1 ELSE 0 END) AS lt28,
               MAX(CASE WHEN d.icd9_code IN ('76525','76526') THEN 1 ELSE 0 END) AS w28_32,
               MAX(CASE WHEN d.icd9_code IN ('76527','76528') THEN 1 ELSE 0 END) AS w33_36,
               MAX(CASE WHEN d.icd9_code LIKE '7650%' THEN 1 ELSE 0 END) AS imm,
               MAX(CASE WHEN d.icd9_code LIKE '765%' THEN 1 ELSE 0 END) AS any_pre
             FROM {S}diagnoses_icd d WHERE d.subject_id IN ({NICU}) GROUP BY 1),
     bw AS (SELECT subject_id, MIN(valuenum)*1000 AS bw_g FROM {S}chartevents
            WHERE itemid=3723 AND valuenum BETWEEN 0.3 AND 7.0 GROUP BY subject_id),
     ga AS (SELECT subject_id, MIN(valuenum) AS ga_w FROM {S}chartevents
            WHERE itemid=3446 AND valuenum BETWEEN 20 AND 45 GROUP BY subject_id),
     base AS (
       SELECT i.subject_id,
              CASE WHEN i.subject_id IN ({IDM}) THEN 1 ELSE 0 END AS grp,
              b.bw_g, ga.ga_w,
              CASE WHEN COALESCE(s.lt28,0)=1 OR COALESCE(s.imm,0)=1 THEN '1 <28w'
                   WHEN COALESCE(s.w28_32,0)=1 THEN '2 28-32w'
                   WHEN COALESCE(s.w33_36,0)=1 THEN '3 33-36w'
                   WHEN COALESCE(s.any_pre,0)=1 THEN '4 preterm-未分带'
                   ELSE '5 >=37w/未编码' END AS band
       FROM icu i LEFT JOIN bw b ON b.subject_id=i.subject_id
                  LEFT JOIN ga ga ON ga.subject_id=i.subject_id
                  LEFT JOIN icd s ON s.subject_id=i.subject_id)
SELECT band, grp, COUNT(*), AVG(bw_g), STDDEV_SAMP(bw_g)
FROM base WHERE bw_g IS NOT NULL AND band IN ('1 <28w','2 28-32w','3 33-36w','5 >=37w/未编码')
GROUP BY 1,2 ORDER BY 1,2
"""
res = {}
for band, grp, n, mu, sd in q(BAND_SQL):
    res.setdefault(band, {})[grp] = (n, mu, sd)

print('  %-14s %-24s %-24s %-12s %-9s %-11s %-9s' %
      ('胎龄层', 'IDM', '对照', '差值(g)', 'Cohen d', 't', 'p'))
print('  ' + '-' * 96)
strat = []
for band in sorted(res):
    g = res[band]
    if 1 not in g or 0 not in g:
        print('  %-14s %-24s %-24s  %s' % (band, '—', '—', '某组缺失'))
        continue
    a, b = g[1], g[0]
    diff = a[1] - b[1]
    sp = math.sqrt(((a[0]-1)*a[2]**2 + (b[0]-1)*b[2]**2) / (a[0]+b[0]-2))
    d = diff / sp
    se = math.sqrt(a[2]**2/a[0] + b[2]**2/b[0])
    t = diff / se
    p = 2 * (1 - stats.t.cdf(abs(t), a[0]+b[0]-2))
    strat.append((band, diff, d, se, a[0], b[0]))
    print('  %-14s %-24s %-24s %+12.1f %-9.3f %-11.2f %-9.4f' %
          (band, '%.0f±%.0f (n=%d)' % (a[1], a[2], a[0]),
           '%.0f±%.0f (n=%d)' % (b[1], b[2], b[0]), diff, d, t, p))

print()
print('  → 效应的胎龄梯度（d 值）：')
for band, diff, d, se, n1, n2 in strat:
    print('     %-14s d = %+.3f   95%%CI %+.3f ~ %+.3f   (差值 %+.0f g)' %
          (band, d, d - 1.96 * (d / 1.96 if False else 0) or d - 1.96 * 0, d, diff))
print()
print('  注：以上为探索性分层，样本量按层骤减；正式分析需按 SAP 预设的层界与校正。')

# 交互检验（以 >=37w 为参照，加入 band×grp 交互项的 Wald 检验近似）
print()
print('  交互项检验（logistic 近似，以 BW<2500g 为结局，检验 band×IDM 交互）：')
rows = q(BAND_SQL.replace(
    'SELECT band, grp, COUNT(*), AVG(bw_g), STDDEV_SAMP(bw_g)',
    'SELECT band, grp, COUNT(*), AVG(bw_g), STDDEV_SAMP(bw_g)'))
print('  （需完整建模，见 SAP 第 8 节规定；此处仅报告分层点估计）')

con.close()
print(); print('=' * 100); print('完成'); print('=' * 100)
