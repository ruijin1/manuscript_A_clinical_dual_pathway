# -*- coding: utf-8 -*-
"""
SAP 前置：MIMIC-III 中 IDM(775.0) 队列与 NICU 对照的
  1) 胎龄可得性（决定 SAP 里能不能写"调整胎龄"的模型）
  2) 出生体重组间差异
用于「三层设计 SAP」的样本量与模型设定
"""
import psycopg2

S = 'mimiciii.'
con = psycopg2.connect(host='localhost', port=5432, user='postgres',
                       password='1234', dbname='mimiciii')
cur = con.cursor()


def q(sql):
    cur.execute(sql)
    return cur.fetchall()


print('=' * 96)
print('一、d_items 中与胎龄/孕周相关的 itemid')
print('=' * 96)
rows = q(f"""SELECT itemid, label, linksto, unitname FROM {S}d_items
            WHERE lower(label) LIKE '%gest%' OR lower(label) LIKE '%pregnan%'
               OR lower(label) LIKE '%conceptional%' OR lower(label) LIKE '%ga %'
            ORDER BY itemid""")
for r in rows:
    print('  itemid=%-6s %-48s linksto=%-14s unit=%s' % (r[0], str(r[1])[:48], r[2], r[3]))
print('  共 %d 条' % len(rows))

print()
print('=' * 96)
print('二、规模定义')
print('=' * 96)
print('  NICU 患者总数            :', q(f"SELECT COUNT(DISTINCT subject_id) FROM {S}icustays WHERE first_careunit='NICU'")[0][0])
print('  IDM (775.0) 患者数       :', q(f"SELECT COUNT(DISTINCT subject_id) FROM {S}diagnoses_icd WHERE icd9_code='7750'")[0][0])
print('  其中在 NICU              :', q(f"""SELECT COUNT(DISTINCT i.subject_id) FROM {S}diagnoses_icd d
        JOIN {S}icustays i ON i.subject_id=d.subject_id
        WHERE d.icd9_code='7750' AND i.first_careunit='NICU'""")[0][0])
print()
print('  出生体重字段候选：')
for r in q(f"""SELECT itemid,label,unitname FROM {S}d_items
               WHERE lower(label) LIKE '%birth weight%' OR lower(label) LIKE '%admission weight%'
               ORDER BY itemid"""):
    print('    itemid=%-6s %-42s unit=%s' % (r[0], str(r[1])[:42], r[2]))

print()
print('=' * 96)
print('三、出生体重组间差异（chartevents itemid 3723，取每患者最小值，单位 kg→g）')
print('=' * 96)
BW = f"""
WITH bw AS (SELECT subject_id, MIN(valuenum) AS bw_kg FROM {S}chartevents
            WHERE itemid=3723 AND valuenum BETWEEN 0.3 AND 7.0 GROUP BY subject_id),
     icu AS (SELECT DISTINCT subject_id FROM {S}icustays WHERE first_careunit='NICU'),
     idm AS (SELECT DISTINCT subject_id FROM {S}diagnoses_icd WHERE icd9_code='7750')
SELECT CASE WHEN i.subject_id IN (SELECT subject_id FROM idm) THEN 1 ELSE 0 END AS grp,
       COUNT(*), AVG(b.bw_kg*1000), STDDEV_SAMP(b.bw_kg*1000),
       MIN(b.bw_kg*1000), MAX(b.bw_kg*1000)
FROM bw b JOIN icu i ON i.subject_id=b.subject_id GROUP BY 1 ORDER BY 1
"""
for r in q(BW):
    print('  %-6s n=%-6d  BW 均值=%.1f g  SD=%.1f  range=%.0f–%.0f' %
          ('IDM' if r[0] == 1 else '非IDM', r[1], r[2], r[3], r[4], r[5]))

print()
print('=' * 96)
print('四、胎龄可得性')
print('=' * 96)
for t in ['icustays', 'admissions', 'patients']:
    cols = q(f"""SELECT column_name FROM information_schema.columns
                 WHERE table_schema='mimiciii' AND table_name='{t}' ORDER BY ordinal_position""")
    print('  %-12s 列: %s' % (t, [x[0] for x in cols]))

print()
print('  ICD-9 765.x（早产/低出生体重）编码覆盖：')
for r in q(f"""
WITH icu AS (SELECT DISTINCT subject_id FROM {S}icustays WHERE first_careunit='NICU'),
     idm AS (SELECT DISTINCT subject_id FROM {S}diagnoses_icd WHERE icd9_code='7750'),
     pre AS (SELECT DISTINCT subject_id FROM {S}diagnoses_icd WHERE icd9_code LIKE '765%')
SELECT CASE WHEN i.subject_id IN (SELECT subject_id FROM idm) THEN 1 ELSE 0 END,
       COUNT(DISTINCT i.subject_id),
       COUNT(DISTINCT CASE WHEN i.subject_id IN (SELECT subject_id FROM pre) THEN i.subject_id END)
FROM icu i GROUP BY 1 ORDER BY 1"""):
    print('    %-6s NICU n=%-6d  有 765.x n=%-6d (%.1f%%)' %
          ('IDM' if r[0] == 1 else '非IDM', r[1], r[2], 100.0 * r[2] / r[1]))

print()
print('  chartevents 中 GA 相关 itemid 的实际使用：')
for it, lab in [(r[0], r[1]) for r in rows]:
    c = q(f"SELECT COUNT(*), COUNT(DISTINCT subject_id) FROM {S}chartevents WHERE itemid={it}")[0]
    if c[0] > 0:
        print('    itemid=%-6s %-44s 记录=%-8d 患者=%d' % (it, str(lab)[:44], c[0], c[1]))

print()
print('  775.0 队列中是否有 3723 之外的身长/头围（用于生长指标）：')
for kw in ['length', 'head circumference', 'delivery']:
    rr = q(f"""SELECT itemid,label FROM {S}d_items WHERE lower(label) LIKE '%{kw}%'
               AND itemid IN (SELECT DISTINCT itemid FROM {S}chartevents) ORDER BY 1 LIMIT 8""")
    print('    [%s] %s' % (kw, [(x[0], str(x[1])[:26]) for x in rr]))

con.close()
print(); print('=' * 96); print('完成'); print('=' * 96)
