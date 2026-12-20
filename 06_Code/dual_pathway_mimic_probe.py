# -*- coding: utf-8 -*-
"""双通路设计可行性：MIMIC-III 是否存在"母亲高血压/子痫前期"的新生儿侧编码"""
import psycopg2

con = psycopg2.connect(host='localhost', port=5432, user='postgres',
                       password='1234', dbname='mimiciii')
cur = con.cursor()
def q(s):
    cur.execute(s); return cur.fetchall()

NICU = "SELECT DISTINCT subject_id FROM mimiciii.icustays WHERE first_careunit='NICU'"

print('=' * 100)
print('一、ICD-9 中"胎儿/新生儿受母体高血压影响"相关编码（760.0 系列）')
print('=' * 100)
for r in q(f"""SELECT icd9_code, COUNT(*), COUNT(DISTINCT subject_id)
               FROM mimiciii.diagnoses_icd
               WHERE icd9_code LIKE '760%' AND subject_id IN ({NICU})
               GROUP BY 1 ORDER BY 2 DESC"""):
    print('  %-8s 行=%-6d 患者=%d' % r)

print()
print('二、ICD-9 642.x（妊娠合并高血压／子痫前期）')
print('=' * 100)
for r in q(f"""SELECT icd9_code, COUNT(*), COUNT(DISTINCT subject_id)
               FROM mimiciii.diagnoses_icd
               WHERE icd9_code LIKE '642%' AND subject_id IN ({NICU})
               GROUP BY 1 ORDER BY 1"""):
    print('  %-8s 行=%-6d 患者=%d' % r)
n642 = q(f"""SELECT COUNT(DISTINCT subject_id) FROM mimiciii.diagnoses_icd
             WHERE icd9_code LIKE '642%' AND subject_id IN ({NICU})""")[0][0]
print('  642.x 合计患者数:', n642)

print()
print('三、其他与母体高血压/子痫相关的编码（760.0 / 760.1 / 761.9 / V23.4 等）')
print('=' * 100)
for pre in ['7600', '7601', '761', '762', '763', 'V23', 'V27', 'V30', 'V31', 'V32', 'V33', 'V34', 'V39']:
    rows = q(f"""SELECT icd9_code, COUNT(*), COUNT(DISTINCT subject_id)
                 FROM mimiciii.diagnoses_icd
                 WHERE icd9_code LIKE '{pre}%' AND subject_id IN ({NICU})
                 GROUP BY 1 ORDER BY 2 DESC LIMIT 8""")
    if rows:
        print('  [%s]' % pre)
        for r in rows:
            print('     %-8s 行=%-6d 患者=%d' % r)

print()
print('=' * 100)
print('四、候选暴露编码的规模对比（NICU 内，患者数）')
print('=' * 100)
CAND = {
    '7750（糖尿病母亲之新生儿，IDM）': "icd9_code='7750'",
    '7600（母体高血压影响胎儿/新生儿）': "icd9_code='7600'",
    '7600 或 7600x': "icd9_code LIKE '7600%'",
    '642.x（妊娠合并高血压）': "icd9_code LIKE '642%'",
    '642.0x-642.2x（慢性/妊娠期高血压）': "icd9_code LIKE '6420%' OR icd9_code LIKE '6421%' OR icd9_code LIKE '6422%'",
    '642.4x-642.7x（子痫前期/子痫）': "icd9_code LIKE '6424%' OR icd9_code LIKE '6425%' OR icd9_code LIKE '6426%' OR icd9_code LIKE '6427%'",
}
for lab, cond in CAND.items():
    n = q(f"""SELECT COUNT(DISTINCT subject_id) FROM mimiciii.diagnoses_icd
              WHERE ({cond}) AND subject_id IN ({NICU})""")[0][0]
    print('  %-40s 患者数 = %d' % (lab, n))

print()
print('五、双通路的交叉（是否重叠）')
print('=' * 100)
for r in q(f"""
WITH nicu AS (SELECT DISTINCT subject_id FROM mimiciii.icustays WHERE first_careunit='NICU'),
     d AS (SELECT subject_id,
             MAX(CASE WHEN icd9_code='7750' THEN 1 ELSE 0 END) AS dm,
             MAX(CASE WHEN icd9_code='7600' THEN 1 ELSE 0 END) AS htn,
             MAX(CASE WHEN icd9_code LIKE '642%' THEN 1 ELSE 0 END) AS h642
           FROM mimiciii.diagnoses_icd WHERE subject_id IN (SELECT subject_id FROM nicu) GROUP BY 1)
SELECT dm, htn, h642, COUNT(*) FROM d WHERE htn=1 OR h642=1 GROUP BY 1,2,3 ORDER BY 1,2,3"""):
    print('  dm=%d htn7600=%d h642=%d  n=%d' % r)

con.close()
print()
print('=' * 100); print('完成'); print('=' * 100)
