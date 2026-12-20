# -*- coding: utf-8 -*-
"""生成投稿用 Table 1（四组基线表）与 4 张图（英文标注，300 dpi PNG + 矢量 PDF）
输出目录：桌面\孟德尔随机化联合数据库\02_结果表 与 03_图表
"""
import math
import os
import warnings
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
warnings.filterwarnings('ignore')

R = r'C:\Users\44937\Desktop\孟德尔随机化联合数据库'
T1 = os.path.join(R, '02_结果表')
T2 = os.path.join(R, '03_图表')
os.makedirs(T1, exist_ok=True); os.makedirs(T2, exist_ok=True)

plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 9,
    'axes.spines.top': False, 'axes.spines.right': False,
    'savefig.bbox': 'tight', 'figure.dpi': 300,
})
UP = '#cf222e'    # 上升通路
DN = '#1a7f37'    # 下降通路
NEU = '#57606a'
ACC = '#0969da'


def save(fig, name):
    for ext in ['png', 'pdf']:
        fig.savefig(os.path.join(T2, '%s.%s' % (name, ext)), dpi=300)
    plt.close(fig)
    print('  已出图：%s.png / .pdf' % name)


# ============ 读 CHNN ============
NEW = r'C:\Users\44937\Desktop\CHNN\new\site_72_Total.csv'
OLD = r'C:\Users\44937\Desktop\CHNN\old\site_72_Total.csv'
n = pd.read_csv(NEW, low_memory=False, encoding='gb18030', encoding_errors='replace')
o = pd.read_csv(OLD, low_memory=False, encoding='utf-8-sig')
n.columns = [str(c).lstrip('\ufeff').strip() for c in n.columns]
o.columns = [str(c).lstrip('\ufeff').strip() for c in o.columns]
def num(s): return pd.to_numeric(s, errors='coerce').replace(999, np.nan)

CN = {'BPD': 'disBPD', 'PDA': 'disPDA', 'Clinical sepsis': 'disclinicalsepsis',
      'IVH': 'disIVL', 'NEC': 'disNEC', 'PVL': 'disPVL'}
A = pd.DataFrame({'batch': 'NEW', 'ga': num(n['GA']), 'bw': num(n['BirthWeight']),
                  'dm': num(n['Diabetics']), 'htn': num(n['HypertensionPreclampsia']),
                  'male': num(n['sex']).map({1: 1, 2: 0}), 'apgar5': num(n['Apgar5']),
                  'maternalage': num(n['MaternalAge'])})
for k, c in CN.items():
    A[k] = num(n[c]) if c in n.columns else np.nan
B = pd.DataFrame({'batch': 'OLD', 'ga': num(o['GestationalAgeWeeks']), 'bw': num(o['BirthWeight']),
                  'dm': num(o['Diabetics']), 'htn': num(o['HypertensionPreclampsia']),
                  'male': num(o['Sex']).map({1: 1, 2: 0}), 'apgar5': num(o['Apgar5']),
                  'maternalage': num(o['MaternalAge']) if 'MaternalAge' in o.columns else np.nan})
for k in CN:
    B[k] = np.nan
D = pd.concat([A, B], ignore_index=True)
C = D[((D.ga < 32) | (D.bw < 1500))].copy()
C['grp'] = np.select([(C.dm == 1) & (C.htn == 1), (C.dm == 1) & (C.htn != 1),
                      (C.dm != 1) & (C.htn == 1)],
                     ['Both', 'DM only', 'HTN/PE only'], default='Neither')
C['batch_old'] = (C.batch == 'OLD').astype(float)
GROUPS = ['Neither', 'DM only', 'HTN/PE only', 'Both']

# ============ Table 1 ============
def smd_cont(a, b):
    a = a.dropna(); b = b.dropna()
    if len(a) < 2 or len(b) < 2:
        return None
    sp = math.sqrt(((len(a)-1)*a.std(ddof=1)**2 + (len(b)-1)*b.std(ddof=1)**2)/(len(a)+len(b)-2))
    return (a.mean()-b.mean())/sp if sp else None

def smd_bin(p1, p0):
    if p1 is None or p0 is None:
        return None
    d = math.sqrt((p1*(1-p1)+p0*(1-p0))/2)
    return (p1-p0)/d if d else None

ref = C[C.grp == 'Neither']
rows = []
VARS = [('Gestational age, weeks', 'ga', 'cont'),
        ('Birth weight, g', 'bw', 'cont'),
        ('Male sex', 'male', 'bin'),
        ('Apgar at 5 min', 'apgar5', 'cont'),
        ('Maternal age, years', 'maternalage', 'cont'),
        ('OLD batch (vs NEW)', 'batch_old', 'bin'),
        ('BPD', 'BPD', 'bin'), ('PDA', 'PDA', 'bin'),
        ('Clinical sepsis', 'Clinical sepsis', 'bin'),
        ('IVH', 'IVH', 'bin'), ('NEC', 'NEC', 'bin'), ('PVL', 'PVL', 'bin')]
for lab, col, kind in VARS:
    if col not in C.columns:
        continue
    r = {'Variable': lab}
    tot = C[col].dropna()
    r['Total'] = ('%.1f ± %.1f' % (tot.mean(), tot.std(ddof=1))) if (kind == 'cont' and len(tot)) \
        else ('%d (%.1f)' % (tot.sum(), 100*tot.mean()) if len(tot) else '—')
    refv = ref[col].dropna()
    for g in GROUPS:
        s = C[C.grp == g][col].dropna()
        r[g] = ('%.1f ± %.1f' % (s.mean(), s.std(ddof=1))) if (kind == 'cont' and len(s)) \
            else ('%d (%.1f)' % (s.sum(), 100*s.mean()) if len(s) else '—')
        if g == 'Neither':
            continue
        v = smd_cont(s, refv) if kind == 'cont' else \
            smd_bin(s.mean() if len(s) else None, refv.mean() if len(refv) else None)
        r['SMD vs ref (%s)' % g] = ('%.3f' % v) if v is not None else '—'
    rows.append(r)
# 列序：Variable, Total, 四组, 三个 SMD
ORDER = ['Variable', 'Total', 'Neither', 'DM only', 'HTN/PE only', 'Both',
         'SMD vs ref (DM only)', 'SMD vs ref (HTN/PE only)', 'SMD vs ref (Both)']
T1d = pd.DataFrame(rows).reindex(columns=ORDER)
NOTE = pd.DataFrame([{'Variable': 'NOTE',
                      'Total': 'CHNN pooled cohort (NEW + OLD), inclusion GA<32 w or BW<1500 g, n=384',
                      'Neither': 'Reference group', 'DM only': 'Diabetics=1 & HTN=0',
                      'HTN/PE only': 'HypertensionPreclampsia=1 & DM=0',
                      'Both': 'both exposures present',
                      'SMD vs ref (DM only)': 'standardised mean difference vs reference group',
                      'SMD vs ref (HTN/PE only)': 'values are n (%) or mean ± SD',
                      'SMD vs ref (Both)': 'neonatal outcome rows include NEW batch only (n=225)'}])
T1d = pd.concat([T1d, NOTE], ignore_index=True)
T1d.to_csv(os.path.join(T1, 'Table1_Baseline_by_four_groups.csv'), index=False, encoding='utf-8-sig')
print('  已出表：Table1_Baseline_by_four_groups.csv')
print(T1d.to_string(index=False))

# ============ Fig 1 ============
fig, ax = plt.subplots(figsize=(9.2, 6.2))
ax.set_xlim(0, 10); ax.set_ylim(0, 10); ax.axis('off')
def box(x, y, w, h, txt, fc, ec, fs=8.4):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.12', fc=fc, ec=ec, lw=1.1))
    ax.text(x+w/2, y+h/2, txt, ha='center', va='center', fontsize=fs)
def arrow(x1, y1, x2, y2):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle='-|>',
                                 mutation_scale=11, lw=1.1, color=NEU))
box(0.3, 8.35, 9.4, 1.25,
    'Layer 1 · Mendelian randomisation (general population, European)\n'
    'Exposure ↑ genetic liability to gestational diabetes (5,687 / 117,892)\n'
    'Exposure ↓ genetic liability to pre-eclampsia / eclampsia (3,903 / 114,735)\n'
    'Outcome: maternal-effect birth weight, EGG (per-SNP N, median ≈ 197,947 mothers)  ·  colocalisation first, then MR',
    '#ddf4ff', ACC, 7.5)
arrow(5, 8.35, 5, 7.75)
box(0.3, 6.15, 4.55, 1.60,
    'Layer 2 · MIMIC-III (USA, general NICU, n = 7,992)\n'
    '↑ ICD-9 775.0 infant of diabetic mother\n     n = 149    strong\n\n'
    '↓ ICD-9 760.0 maternal hypertension\n     n = 14     weak, definition mismatch',
    '#f6f8fa', NEU, 7.3)
box(5.15, 6.15, 4.55, 1.60,
    'Layer 3 · CHNN (China, extremely preterm, n = 384)\n'
    '↑ Diabetics                      n = 60\n'
    '↓ HypertensionPreclampsia       n = 75\n'
    'Both conditions               n = 19   ← internal control',
    '#dafbe1', DN, 7.3)
arrow(5, 6.15, 5, 5.5)
box(0.3, 3.4, 9.4, 2.10,
    'Dual-pathway analysis   (same cohort · same outcome · same covariates)\n\n'
    'Neither (n=268)  1417 g        DM only (n=41)  +144.5 g ↑        HTN/PE only (n=56)  −184.8 g ↓\n'
    'Both (n=19)  +29.0 g   (p = 0.69 → back to reference)\n\n'
    'Contrast (HTN − DM) = −407.5 g,  z = −7.63,  p = 2.3e−14',
    '#fff8c5', '#9a6700', 7.7)
arrow(5, 3.4, 5, 2.8)
box(0.3, 1.5, 4.55, 1.30,
    'Extrapolation boundary\n↑ effect attenuated below 32 weeks\n'
    'Δ = +0.607,  z = 3.96,  p = 0.0001',
    '#ffebe9', UP, 7.5)
box(5.15, 1.5, 4.55, 1.30,
    'Four internal consistency tests\n'
    '1 opposite directions   2 Both-group returns to reference\n'
    '3 additivity                     4 contrast test',
    '#dafbe1', DN, 7.5)
ax.text(5, 0.7, 'Figure 1 · Three-layer design with opposing maternal pathways',
        ha='center', fontsize=9.5, weight='bold')
save(fig, 'Fig1_Study_design')

# ============ Fig 2 ============
G = C.dropna(subset=['bw'])
refb = G[G.grp == 'Neither']['bw']
res = {}
for g in GROUPS[1:]:
    x = G[G.grp == g]['bw']
    res[g] = (x.mean()-refb.mean(),
              math.sqrt(x.var(ddof=1)/len(x) + refb.var(ddof=1)/len(refb)), len(x))
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.4, 3.7),
                               gridspec_kw={'width_ratios': [2.0, 1.05]})
ys = [3, 2, 1]
cols = [UP, DN, NEU]
labs = ['DM only (n=%d)' % res['DM only'][2],
        'HTN/PE only (n=%d)' % res['HTN/PE only'][2],
        'Both (n=%d)' % res['Both'][2]]
for y, g, c, lb in zip(ys, GROUPS[1:], cols, labs):
    d, se, nn = res[g]
    ax1.errorbar(d, y, xerr=1.96*se, fmt='o', color=c, capsize=3.5, ms=7, lw=1.8)
    ax1.text(d + (20 if d > 0 else -20), y+0.22, '%+.1f g' % d,
             ha='left' if d > 0 else 'right', fontsize=8, color=c, weight='bold')
ax1.axvline(0, color='#8c959f', lw=1, ls='--')
ax1.set_yticks(ys); ax1.set_yticklabels(labs, fontsize=8.5)
ax1.set_xlabel('Difference in birth weight vs "neither" group (g)', fontsize=8.5)
ax1.set_title('A · Four-group analysis, CHNN (n = 384)', fontsize=9, loc='left', weight='bold')
ax1.set_ylim(0.5, 3.6); ax1.set_xlim(-340, 340)

MIMIC = [('Crude', 702.1, 82.0, ACC), ('+ GA / sex / year', 491.0, 60.8, ACC),
         ('MI (M = 20)', 480.1, 79.5, '#8250df'), ('IPW', 500.0, 82.5, '#8250df')]
ys2 = list(range(len(MIMIC)))[::-1]
for y, (lb, d, se, c) in zip(ys2, MIMIC):
    ax2.errorbar(d, y, xerr=1.96*se, fmt='s', color=c, capsize=3, ms=6, lw=1.7)
    ax2.text(d, y+0.28, '%.0f' % d, ha='center', fontsize=7.6, color=c)
ax2.axvline(0, color='#8c959f', lw=1, ls='--')
ax2.set_yticks(ys2); ax2.set_yticklabels([m[0] for m in MIMIC], fontsize=8.5)
ax2.set_xlabel('Difference in birth weight (g)', fontsize=8.5)
ax2.set_title('B · MIMIC-III, diabetic-mother arm', fontsize=9, loc='left', weight='bold')
ax2.set_ylim(-0.6, len(MIMIC)-0.3); ax2.set_xlim(0, 940)
fig.suptitle('Figure 2 · Opposing maternal pathways and their effects on offspring birth weight',
             fontsize=10, weight='bold', y=1.06)
save(fig, 'Fig2_Fourgroup_forest')

# ============ Fig 3 ============
STRATA = [('MIMIC-III <28 w\n(n_DM = 3)', 0.077, 0.579, NEU),
          ('MIMIC-III 28–32 w\n(n_DM = 15)', 0.544, 0.261, ACC),
          ('CHNN 28–31 w\n(n_DM = 57)', 0.324, 0.177, '#8250df'),
          ('MIMIC-III 33–36 w\n(n_DM = 62)', 1.275, 0.131, UP),
          ('MIMIC-III ≥37 w\n(n_DM = 60)', 0.781, 0.132, UP)]
fig, ax = plt.subplots(figsize=(7.2, 3.9))
for i, (lb, d, se, c) in enumerate(STRATA):
    y = len(STRATA)-1-i
    ax.errorbar(d, y, xerr=1.96*se, fmt='o', color=c, capsize=3.5, ms=7, lw=1.8)
ax.axvline(0, color='#8c959f', lw=1, ls='--')
ax.set_yticks(range(len(STRATA)))
ax.set_yticklabels([s[0] for s in STRATA][::-1], fontsize=8)
ax.set_xlabel("Cohen's d (maternal diabetes effect on birth weight, within stratum)", fontsize=8.3)
ax.set_title('Figure 3 · Effect modification by gestational age\n'
             'Δ = d(≥32 w) − d(<32 w) = +0.607,  z = 3.96,  p = 0.0001\n'
             'Note: the gradient is not monotone (peak at 33–36 w)',
             fontsize=8.6, loc='left', weight='bold')
ax.set_ylim(-0.6, len(STRATA)-0.35); ax.set_xlim(-0.9, 1.9)
save(fig, 'Fig3_Effect_modification_by_GA')

# ============ Fig 4 ============
ASC = [('MIMIC-III\nall NICU\n14 / 7,992', 0.18, NEU),
       ('MIMIC-III\npreterm-coded\n14 / 3,470', 0.40, '#8c959f'),
       ('MIMIC-III\nBW < 1500 g\n6 / 869', 0.69, '#8250df'),
       ('CHNN\nGA<32 w or BW<1500 g\n75 / 384', 19.5, DN)]
fig, ax = plt.subplots(figsize=(6.5, 3.8))
xs = np.arange(len(ASC))
bars = ax.bar(xs, [a[1] for a in ASC], color=[a[2] for a in ASC], width=0.62)
for b, a in zip(bars, ASC):
    ax.text(b.get_x()+b.get_width()/2, b.get_height()+0.5, '%.2f%%' % a[1],
            ha='center', fontsize=8.5, weight='bold')
ax.set_xticks(xs); ax.set_xticklabels([a[0] for a in ASC], fontsize=7.6)
ax.set_ylabel('Documented maternal hypertensive\ndisorder (%)', fontsize=8.5)
ax.set_ylim(0, 23)
ax.annotate('', xy=(3, 19.5), xytext=(2, 0.69),
            arrowprops=dict(arrowstyle='<->', color=UP, lw=1.4))
ax.text(2.5, 11.5, '≈ 28-fold', ha='center', fontsize=10, color=UP, weight='bold')
ax.set_title('Figure 4 · Same construct, 28-fold difference in ascertainment\n'
             'ICD-derived EMR versus structured registry', fontsize=9, loc='left', weight='bold')
save(fig, 'Fig4_Ascertainment_gap')

# ============ 图注 ============
leg = """# Figure legends

**Figure 1 | Three-layer design with opposing maternal pathways.**
Schematic of the study design. Layer 1: two-sample Mendelian randomisation in the general
population (European ancestry), with colocalisation performed before MR. Layer 2: real-world
consistency in MIMIC-III; only the diabetic-mother arm is adequately powered. Layer 3: the
dual-pathway analysis in CHNN, the only dataset with structured maternal exposure variables.

**Figure 2 | Opposing maternal pathways and their effects on offspring birth weight.**
(A) Four-group analysis in CHNN (n = 384). Reference group = neither condition (268 infants;
mean birth weight 1417 g). Error bars are 95% confidence intervals of the difference versus
the reference group. The "both conditions" group returns to the reference level, as expected
if the two pathways act independently and in opposite directions.
(B) The diabetic-mother arm in MIMIC-III (IDM n = 149 vs 4,799 non-IDM): crude estimate;
estimate adjusted for gestational-age stratum, sex and admission year; and two missing-data
sensitivity analyses (multiple imputation, M = 20; inverse probability weighting).

**Figure 3 | Effect modification by gestational age.**
Within-stratum standardised effect (Cohen's d) of maternal diabetes on offspring birth weight,
by gestational-age stratum. The gradient is not monotone: the largest effect is observed at
33-36 weeks rather than at term. The pre-specified main test (contrast between the pooled
<32-week estimate and the >=32-week estimate) is reported in the panel title.

**Figure 4 | Same construct, 28-fold difference in ascertainment.**
Prevalence of a documented maternal hypertensive disorder in four datasets. Even after
restricting MIMIC-III to the subgroup most comparable to CHNN (birth weight <1500 g), the
documented prevalence is 0.69% versus 19.5% in CHNN. ICD-9 642.x (hypertension complicating
pregnancy) occurs 44 times in the whole MIMIC-III database but never in a NICU record, and
MIMIC-III contains no mother-infant linkage.

---
All figures: 300 dpi PNG and vector PDF. Colour convention: red = up-regulating pathway
(maternal diabetes); green = down-regulating pathway (maternal hypertensive disorder);
grey = reference / neutral.
"""
with open(os.path.join(T2, 'Figure_legends.md'), 'w', encoding='utf-8') as f:
    f.write(leg)
print('  已出图注：Figure_legends.md')
print('DONE')
