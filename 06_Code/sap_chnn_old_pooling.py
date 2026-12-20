# -*- coding: utf-8 -*-
"""CHNN OLD 批能否并入：Diabetics / HypertensionPreclampsia / GA / BirthWeight 可用性"""
import warnings
import pandas as pd
warnings.filterwarnings('ignore')

NEW = r'C:\Users\44937\Desktop\CHNN\new\site_72_Total.csv'
OLD = r'C:\Users\44937\Desktop\CHNN\old\site_72_Total.csv'
n = pd.read_csv(NEW, low_memory=False, encoding='gb18030', encoding_errors='replace')
o = pd.read_csv(OLD, low_memory=False, encoding='utf-8-sig')
n.columns = [str(c).lstrip('\ufeff').strip() for c in n.columns]
o.columns = [str(c).lstrip('\ufeff').strip() for c in o.columns]
print('NEW %s   OLD %s' % (n.shape, o.shape))

print()
print('=' * 96)
print('OLD 批目标变量可用性')
print('=' * 96)
for c in ['Diabetics', 'DiabetesType', 'HypertensionPreclampsia', 'HypertensionType',
          'Preeclampsia', 'GA', 'GestationalAge', 'BirthWeight', 'BirthWeightGram',
          'Sex', 'sex', 'Apgar5']:
    if c in o.columns:
        v = pd.to_numeric(o[c], errors='coerce')
        vv = v.replace(999, float('nan'))
        print('  %-26s 非空=%-5d 有效=%-5d  取值=%s' %
              (c, o[c].notna().sum(), vv.notna().sum(),
               sorted(vv.dropna().unique())[:6]))
    else:
        print('  %-26s [无此列]' % c)

print()
print('=== OLD 批中含 Weight / GA / Diabet 的列（模糊匹配）===')
import re
for kw in ['Weight', 'GA', 'Gest', 'Diabet', 'Hyper', 'Preeclamp', 'Apgar']:
    hit = sorted([c for c in o.columns if re.search(kw, c, re.I)])
    print('  %-10s -> %s' % (kw, hit[:14]))

print()
print('=' * 96)
print('两批合并可行性（关键变量同口径检查）')
print('=' * 96)
def prof(d, tag, ga_scale):
    ga = pd.to_numeric(d.get('GA'), errors='coerce')
    bw = pd.to_numeric(d.get('BirthWeight'), errors='coerce')
    dm = pd.to_numeric(d.get('Diabetics'), errors='coerce').replace(999, float('nan'))
    ht = pd.to_numeric(d.get('HypertensionPreclampsia'), errors='coerce').replace(999, float('nan'))
    print('  %-5s n=%-4d  GA(%.0f-%.0f, 中位%.0f)  BW 非空=%-4d  DM阳性=%-3d  HTN阳性=%-3d'
          % (tag, len(d), ga.min(), ga.max(), ga.median(), bw.notna().sum(),
             int((dm == 1).sum()), int((ht == 1).sum())))
    return ga, bw, dm, ht
prof(n, 'NEW', 'week')
prof(o, 'OLD', 'day')
print()
print('  → OLD 的 GA 是【天】，需 /7 转周后才能与 NEW 合并')
ga_o = pd.to_numeric(o['GA'], errors='coerce') / 7.0
print('  OLD GA 转周后: min=%.1f max=%.1f 中位=%.1f' %
      (ga_o.min(), ga_o.max(), ga_o.median()))

print()
print('  合并后规模（仅取 GA<32w 或 BW<1500g 的 CHNN 纳入标准）：')
def cohort(d, tag, ga):
    bw = pd.to_numeric(d['BirthWeight'], errors='coerce')
    dm = pd.to_numeric(d['Diabetics'], errors='coerce').replace(999, float('nan'))
    ht = pd.to_numeric(d['HypertensionPreclampsia'], errors='coerce').replace(999, float('nan'))
    m = (ga < 32) | (bw < 1500)
    print('    %-5s 符合纳入 n=%-4d  DM阳性=%-3d  HTN阳性=%-3d  BW非空=%d'
          % (tag, int(m.sum()), int((dm[m] == 1).sum()), int((ht[m] == 1).sum()), int(bw[m].notna().sum())))
    return m, dm, ht, bw
mn, dmn, htn, bwn = cohort(n, 'NEW', pd.to_numeric(n['GA'], errors='coerce'))
mo, dmo, hto, bwo = cohort(o, 'OLD', ga_o)
print('    %-5s 合计     n=%-4d  DM阳性=%-3d  HTN阳性=%-3d'
      % ('合计', int(mn.sum()) + int(mo.sum()),
         int((dmn[mn] == 1).sum()) + int((dmo[mo] == 1).sum()),
         int((htn[mn] == 1).sum()) + int((hto[mo] == 1).sum())))
print()
print('  ★ 若 OLD 批可并入，CHNN 暴露组样本量提升幅度：')
a = int((dmn[mn] == 1).sum()); b = int((dmo[mo] == 1).sum())
print('    DM: %d -> %d (+%.0f%%)' % (a, a+b, 100*b/a if a else 0))
a2 = int((htn[mn] == 1).sum()); b2 = int((hto[mo] == 1).sum())
print('    HTN: %d -> %d (+%.0f%%)' % (a2, a2+b2, 100*b2/a2 if a2 else 0))
