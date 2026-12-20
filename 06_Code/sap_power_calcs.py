# -*- coding: utf-8 -*-
"""三层设计 SAP 的效力 / 最小可检出效应（MDE）/ 异质性检验（纯计算，无 DB）
所有参数取自本机实测。本文件不使用 % 格式化，避免与中文标点冲突。"""
import math
from scipy import stats

ZA = stats.norm.ppf(0.975)
ZB = stats.norm.ppf(0.80)
K = ZA + ZB


def h(t):
    print()
    print('=' * 104)
    print(t)
    print('=' * 104)


h('【第一层】MR：母体基因型暴露 -> 母体效应版出生体重（EGG，N_y 中位 = 197,947 母亲；per-SNP 190,406–210,265）')
print('  连续结局近似精度： SE(beta_MR) = 1 / sqrt(N_y * R_xz^2)')
print('  检验统计量 z = sqrt(N_y * R_zy^2)，其中 R_zy^2 = R_xz^2 * beta_xy^2')
print('  出生体重 SD 取 500 g')
print()
print('  {:<16}{:<14}{:<14}{:<14}'.format('工具变量 R^2', 'SE(beta)', 'MDE(SD)', 'MDE(g)'))
print('  ' + '-' * 58)
for r2 in [0.005, 0.01, 0.02, 0.03, 0.05]:
    se = 1.0 / math.sqrt(197947 * r2)
    mde = K * se
    print('  {:<16}{:<14.4f}{:<14.4f}{:<14.1f}'.format(
        '{:d}%'.format(int(r2 * 100)), se, mde, mde * 500))
print()
print('  达 80% 功效所需 R_zy^2 = 7.84 / N_y = {:.2e}'.format(7.84 / 197947))
print('  GDM GWAS 工具变量强度（n_case=5687, n_control=117892, N=123579）：')
for r2 in [0.005, 0.01, 0.02]:
    print('    R_xz^2 = {:d}%  ->  F = {:.0f}'.format(int(r2 * 100), r2 * (123579 - 2) / (1 - r2)))
print('  → F 远超弱工具变量阈值 10；第一层的约束在结局端而非工具变量端。')

h('【第二层】MIMIC-III：IDM vs 非 IDM（出生体重，连续）')
n1, n2 = 147, 4687
sd1, sd2 = 990.4, 918.8
sp = math.sqrt(((n1 - 1) * sd1 ** 2 + (n2 - 1) * sd2 ** 2) / (n1 + n2 - 2))
se = sp * math.sqrt(1 / n1 + 1 / n2)
print('  n1(IDM)={}  n2(非IDM)={}  合并 SD={:.1f} g'.format(n1, n2, sp))
print('  均值差 SE={:.1f} g  95%CI 半宽={:.1f} g'.format(se, ZA * se))
print('  MDE(80% power) = {:.1f} g'.format(K * se))
print('  实测差值 +677.1 g  ->  t = {:.1f}（功效接近 100%）'.format(677.1 / se))
d1 = 677.1 / sp
sed1 = math.sqrt((n1 + n2) / (n1 * n2) + d1 ** 2 / (2 * (n1 + n2)))
print('  Cohen d = {:.3f}  SE = {:.4f}  95%CI {:.3f} ~ {:.3f}'.format(
    d1, sed1, d1 - ZA * sed1, d1 + ZA * sed1))

h('【第三层】CHNN：母亲糖尿病 vs 非糖尿病（出生体重，连续）')
for tag, m1, m2, s1, s2, obs in [('仅 NEW 批', 40, 185, 344.8, 347.6, 89.3),
                                 ('NEW+OLD 合并', 60, 324, 344.8, 347.6, 89.3)]:
    sp2 = math.sqrt(((m1 - 1) * s1 ** 2 + (m2 - 1) * s2 ** 2) / (m1 + m2 - 2))
    se2 = sp2 * math.sqrt(1 / m1 + 1 / m2)
    print()
    print('  ---- {}：n_DM={}  n_非={}  合并 SD={:.1f} g'.format(tag, m1, m2, sp2))
    print('      均值差 SE={:.1f} g  MDE(80% power) = {:.1f} g'.format(se2, K * se2))
    print('      （若真效应 = 89.3 g，则该样本量下的功效 = {:.1f}%）'.format(
        100 * (stats.norm.cdf(89.3 / se2 - ZA) + stats.norm.cdf(-89.3 / se2 - ZA))))
print()
print('  ★ 观测 +89.3 g 小于两种口径的 MDE → 该阴性属"未检出"，不可表述为"无效应"')
print('  ★ 95%CI 上界（仅 NEW：{:.1f} g）可排除 MIMIC 观察到的 +445~600 g 量级'.format(
    89.3 + ZA * (347.0 * math.sqrt(1 / 40 + 1 / 185))))
print('  ★ 暴露组仅 40（NEW）或 60（合并）→ 第三层定位为探索性/一致性检验')

h('【跨层】早产端（<32 周）合并：MIMIC-III 层 + CHNN 合并队列')
dm, sem = 0.637, 0.238
dc, sec = 0.257, 0.175
w1, w2 = 1 / sem ** 2, 1 / sec ** 2
dp = (dm * w1 + dc * w2) / (w1 + w2)
sep = 1 / math.sqrt(w1 + w2)
Q = w1 * (dm - dp) ** 2 + w2 * (dc - dp) ** 2
print('  MIMIC-III <32w : d={:+.3f} (SE {:.3f})  [n_IDM=18]'.format(dm, sem))
print('  CHNN   <32w   : d={:+.3f} (SE {:.3f})  [n_DM=40]'.format(dc, sec))
print('  固定效应合并   : d={:+.3f} (SE {:.3f})  95%CI {:+.3f} ~ {:+.3f}  p={:.4f}'.format(
    dp, sep, dp - ZA * sep, dp + ZA * sep, 2 * (1 - stats.norm.cdf(abs(dp / sep)))))
print('  Cochran Q = {:.3f} (df=1)  p = {:.3f}  -> {}'.format(
    Q, 1 - stats.chi2.cdf(Q, 1), '存在异质性' if Q > 3.84 else '无显著异质性'))

h('【主假设功效】外推边界交互检验的可检出交互量（决定本设计能否回答主问题）')
print('  MIMIC-III 内部 GA x IDM 交互（结局 = 出生体重 g）：')
print('    连续胎龄口径：交互 beta = +31.66 g/周，SE = 16.91  ->  可检出交互 = {:.1f} g/周'.format(K * 16.91))
print('    二分胎龄口径：交互 beta = -219.0 g， SE = 171.3  ->  可检出交互 = {:.1f} g'.format(K * 171.3))
print('    实测交互量 219.0 g < 可检出 480.0 g  ->  本样本量不足以检出该量级的效应修饰')
print('    → 主假设的功效限制必须在 SAP 前置声明；结论只能表述为"方向一致、量级可观、未达统计显著"')
print()
print('  提高功效的两条途径：')
print('    (1) 并入 CHNN OLD 批：暴露组 40 -> 60（+50%）')
print('    (2) 以"层内标准化效应 + 跨队列 meta 回归"替代单一交互项，减少层间方差差异的影响')

h('【多重比较】预设阈值')
print('  第一层 MR           4 暴露 x 2 结局 = 8  检验 -> Bonferroni alpha = {:.5f}'.format(0.05 / 8))
print('  第二/三层 主分析     2 暴露 x 1 主结局 = 2  检验 -> Bonferroni alpha = {:.4f}'.format(0.05 / 2))
print('  第二/三层 次结局     2 暴露 x 5 次结局 = 10 检验 -> Bonferroni alpha = {:.4f}'.format(0.05 / 10))
print('  外推边界交互检验     1 个预设检验          -> alpha = 0.05（主假设，不校正）')

h('【二进制次结局的 MDE】CHNN（logistic，暴露 40 vs 对照 185）')
print('  {:<14}{:<10}{:<14}{}'.format('结局', '事件/n', '可检出 OR', '备注'))
for name, ev, nn in [('临床败血症', 28, 227), ('BPD', 40, 227), ('PDA', 57, 227),
                     ('IVH', 14, 227), ('NEC', 13, 227), ('PVL', 15, 227)]:
    p0 = ev / nn
    mde = None
    for x in range(101, 2501):
        ln = x / 100.0
        p1 = min(0.95, p0 * ln / (1 - p0 + p0 * ln))
        a = max(p1 * 40, 0.5); b = max(40 - a, 0.5)
        c = max(p0 * 185, 0.5); dd = max(185 - c, 0.5)
        lnor = math.log((a * dd) / (b * c))
        sln = math.sqrt(1 / a + 1 / b + 1 / c + 1 / dd)
        if lnor / sln >= K:
            mde = ln
            break
    print('  {:<14}{:<10}{:<14}{}'.format(name, '{}/{}'.format(ev, nn),
          ('OR>={:.1f}'.format(mde)) if mde else 'OR>25',
          '事件数不足' if ev < 20 else ''))
print()
print('  参照（MIMIC-III 实测）：33-36 周层 BW>=4000g 率 8.2% vs 0.2%（差 8.0 个百分点）')
print('                        足月层         42.4% vs 11.8%（差 30.6 个百分点）')

h('完成')
