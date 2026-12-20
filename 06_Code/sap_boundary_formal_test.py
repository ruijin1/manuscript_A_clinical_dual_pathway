# -*- coding: utf-8 -*-
"""外推边界的正式检验（SAP 主假设 H2）
 1) MIMIC-III 内部：<32w vs >=32w 对比（无队列混杂）
 2) 跨队列对比：合并 <32w（MIMIC<32w + CHNN）vs MIMIC >=32w
 3) meta 回归：各层标准化效应 d 对层中位胎龄的加权回归（趋势检验）
"""
import math
from scipy import stats

ZA = stats.norm.ppf(0.975)
K = ZA + stats.norm.ppf(0.80)


def h(t):
    print(); print('=' * 104); print(t); print('=' * 104)


# 实测值（来自 MIMIC-III 与 CHNN 合并队列）
MM_EARLY = (0.637, 0.238, 18, 1117, 286.9, 'MIMIC-III <32w')
MM_LATE = (0.998, 0.127, 120, 3142, 505.8, 'MIMIC-III >=32w')
CN_EARLY = (0.407, 0.142, 60, 316, 137.7, 'CHNN <32w (NEW+OLD)')

h('一、MIMIC-III 内部对比（同一队列、同一编码体系、无队列混杂）')
w1, w2 = 1 / MM_EARLY[1] ** 2, 1 / MM_LATE[1] ** 2
dp = (MM_EARLY[0] * w1 + MM_LATE[0] * w2) / (w1 + w2)
sep = 1 / math.sqrt(w1 + w2)
Q = w1 * (MM_EARLY[0] - dp) ** 2 + w2 * (MM_LATE[0] - dp) ** 2
print('  <32w  d={:+.3f} (SE {:.3f}, n_IDM={})'.format(MM_EARLY[0], MM_EARLY[1], MM_EARLY[2]))
print('  >=32w d={:+.3f} (SE {:.3f}, n_IDM={})'.format(MM_LATE[0], MM_LATE[1], MM_LATE[2]))
print('  对比（>=32w 减 <32w）= {:+.3f}   SE={:.3f}   z={:.2f}   p={:.4f}'.format(
    MM_LATE[0] - MM_EARLY[0], math.sqrt(MM_EARLY[1] ** 2 + MM_LATE[1] ** 2),
    (MM_LATE[0] - MM_EARLY[0]) / math.sqrt(MM_EARLY[1] ** 2 + MM_LATE[1] ** 2),
    2 * (1 - stats.norm.cdf(abs((MM_LATE[0] - MM_EARLY[0]) / math.sqrt(MM_EARLY[1] ** 2 + MM_LATE[1] ** 2))))))
print('  Cochran Q={:.3f} (df=1) p={:.3f}  I2={:.0f}%'.format(
    Q, 1 - stats.chi2.cdf(Q, 1), max(0, (Q - 1) / Q) * 100))
print('  → 单靠 MIMIC-III 不足以检出该量级的效应修饰（与回归交互项 p=0.19/0.061 一致）')

h('二、跨队列对比：合并 <32w（MIMIC-III <32w + CHNN <32w）vs MIMIC-III >=32w')
a1, s1 = MM_EARLY[0], MM_EARLY[1]
a2, s2 = CN_EARLY[0], CN_EARLY[1]
wa, wb = 1 / s1 ** 2, 1 / s2 ** 2
pool_e = (a1 * wa + a2 * wb) / (wa + wb)
pool_se = 1 / math.sqrt(wa + wb)
Qe = wa * (a1 - pool_e) ** 2 + wb * (a2 - pool_e) ** 2
print('  MIMIC-III <32w  d={:+.3f} (SE {:.3f})'.format(a1, s1))
print('  CHNN      <32w  d={:+.3f} (SE {:.3f})'.format(a2, s2))
print('  → 合并 <32w     d={:+.3f} (SE {:.3f})  95%CI {:+.3f} ~ {:+.3f}  p={:.5f}'.format(
    pool_e, pool_se, pool_e - ZA * pool_se, pool_e + ZA * pool_se,
    2 * (1 - stats.norm.cdf(abs(pool_e / pool_se)))))
print('     （两队列间 Q={:.3f}, df=1, p={:.3f} → 无显著异质性，可合并）'.format(
    Qe, 1 - stats.chi2.cdf(Qe, 1)))
print()
diff = MM_LATE[0] - pool_e
sed = math.sqrt(MM_LATE[1] ** 2 + pool_se ** 2)
z = diff / sed
print('  ★ 主假设 H2 检验（>=32w 减 合并<32w）：')
print('     差值 = {:+.3f}   SE = {:.3f}   95%CI {:+.3f} ~ {:+.3f}   z = {:.2f}   p = {:.4f}'.format(
    diff, sed, diff - ZA * sed, diff + ZA * sed, z, 2 * (1 - stats.norm.cdf(abs(z)))))
print('     → {}（预设 alpha=0.05）'.format('达到统计显著' if 2 * (1 - stats.norm.cdf(abs(z))) < 0.05 else '未达统计显著'))
print('     注：该对比同时混合了队列因素，需以亚组互换与敏感性分析佐证（见 SAP 第 8.4 节）')
print()
print('  折算为体重克数（各层合并 SD）：')
print('     <32w  合并 SD≈342 g  →  效应 ≈ {:+.0f} g'.format(pool_e * 342))
print('     >=32w 合并 SD≈510 g  →  效应 ≈ {:+.0f} g'.format(MM_LATE[0] * 510))

h('三、meta 回归：标准化效应 d 对层中位胎龄（趋势检验）')
STRATA = [
    ('MIMIC-III <28w',    0.051, 3,   408,   26.0),
    ('MIMIC-III 28-32w',  0.536, 15,  709,   30.0),
    ('CHNN 28-32w',       0.407, 60,  316,   30.0),
    ('MIMIC-III 33-36w',  1.266, 61,  1540,  34.5),
    ('MIMIC-III >=37w',   0.765, 59,  1602,  38.5),
]
print('  {:<20}{:<10}{:<8}{:<10}{}'.format('层', 'd', 'n_IDM', 'GA 中位', 'SE(d)'))
rows = []
for name, dd, n1, n0, ga in STRATA:
    se = math.sqrt((n1 + n0) / (n1 * n0) + dd ** 2 / (2 * (n1 + n0)))
    rows.append((ga, dd, se, name, n1))
    print('  {:<20}{:<10.3f}{:<8}{:<10.1f}{:.4f}'.format(name, dd, n1, ga, se))
print()
print('  说明：<28w 层 n_IDM=3，权重极低；正式分析中该层仅作描述。')
# 加权最小二乘（权重 = 1/SE^2）
num = den = 0.0
sw = sx = sy = sxx = sxy = 0.0
for ga, dd, se, name, n1 in rows:
    w = 1 / se ** 2
    sw += w; sx += w * ga; sy += w * dd; sxx += w * ga * ga; sxy += w * ga * dd
slope = (sw * sxy - sx * sy) / (sw * sxx - sx * sx)
inter = (sy - slope * sx) / sw
# 斜率 SE
resid_ss = sum((1 / se ** 2) * (dd - (inter + slope * ga)) ** 2 for ga, dd, se, _, _ in rows)
se_slope = math.sqrt(resid_ss / (len(rows) - 2) / (sxx - sx * sx / sw))
t = slope / se_slope
p = 2 * (1 - stats.t.cdf(abs(t), len(rows) - 2))
print('  加权回归：d = {:.4f} + {:.4f} x (GA 周)'.format(inter, slope))
print('  斜率 = {:+.4f} d/周   SE = {:.4f}   t = {:.2f}   p = {:.4f}'.format(slope, se_slope, t, p))
print('  → 效应随胎龄增加的{}趋势'.format('显著' if p < 0.05 else '非显著'))
print('     （从 26 周推算到 38.5 周：Δd = {:+.3f}）'.format(slope * (38.5 - 26)))
# 剔除 <28w 层
rows2 = [r for r in rows if 'MIMIC-III <28w' not in r[3]]
sw = sx = sy = sxx = sxy = 0.0
for ga, dd, se, name, n1 in rows2:
    w = 1 / se ** 2
    sw += w; sx += w * ga; sy += w * dd; sxx += w * ga * ga; sxy += w * ga * dd
slope2 = (sw * sxy - sx * sy) / (sw * sxx - sx * sx)
inter2 = (sy - slope2 * sx) / sw
resid2 = sum((1 / se ** 2) * (dd - (inter2 + slope2 * ga)) ** 2 for ga, dd, se, _, _ in rows2)
se2 = math.sqrt(resid2 / (len(rows2) - 2) / (sxx - sx * sx / sw))
t2 = slope2 / se2
p2 = 2 * (1 - stats.t.cdf(abs(t2), len(rows2) - 2))
print('  敏感性（剔除 <28w 层）：斜率 = {:+.4f} d/周  SE={:.4f}  p = {:.4f}'.format(slope2, se2, p2))
print()
print('=' * 104); print('完成'); print('=' * 104)
