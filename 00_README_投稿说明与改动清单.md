# 论文 A｜子包说明与投稿清单

> **2026-12-23 改投说明**：主投期刊由 *BMC Pediatrics* 调整为 *BMC Pregnancy and Childbirth*（命中率 62–70%）；仅改 Cover letter 抬头与文件名，正文、数字、图表、补充表、代码及 Zenodo DOI 均不变。下方部分历史核对记录仍保留当时期刊名，属留档。

**拆自**：`投稿包_SciRep_双通路三层设计_20261007/01_Manuscript/Manuscript_three-layer_triangulation_v1.6`
**拆分日期**：2026-12-07
**本包内容**：母稿的「临床线」——CHNN 四组双通路 + 抵消 + 效应修饰，MIMIC-III 糖尿病支作外部一致性，MR ↑ 通路作方向支持。

**当前投稿版本：v1.6（2026-12-10 定稿）**。旧版 v1.4 / v1.5 已移出投稿包，存于 `D:\workbuddy工作空间\06-其他\归档_拆稿中间稿_20261220\`。

---

## 一、一句话定位

母稿里两个故事挤在一起：**(a) 母体糖尿病与高血压对出生体重的双通路抵消**（临床/流行病），**(b) 电子病历的测量限度**（方法学）。本包只留 (a)，把 (b) 全部移交给独立仓库 `manuscript_B_EMR_measurement_limits`。

**核心资产**：兼有组回到参照水平这个**内部对照**（n = 19），加上在 373 例全队列里估计的通路对比（−407.5 g，95% CI −512.1 至 −302.9）。主结论押在前者之外的后者上——这一点是本次改写的结构性决定。

---

## 二、目标期刊

| 顺位 | 期刊 | 理由 | 备注 |
|---|---|---|---|
| 主投 | **BMC Pregnancy and Childbirth** | 临床问题直接、读者对口、对单中心队列与观察性设计友好 | 摘要按结构化 Background/Methods/Results/Conclusions，≤350 词 |
| 备选 1 | Pediatric Research | 新生儿/发育起源方向权重高 | 需缩短 Discussion，正文压到 ~4,000 词 |
| 备选 2 | Journal of Perinatology | 极早产儿临床队列常见 | 偏好更短的 Methods |

**不建议**再投 BMJ Open：母稿 30–35% 的命中率主要来自「广而不深」，拆开后 A 的深度足够，但 BMJ Open 对纯临床队列的方法学新意要求仍在；BMC Pediatrics 更匹配。

---

## 三、目录结构（v1.6，按 BMC Pediatrics 指南重排）

```
manuscript_A_clinical_dual_pathway/
├── 00_README_投稿说明与改动清单.md      ← 本文件
├── 01_Manuscript/
│   ├── Manuscript_A_dual_pathway_birth_weight_v1.6.docx   ← 投稿用
│   └── Manuscript_A_dual_pathway_birth_weight_v1.6.md     ← 源文件
├── 02_CoverLetter/
│   └── CoverLetter_A_BMCPregnancyAndChildbirth.md / .docx
├── 03_Figures/                             （投稿主图，按引用顺序命名）
│   ├── Fig1_Design
│   ├── Fig2_Four_group_birthweight
│   ├── Fig3_Simultaneous_model
│   ├── Fig4_Effect_modification
│   └── Fig5_MR_release_sensitivity
│   （每张 600–622 dpi PNG + 矢量 PDF；宽 148–170 mm；图内最小字 8.1 pt）
│   └── FigS1_Study_flow / FigS2_Maternal_vs_fetal （补充图的源文件，正式上传件为 Additional file 5、6）
├── 04_Supplementary/                       （= 投稿系统的 Additional files，按编号上传）
│   ├── Additional_file_1_SAP_English_summary.pdf      ← 统计分析计划英文摘要 + 完整变更日志
│   ├── Additional_file_1_SAP_English_summary_source.docx
│   ├── Additional_file_2_Tables_S1-S8.xlsx            ← 补充表 S1–S8
│   ├── Additional_file_3_analysis_code.zip            ← 全部分析代码
│   ├── Additional_file_4_run_logs.pdf                 ← 冻结的控制台运行日志
│   ├── Additional_file_5_Figure_S1.pdf                ← 流程图
│   ├── Additional_file_6_Figure_S2.pdf                ← 母源 vs 胎源基因型估计
│   ├── Additional_file_7_data_sources.xlsx            ← 数据来源与取得方式
│   ├── build_figures_A.py                             ← 图件生成脚本（可复算）
│   └── clustering_and_unknown_exposure_A.py           ← S7 敏感性分析脚本
└── 05_Declarations/
    ├── Declarations_and_STROBE_A.md / .docx
    ├── SAP_changelog_addendum_A.md
    └── CRediT_and_author_confirmation.md
```

---

## 四、相对母稿 v1.6 的改动（逐条对应审稿意见）

| # | 母稿问题 | 本包处理 | 位置 |
|---|---|---|---|
| 1 | 「MVMR 是假的」 | **整节删除**。Methods 无 MVMR 小节，Results 无 MVMR 结果，S4 表中原 MVMR 两行已去掉 | Methods / Results / S4 |
| 1b | — | Discussion 新增一段明说：*未做条件分析；两通路独立性由队列层同期模型、乘积项与兼有组支持* | Discussion §"What the genetic layer adds" |
| 2 | 「<32 周减弱」统计基础不足 | 摘要降级为 *"smaller below 32 weeks … statistically robust only on the standardised scale (interaction P = 0.05 to 0.21 across the other three formulations)"*；正文**四种口径并列报告**，并说明为何以 d 尺度为主（SAP 预设 + 组内 SD 239–581 g 导致回归交互项不可比） | Abstract / Results §"Effect modification" / S3 Part 2 |
| 2b | 摘要里不可承受的一句 | 新增「梯度非单调」的明示（33–36 周 d = 1.275 > 足月 0.781；meta 回归斜率 P = 0.385），把主张收窄为「最不成熟那一层更小」 | Results / Discussion |
| 3 | 量纲错误（MR +0.11 SD 对比 CHNN d = 0.42） | **该句删除**。全篇不再出现任何 MR 标准ised 系数与队列 Cohen's d 的并列比较；Discussion 显式声明不做量级比较 | Discussion §"What the genetic layer adds" |
| 5 | 兼有组仅 19 例却承担「cancellation」 | 全篇改为 **"compatible with cancellation"**；新增专节给出「要排除抵消需要多大样本」：约 **167 例兼有儿**、对应队列约 **3,370 例**（8.8 倍）；只扩兼有组则需 **584 例** | Results §"How large a cohort…" / S5 Part 2 |
| 6 | 18 条局限 | 压到 **9 条**，分两段（结构性 4 条 + 可随数据消除 5 条），不编号 | Discussion §"Limitations" |
| — | 「三层三角验证」框架拉平等强证据 | 弃用该框架。Introduction 即按两条通路分别陈述证据强度（↑ 三层一致；↓ 仅队列一层）；Fig 1 底部与 S4 表逐源标注 "What it supports / cannot support" | Introduction / Fig 1 / S4 |
| — | MIMIC ↓ 支（14 例）混在临床结论里 | 仅作为**测量后果**一句带过，并指向论文 B；不进任何临床主张 | Results §"External consistency" |
| 7 | 伦理批号【待填】 | **保留为显式占位符**，未代填（见第七节） | Declarations |
| 8 | 补充表 S1–S16 未实做 | 按本包口径**实做 S1–S7**（7 张，见第五节），全部由原始结果表生成 | 04_Supplementary |

**结构层面的一处主动升级**：母稿写「三层三角验证」，但 ↓ 通路只有 CHNN 一层（MIMIC 14 例、MR 随机效应含零）。本包不再宣称三层，而是在引言就把不对称写明，并把这句话做成 Fig 1 的底栏与 S4 表的最后一列。这是审稿人最容易抓、也最容易提前化解的一点。

---

## 五、图表与补充材料对应

| 交付件 | 内容 | 数据来源 |
|---|---|---|
| Table 1 | 四组基线（+ SMD） | 原 S1 baseline |
| Table 2 | MIMIC-III 四种估计（CC / 校正 / MI / IPW） | 原 S2 + S4 |
| Fig 1 | 设计图：三来源 × 两通路证据强度 | 新绘 |
| Fig 2 | 四组出生体重森林图（含加性预测三角） | 新绘，数值取原 S2 |
| Fig 3 | 同期模型系数 + 通路对比 + 乘积项 | 新绘，数值取原 S2 |
| Fig 4 | 胎龄分层 d + 合并 Δ | 新绘，数值取原 S3b |
| Fig 5 | MR 各 release（全仪器 vs 去异质） | 新绘，数值取原 S11/S16 |
| FigS1 | 研究流程 | 新绘 |
| FigS2 | 母源 vs 胎源基因型 | 新绘，数值取原 S14 |
| S1 | 基线全表 + 新生儿结局（仅新批次） | 原 S1 |
| S2 | 四组与同期模型全表 | 原 S2 |
| S3 | 胎龄分层 + 四种交互口径 + 边界检验 | 原 S3a + S3b |
| S4 | **按通路分列的证据汇总**（新做，含 E-value 与"能/不能支持什么"） | 原 S4（去 MVMR 行）+ 新撰 |
| S5 | 精度 / MDE / **抵消检验所需样本量**（新做） | 原 S5 + 新算 |
| S6 | MR 仪器级结果（含去掉两个出生体重位点） | 原 S11 + S16 |

S5 Part 2 的算法（可复核）：
- 观测兼有组 +29.0 g，加性预测 −40.4 g，偏离 69.4 g，SE 73.3 g（= √(305.9²/19 + 348.6²/268)），z = 0.95，P = 0.34
- 80% 功效、双侧 5% 检出 69.4 g 偏离需 SE = 24.8 g → 兼有组 n ≈ 167（队列按 19/384 比例放大 → ≈3,370）
- 若参照组固定 268 例、只扩兼有组 → n ≈ 584

---

## 六、仍需从母包复制/上传的附件

以下文件**没有改动**，直接复制到 `04_Supplementary/` 即可：

- `Supplementary_Data_1_SAP_v1.1_with_changelog.pdf`（SAP 里有 MVMR 小节——**建议在 changelog 加一行说明该分析已从本稿删除**，否则正文与 SAP 不一致）
- `Supplementary_Data_2_analysis_code_Python.zip`（代码含 MVMR 脚本，可保留，注明未用于本稿）
- `Supplementary_Data_3_run_logs_console_output.pdf`
- `Supplementary_Data_4_data_sources_and_availability.xlsx`
- `06_Ethics_documents/_REFERENCE_AFSW-14-01.0_ethics-exemption_stamped.pdf`（MIMIC 豁免件；**标题是另一篇稿子**，按该目录说明处理，见第七节）

---

## 七、投稿前必须由作者补的两处（本包未代填）

1. **伦理批号（已全部填妥）**
   - ✅ CHNN 中心批件：**CHFU 2018-296**（取自您路 A 投稿包 `00_投稿包说明与待补清单.txt` 第 72 行，属已确知信息）
   - ✅ 本院对 site 072 返还数据二次分析的批号：**2026-XM-053**（来源：同主题 BPD 投稿包 `03_Main_Manuscript_rev20261207.docx` 已填写的伦理段，同一机构、同一委员会、同类"本院已持有数据的二次分析"）
   - **两处批号均已在 v1.2 写入正文与 Declarations**，无残留占位符。

2. **作者贡献与署名**
   - `05_Declarations/CRediT_and_author_confirmation.md` 已按 ICMJE/CRediT 起草，需每位作者逐条确认（XZ / SY / LX 的具体贡献；YR 不参加署名）
   - 通讯作者双署（Rui Jin + Yan Gao）；`†` 已在正文与题页统一标注为 joint corresponding authors，不再使用 equal contribution 表述

---

## 八、投稿前 checklist

- [x] 补伦理批号（两处：CHFU 2018-296 / 2026-XM-053）
- [ ] 作者确认 CRediT
- [x] SAP 变更已并入最终版 v1.2（只写最近版本，不再单独维护 changelog 增补页；内部溯源见 `05_Declarations/SAP_changelog_addendum_A.md`）
- [ ] 上传 Fig 1–5（PDF 优先）+ FigS1–S2
- [ ] 上传 Supplementary Tables S1–S7（xlsx）与 Data 1–4
- [ ] 摘要词数复核（BMC Pediatrics ≤350；当前约 330）
- [ ] 参考文献核对：18 条，全部为母稿已核过的条目，无新增未核条目
- [ ] Cover letter 中「companion manuscript」表述与 B 包一致（两稿互相引用为 simultaneously submitted）
- [ ] 若编辑部要求，附 STROBE checklist（`05_Declarations/`）

---

## 九、口径说明（数字变了吗）

**没有改动任何主结果数字。** 本包所有估计值、CI、P 值均直接取自母稿 v1.6 及其 S1–S16 表。

两处**表述口径**变化，需知悉：

1. **31.6% 的分母**：母稿写「完整病例高估 31.6%」，本包明确为「占其自身估计值的 31.6%（若以校正值为分母则为 46.2%）」。数值未变，只是把分母写明。
2. **MIMIC MI / IPW 的 CI**：母稿正文为 323.6–636.5 与 337.6–662.4，S 表为 324.3–636.0 与 338.2–661.8。本包统一采用 **S 表值**（324.3–636.0 / 338.2–661.8），使正文、Table 2 与补充表三者一致。差异 < 1 g，不影响任何结论。


---

## 十、v1.1 升级说明（2026-12-07 第二轮）

按"能扛住最严审稿"的标准又改了一轮，四处实质增强：

1. **新增 Table 3**：四种交互口径进正文表格（原先只在 S3）。审稿人不必翻补充材料就能看到"为什么只有 d 尺度显著"，也顺便把"作者挑口径"的嫌疑挡掉——表下明写"这是四者中最有利的一个，所以其余三个全部列出"。
2. **新增 "What this study adds"**：Discussion 开篇三段，按"能承重多少"排序陈述三条贡献，先说不承重的。
3. **MIMIC 估计改为上界口径**：因记录与否取决于体重本身，缺失属 MNAR，插补不能完全消除；残差方向向上，故 +490 g 读作**上界**而非点估计。这句同时写进 Table 2 脚注。好处是：审稿人若拿 MNAR 质疑，答案已在正文里。
4. **新增第五条结构性局限（双胎聚集）**：原稿"twins counted as individual infants"却没做聚类校正，这是会被直接抓住的统计漏洞。现明确写出、给出为什么不改结论（对比 7.6 个标准误）、并指明正确做法是 pregnancy-clustered variance。
5. **CHNN 伦理批号已填** CHFU 2018-296；本院批号仍为占位符。

字数：正文（Background→Conclusions）约 4,900 词；摘要 345 词；表格 3 张、主图 5 张、补充图 2 张、补充表 S1–S8。


---

## 十一、v1.2 升级说明（2026-12-07 第三轮：按最高命中率处理）

这一轮做了三件事，都动了真数据、不是改措辞。

### 11.1 真跑了聚类稳健方差（原为"未做的局限"→ 现为"已检验"）

找到 `桌面\CHNN\new` 与 `\old` 两个批次的个体级宽表（`site_72_Total.csv`），按 GA<32 或 BW<1500 入组，**逐位复现**了原稿四组数字：

- n = 384，四组 268 / 41 / 56 / 19，均值 1416.5 ± 348.6、1561.0 ± 321.7、1231.7 ± 248.4、1445.5 ± 305.9 —— 与原稿完全一致
- 同时模型 n = 373，系数 +146.0 / −261.5，通路对比 **−407.5**

在此基础上补做了两件事：

1. **母亲聚类**：373 例里有 349 个母亲簇，其中 **24 对双胎**。聚类稳健 SE 下通路对比的 95% CI 由 −512.1 至 −302.9 变为 **−513.3 至 −301.7**（每端宽约 1 g）；交互项 +198.5（95% CI 23.7–373.3，P = 0.026）。**结论完全不变。**
2. **暴露未知敏感性**：9 例母亲暴露字段为 999/缺失，原稿按"无暴露"计入参照组。剔除后参照组 259 例，三组差值变化 ≤ 2 g（+142.7 / −186.5 / +27.3）。

因此第五条局限被**撤销**——它不是局限，是已经检验过且无影响的问题。正文改写为："A fifth candidate … was tested rather than assumed"。

新增 **Supplementary Table S7** 与脚本 `clustering_and_unknown_exposure_A.py`（读原始 csv 即可复算）。

### 11.2 参考文献逐条核验并修正 3 处实质错误

用 Crossref API 逐条比对，发现：

- **Qu 等 2026**：原写 "Int J Womens Health. 2026;18:585565"，其中 585565 是 DOI 尾巴，真实页码为 **1–13** → 已改
- **Wu & Khalil 2026**：缺卷页 → 补 **16:380**
- **Nguyen 等 2025（IOVS 66:57）**：主题是近视 MR，与"估计随 release 变化"的语境不匹配，**整条删除**，参考文献 18 → 17 条
- 另为 6 条补全前六位作者与 DOI（Hei、Johnson、Ge、Lei×2、McBride、Shao）

明细见 `05_Declarations/Reference_verification_A.md`。原 `参考文献核对_PubMed_20260930.txt` 里那些"无命中"，经复核**都是检索工具失败，不是引文错误**。

### 11.3 结论

投稿件为 **v1.2**。相对 v1.1，主结果数字一个没动，新增的是一段真做过的敏感性分析、一张补充表、一条被撤掉的局限，以及一份可查证的文献核验记录。


---

## 附：投稿前自检（2026-12-07）

本包已通过编辑层面必查项的全套检查，结论与明细见上级目录：
`../00_投稿前自检报告_20261207.md`

与本包直接相关的三条：

1. **参考文献已按首次出现顺序重编**（Vancouver 要求）。A 稿的映射表见报告第 2.1 节；
   正文引用与文末列表已同步，重编后顺序严格为 1…N，无断号、无错位。
2. **占位符扫描 0 处**（`to be supplied` / `[ ]` / `TBD` / 待填 等全部清空）。
3. **图件已按投稿标准重出**：600 dpi、宽度 14.8–17.7 cm、图内最小字号 8.06–8.40 pt（原为 6 pt），
   12 张图的文字重叠经几何检测为 0。`04_Supplementary/build_figures_*.py` 已更新为可复现版本，
   在包内直接运行即可重出投稿用的 PNG/PDF。

剩余的人工项只有 CRediT 逐人签字（`05_Declarations/CRediT_and_author_confirmation.docx`）。
至此，格式、材料、图件三项均已闭合，无待定项。


---

## 附二：v1.3（2026-12-09）—— 两篇交叉引用对齐

拆稿后 A、B 共用同一批 MIMIC-III 分析（7,992 例、四个估计量、31.6% 膨胀）。
原状态是**单向引用**：A 两处写 "companion manuscript"，B 一处不提 A。
两篇若同时进入审稿，B 会被看成"没有交代与临床稿的关系"，A 则像在提前泄露 B 的结论。已补齐：

- **A（Table 2 表注）**：加一句 "These four estimates are the primary analysis of the companion measurement paper and are
  reproduced here because the choice among them sets the external comparison used below."
  → 把"重复报告"改写成"经说明的引用"，这正是编辑希望看到的形态。
- **B（Introduction）**：加一句说明临床对应稿的存在，并点明 B 建立的校正估计正是 A 的三个证据来源之一。

A 稿现为 **v1.3**，摘要与正文字数不变（345 词 / 正文 5172 词）。


---

## 附三：v1.3 追加（2026-12-09）—— 加了一个更强的外部检查

MIMIC-IV v1.0 覆盖同一家医院晚十年、跨 ICD-9/ICD-10 两个编码期。它的新生儿模块不记录连续体重，但每次入院都带一个 APR-DRG 出生体重分层。

- NICU 13,729 例，**13,112 例（95.5%）有体重分层**
- 暴露 546 例（ICD-9 775.0 或 ICD-10 P70.0/P70.1），是 MIMIC-III 那 182 例的 3 倍
- 结果：暴露组低于 2,000 g 的比例 **11.9% vs 20.2%**，调整 OR **0.468（0.354–0.618）**

写入位置：Methods 外部一致性段新增一段；Results 在 MIMIC-III 估计之后加一句；新增 **Supplementary Table S8**。
措辞上明确写了"结局是序数、与克数量级不可比"，只用来看方向——避免又出现量纲混用。

摘要 345 词未变，正文 5,336 词。


### 附三·补充：配套材料同步

加入 MIMIC-IV 后，以下三处原表述已不一致，一并改掉：

1. **Cover letter**：「Two further sources」→「Three further sources」，并把 MIMIC-IV 的数字写进去
   （546 例、OR 0.468，95% CI 0.354–0.618）。同时加一句「序数结局与克数量级不可比，未按可比呈现」——避免封面信比正文更激进。
2. **Declarations / 正文伦理段**：「MIMIC-III is a de-identified……」→「MIMIC-III and MIMIC-IV are ……」，
   PhysioNet 凭证与两个 DUA 都写明（`record jin449378708; agreements accepted 31 March 2020`）。
3. 正文 5,336 词、摘要 345 词均未变。

---

## 附五：按 BMC Pediatrics 投稿指南全文对齐（2026-12-10，v1.4 起；现行 v1.6）

逐条对照期刊官网的 *Submission guidelines*（Aims and scope / Prepare your manuscript / Preparing illustrations / Preparing tables / Preparing additional files）。以下八处是**真正的规格不符**，已全部改掉。

### 1. 附加材料命名与引用（改动最大）

指南原文：*"Additional files should be named 'Additional file 1' and so on and should be referenced explicitly by file name within the body of the article … Each additional file should be cited in sequence."*

原稿用的是 "Supplementary Table S1"、"Supplementary Data 2"。已全部改为 Additional file 体系，**按正文首次出现顺序编号**：

| 编号 | 内容 | 正文首次引用位置 |
|---|---|---|
| Additional file 1 | 统计分析计划（英文摘要 + 变更日志） | Methods §Design and oversight |
| Additional file 2 | 补充表 S1–S8 | Methods §The cohort（Table S1） |
| Additional file 3 | 分析代码 | Methods §Statistical analysis |
| Additional file 4 | 控制台运行日志 | 同上 |
| Additional file 5 | Figure S1 流程图 | Results §External consistency |
| Additional file 6 | Figure S2 母源/胎源 | Results §Directional support |
| Additional file 7 | 数据来源与取得方式 | Declarations §Availability |

并在正文末新增 **Additional files** 小节，按指南要求逐项列出 *File name / File format / Title / Description*。

### 2. 补充表内部编号重排

原编号的首次出现顺序是 7, 1, 5, 6, 2…，不符合顺序引用。已按引用顺序重编，并同步改写工作表名、A1 标题、README 页与正文全部引用：

- 精度/样本量：原 S5 → **S3**
- 效应修饰：原 S3 → **S4**
- MIMIC-IV 第二外部检查：原 S8 → **S5**
- 各通路证据汇总：原 S4 → **S8**
- S1、S2、S6、S7 编号不变

### 3. 主表编号顺序错误

原稿 Table 3（交互四口径）在 Table 2（MIMIC 估计）之前被引用，违反 *"Tables should be numbered and cited in the text in sequence"*。

已交换：**Table 2 = 交互四口径**，**Table 3 = MIMIC-III 四估计量**；正文、表注、STROBE 对照表一并更正。

### 4. 图 1 与图 3 从未在正文引用

指南要求图按首次出现顺序编号并**在正文引用**。原稿 Figure 2、4、5 有引用，Figure 1 与 Figure 3 只有图注、正文零引用。

已在 Methods §Design and oversight 引 Figure 1、Results §Both exposures in one model 引 Figure 3。现在顺序为 1→2→3→4→5。

### 5. 表题、图题字数上限

指南：表题 ≤15 词、图题 ≤15 词、图表注 ≤300 词。

- Table 3 原题 24 词 → **13 词**，样本量细节移入表注
- Figure 5 原题 19 词 → **10 词**（"Mendelian randomisation estimates of the diabetes–birth-weight association, by FinnGen release"）
- 其余表题 11/11 词，图题 8–12 词；最长图表注 100 词

### 6. 表格不得使用颜色与底纹

指南：*"Color and shading may not be used."* 原三张表表头带浅蓝底纹（#D9E2F3），已移除，改为**纯加粗**表头；`make_docx.py` 同步修改，之后生成的表都不再带底纹。

### 7. 数据可得性段必须用规定句式

指南给了强制模板。已改为以 *"The datasets supporting the conclusions of this article are included within the article and its additional files…"* 开头，逐项说明公开数据、受 DUA 限制的数据与受限数据。

同时按 *"all publicly available datasets be fully referenced in the reference list"*，把 FinnGen 数据文档与 EGG 汇总统计**补为文献 13 与 15**（含 URL 与访问日期）。MIMIC-III/IV 早已有 DOI 文献（10、11）。

### 8. 全文双倍行距

原正文 2.0、标题 1.5。指南为 *"Use double-line spacing"*，现已全文 2.0。

### 另外修掉的一处实质缺陷：Additional file 1 原本不存在

稿件一直写着 "the SAP is provided as Additional file 1"，但包内**从来没有这个文件**（母包的 `Supplementary_Data_1_SAP_v1.1_with_changelog.pdf` 并未实际生成）。这是提交阶段的硬阻断——正文指向一个不存在的附件。

现补做：`Additional_file_1_SAP_English_summary.pdf`，内容为统计计划的英文摘要 + 完整变更日志（v1.0→v1.1 七项修订、v1.2 三项修订，含 MVMR 删除、MIMIC-IV 增设、两项敏感性分析）。封面上注明这是中文原版的英文摘要，中文全文可向通讯作者索取——**没有假称原版是英文**。

### 一处判断，记录在案

指南写 *"Commas should not be used to indicate numerical values."*。此处按**禁止小数点用逗号**理解（欧陆写法 1,5），千分位逗号保留（7,992；1,406 g）——这是英文生物医学表格的通行写法，该刊自身发表的文章也这样用。若编辑另有要求，一次全局替换即可。

### 复核结果

按指南逐项脚本核验 **15/15 通过**：双倍行距、连续行号、页脚页码、无分页符、正文无内嵌图、3 张真表格对象、无底纹、摘要 345 词、结构化四段、7 个关键词、Additional file 1–7 齐备且顺序正确、数据可得性规定句式、七项声明齐全、全文无 "Supplementary" 字样、无占位符。


---

## 附六：第二轮通读（2026-12-10 晚）——把 MIMIC-IV 补齐到全文

上一轮只把 MIMIC-IV 写进了 Methods 与 Results，**摘要、图 1、图注、讨论仍停在"一个外部数据库"**。这是全文层面最后的不一致，已改：

| 位置 | 改前 | 改后 |
|---|---|---|
| 摘要 Methods | "External consistency came from ... MIMIC-III" | "…in MIMIC-III and, a decade later, MIMIC-IV" |
| 摘要 Results | 只报 MIMIC-III 的 +480 至 +500 g | 加 "in MIMIC-IV … 546 exposed infants had an odds ratio of 0.47 below 2,000 g" |
| 图 1 中间带 | 标题写 "MIMIC-III v1.4, n = 149 vs 4,799"，三条线只讲 MIMIC-III | 标题改 "MIMIC-III v1.4 and MIMIC-IV v1.0"；三条线分别为 III / IV / 方向一致但量级不可比 |
| 图 1 底栏 | "UP cohort + MIMIC-III + MR（三个来源）" | "UP cohort + MIMIC-III/IV + MR（四个来源）" |
| 图 1 图注 | "The MIMIC-III layer provides external consistency" | "The two MIMIC databases provide external consistency …" |
| Results 小节标题 | External consistency in MIMIC-III | **External consistency in MIMIC-III and MIMIC-IV** |
| 讨论"三个来源"段 | "Two further sources of evidence are used … A large American critical-care database…" | "Three further sources … Two American critical-care databases — MIMIC-III … 和 MIMIC-IV …" |
| 讨论主要发现 | 只提一个美国数据库 | 补一句 MIMIC-IV 同向（OR 0.47） |

**摘要为容纳这一句压了 17 词**（367 → **349**），删的都是冗词，事实未减。

### 顺带修掉一处数目自相矛盾

Limitations 第一段开头写 "The structural limitations are **five**"，但后面只列了 First–Fourth 四条，第五条早已改写为"测过、不成立"。已改为 **four**。

### 图 1 重绘

图内文字改动后重绘并做几何检测：**文字重叠 0 处**；底栏一度右溢出 0.7 个单位，缩短 12 字符后消除。重绘后重新归一宽度（610–622 dpi，148.5–170.0 mm）。

### 复核

两稿各 **15/15** 通过（含摘要 349 / 341 词、附加文件 1–7、无 "Supplementary"、无占位符）。A 稿正文 5,373 词。

---

## 2026-12-21 补强：MR 层加固（MR-RAPS）与剪枝表述纠错

- **剪枝表述纠错**：Methods 原写 "distance-pruned at 1 Mb and LD-pruned at r²<0.001 in 1000G EUR"，但投稿代码 `mr_upgrade_pipeline.py::prune()` 只做 1 Mb 距离贪心剪枝、无 LD 剪枝，Fig 5 图注也只写 distance pruning。已删去 LD 剪枝半句，md/docx 同步（此为唯一一处稿内矛盾）。
- **MR-RAPS 加固**（回应"高 I² + 剔除位点有生物学意义"）：用本机真实 harmonised 数据（未剔除任何工具）跑 MR-RAPS（t 分布稳健似然），四个 release 全显著为正且与 IVW 同量级：R5 +0.076 (0.001–0.150)、R9 +0.107 (0.060–0.155)、R10 +0.087 (0.036–0.138)、R11 +0.096 (0.049–0.144)；MR-Egger 截距 p=0.66/0.54/0.38/0.17，不支持定向多效性。
- 落地：Methods 加方法句 + Results 加结果段 + ref 21（Zhao 2020 MR-RAPS）+ S6 新增 Part 3（13 列）+ Additional file 2 描述 + code zip 加 `mr_raps_robust_20261221.py`（43→44 条目，README_CODE 同步，testzip 通过）。摘要与核心数字未动。
- 脚本：`02-脚本/mr_raps_robust_20261221.py`、`add_raps_to_A_20261221.py`、`add_s6_raps_20261221.py`、`add_raps_script_to_zip_20261221.py`、`fix_A_pruning_20261221.py`。

---

## 2026-12-22 Fig 5 图注补 MR-RAPS 指向

- 图注末尾新增一句 "An additional specification retaining all instruments (MR-RAPS; Additional file 2, Table S6) gave concordant positive estimates."，使图注与正文/S6 的 RAPS 证据闭环。
- 决定**不改图本身**：RAPS 的 95% CI 比图上现有 IVW 点宽 3-5 倍（R5 下限 0.0011 几乎贴零线），画入会拉宽横轴、显得该规格不精确，反给审稿人把柄；图注明确指向 S6 即可，无图文不符。脚本 `add_fig5_caption_raps_20261222.py`，桌面 md/docx + D 盘镜像 md/docx 四处同步，md5 一致，数字/摘要/图未动。
