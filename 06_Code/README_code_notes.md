# 分析代码说明

**运行环境**：`C:/Users/44937/.workbuddy/binaries/python/envs/default/Scripts/python.exe`
**依赖**：numpy 2.5.2、pandas 3.0.5、scipy 1.18.1、statsmodels 0.14.6、scikit-learn 1.9.0、matplotlib 3.11.1

---

## 一、主分析链（按执行顺序）

### 第二层 · MIMIC-III

| 脚本 | 作用 |
|---|---|
| `sap_mimic_ga_probe.py` | 规模、出生体重字段（itemid 3723）、胎龄可得性核查 |
| `sap_mimic_ga_source.py` | 确立 **ICD-9 765.x 派生胎龄口径**（因 itemid 3446 是分带文本，不可用） |
| `sap_mimic_ga_stratified.py` | 按胎龄分层点估计 |
| `sap_interaction_test.py` | GA × IDM 交互 + 早产端合并 + 巨大儿率 + 并发症 |
| `sap_interaction_binary.py` | 二分交互检验（<32w vs ≥32w）+ 宽带内标准化 |
| **`sap_run_mimic_layer.py`** | **主分析**：粗模型 / 调整模型 / 分层 + **多重插补 M=20（Rubin 合并）+ IPW** |

### 第三层 · CHNN

| 脚本 | 作用 |
|---|---|
| `sap_chnn_old_pooling.py` | **两批可合并性核查**（逐变量同口径 + 实测分布对比） |
| `sap_chnn_pooled_effect.py` | 合并队列效应估计 |
| **`sap_run_chnn_layer.py`** | **主分析**：粗 / +批次 / +批次+性别+胎龄 / 胎龄作结局 + 批次效应检查 + 仅 NEW 批敏感性 + 并发症 |

### 跨层与主检验

| 脚本 | 作用 |
|---|---|
| `sap_boundary_formal_test.py` | 外推边界正式检验（层内标准化 d、跨队列合并、meta 回归） |
| **`sap_run_boundary_final.py`** | **主检验 H2**（Δ = d(≥32w) − d(<32w)）+ 内部对照 + 趋势检验 |

### 双通路

| 脚本 | 作用 |
|---|---|
| **`dual_pathway_analysis.py`** | **核心**：四组分析 + 「两者兼有」居中检验 + 对比检验 + 相加性 + E 值 + 分胎龄 + 并发症 |
| `dual_pathway_mimic_probe.py` | MIMIC-III 母亲高血压编码探测（760.0 / 642.x） |
| `dual_pathway_mimic_down_arm.py` | ↓ 臂不可测的三条证据链（编码缺 / 链接缺 / 文本缺） |
| `dual_pathway_mimic_downarm_grade.py` | ↓ 臂定级 + **28 倍查全率对比** |
| `dual_pathway_export.py` | 导出结果 CSV |

### 出表与出图

| 脚本 | 作用 |
|---|---|
| `sap_power_calcs.py` | 效力 / MDE / 多重比较阈值 |
| `sap_export_tables.py`、`sap_export_three_layer.py` | 导出结果表 |
| **`mr_dual_pathway_submission_figs.py`** | **生成 Table 1 + Figure 1–4 + 图注**（直接写入本材料包 02/03 目录） |

---

## 二、第一层 · MR（进行中）

| 脚本 | 作用 |
|---|---|
| **`finngen_r5_tophits_scan.py`** | **从 FinnGen R5 公开桶流式提取全基因组显著 SNP（工具变量）**。R5 = GRCh37，与 EGG 同版本 |
| `finngen_prom_lookup.py` | 用自实现 tabix 按 rsid 定位 FinnGen 位点 |
| `tabix_fetch_cis.py` | **自实现 tabix 查询**（本机无 tabix/pysam）：解析 `.tbi` → UCSC bins → HTTP Range 取字节 → 逐 BGZF 块解压 |
| `tabix_fetch_all.py` | 并行按区域取 cis 数据 |
| `mr_prom_cis.py`、`mr_prom_cis_r10.py`、`mr_prom_r5_vs_r10.py`、`mr_prom_multi_snp.py` | 两样本 MR 主流程（模板，改暴露/结局即可复用） |
| `coloc_prom_fast.py`、`coloc_prom_placenta.py`、`coloc_egg_fetal.py`、`coloc_egg_fetal2.py` | 共定位（coloc.abf），支持 EGG 两套 schema |

---

### MR 母体—胎儿方向对照（v1.4 新增；对应 Supplementary Table S14、Supplementary Fig. S3）

| 脚本 | 作用 |
|---|---|
| **`mr_fetal_vs_maternal.py`** | 同一批工具分别打 EGG **母体基因型**与**胎儿基因型**出生体重 GWAS，逐 release 输出 IVW、Cochran Q 与胎儿/母体比值；按 rsID + 效应等位对齐，剪枝与估计口径与主分析完全一致 |
| `bootstrap_contrast.py` | 比值以及"胎儿成分"δ = (2F − M)/1.5 的工具级 bootstrap（10,000 次） |
| `bootstrap_diff.py` | 母体 − 胎儿差值的 bootstrap（20,000 次），保留两臂共享工具带来的相关性 |
| `plot_maternal_vs_fetal.py` | 生成 Supplementary Fig. S3（17 cm / 600 dpi，PNG + PDF） |

**关键约定（必读）**：
- **结局 GWAS 不得按 p 值筛 SNP**。早期版本曾对胎儿结局误加 `p < 1e-3` 过滤，配对率由 40/40 跌至 9/40，并使胎儿侧效应向零偏（反向赢家诅咒）；已删除。
- 比值在母体估计接近零时不稳定（PE 臂 CI 可宽至 −26~5），故**主推断用母体 − 胎儿差值**，比值仅作描述。
- 母胎基因型相关 r = 0.5，纯母体效应在胎儿侧留下约一半镜像；但**渗入系数未必精确等于 0.5**（取决于该文件所用的协变量调整），因此只能把比值读作"远低于 1"，不能读作精确的母体占比。
- 脚本内 `OUT` / `EGG_F` 等路径常量按本机目录硬编码，复跑前需改为自己的路径。

---

### MR 层核查（v1.5 新增；对应 Supplementary Tables S15、S16）

| 脚本 | 作用 |
|---|---|
| **`find_coloc_lead_snps.py`** | 在工具变量两侧 ±500 kb 窗口内按 p 值定位 EGG 母体版出生体重的 top SNP，用于核对共定位输出 |
| **`dump_coloc_regions.py`** | 导出区域 top 10 SNP 及**工具变量自身**在该区域的效应，用于判断"两个独立信号"是否成立 |
| **`overlap_sensitivity.py`** | 样本重叠敏感性：假定工具间比值估计的常相关系数 ρ，按 `Var = [Σw²s² + ρ((Σws)² − Σw²s²)]/(Σw)²` 重算 IVW 区间 |
| **`build_s15_s16.py`** | 生成 Supplementary Tables S15（重叠敏感性）与 S16（工具子集敏感性） |

**为什么要有这两个核查（必读）**
- **共定位输出不可直接引用**。近似 coloc 给出 H4≈0、H3≈1，但区域数据相反：MTNR1B 上工具 rs10830963 **本身就是该区域出生体重的 top SNP**（p = 9.1e-39）；TCF7L2 上工具与区域 top SNP rs7903146 的 r² 为 **0.98（rs34872471）与 0.91（rs7074440）**（1000 Genomes CEU，Ensembl REST 查询）。故 coloc 仅作诊断、不作证据，正文相应表述已改为"两个工具本身即出生体重位点"。
- **重叠敏感性不猜比例，只给区间**。ρ 是工具间比值估计的相关系数，重叠比例未知，因此取 ρ = 0/0.1/0.2/0.3/0.5 网格；ρ = 0 精确复现主分析区间，可作自检。结论：糖尿病臂在所有 ρ（含 0.5）下均排除零；子痫前期臂在 ρ = 0.1（R10）/0.2（R11）时跨零。
- 两个脚本的 `EGG` / `OUT` / `RES` 路径常量按本机目录硬编码，复跑前需改为自己的路径。

---

## 三、已终止路线（保留以备复现与回应审稿）

| 脚本 | 已被否决的理由 |
|---|---|
| `placenta_eqtl_vs_chnn_targets.py` | 胎盘 eQTL × 25 个胎儿结局组合，H4 全部 <0.13 → 路线关闭 |
| `chnn_chorio_definition_test.py` | 绒毛膜羊膜炎"重判定"实测仅 14 例，与登记诊断近乎一致 → 选题放弃 |
| `chnn_prenatal_var_profile.py`、`chnn_missing_randomness_check.py` | 产前变量填报率与缺失随机性实测 |
| `chnn_resus_outcome_analysis.py`、`chnn_topic3_*.py` | 复苏强度选题（SMD 0.66–1.28，因果框架不成立）→ 改增量预测价值 |
| `mimiciii_check_7750.py`、`mimiciii_7750_profile.py` | 775.0 队列画像与人群匹配度 |
| `extrapolation_boundary_test.py` | 外推边界的首轮实测 |
| `pic_third_cohort_probe.py` | PIC 无母亲暴露变量 → 排除 |

---

## 四、关键约定（复跑必读）

1. **MIMIC-III 胎龄只能用 ICD-9 `765.x` 派生**：`chartevents.itemid 3446` 的 `valuenum` 全空，值是分带文本且混合孕周/校正胎龄两个概念。
2. **CHNN 两批 GA 单位不同**：NEW 是周，OLD 的 `GA` 是**天**（须改用 `GestationalAgeWeeks`）；文件编码也不同（gb18030 vs utf-8-sig）。
3. **两批不合并的对象**：BPD 分级与复苏措施；核心变量（GA / BW / 两个母亲暴露 / 性别）可合并，且批次系数实测不显著。
4. **缺失率组间差异**：MIMIC 出生体重 IDM 81.9% vs 非 IDM 61.4%（差 20.5 pp）→ 完整病例、MI、IPW **三者必须并列报告**。
5. **FinnGen 版本**：**R5 为 GRCh37，R9/R10/R11 为 GRCh38**；EGG 为 GRCh37，1000G Phase 3 为 GRCh37。因此**所有跨文件合并一律按 rsID 进行，不得按位置合并**。最初的分析只用 R5，理由是 build 与 EGG 一致；但二分类暴露的工具变量数取决于病例数，R5 的 PE 终点无全基因组显著位点（最小 p = 6.58e-8），故稿件改为 **R5/R9/R10/R11 四版本并列**，并在层内声明 build 差异与 rsID 匹配策略。脚本 `mr_upgrade_*.py` 即四版本流程。
6. **OpenGWAS 服务限制**：`/api/tophits` 与 `/api/ld/*` 返回 502 → 工具变量改走 FinnGen GCS 桶提取。**去冗余以 >1 Mb 距离剪枝（按暴露 p 贪心）为主**；LD 剪枝（r² < 0.001，10 Mb）在 1000G Phase 3 EUR 面板中**能按 rsID 匹配到的工具对子集**上执行，作为敏感性分析（Supplementary Table S13 列出未匹配的 rsID）。不得表述为"全臂已 LD 剪枝"。
7. **Python 格式化陷阱**：`'达到 1%，MDE' % x` 会报 `unsupported format character`（中文标点紧跟 `%`）→ 脚本内统一用 f-string / `.format()`。

---

*`Supplementary_Data_2` 压缩包收录 44 个 .py 脚本，即下表所列的分析链与出图脚本；本地工作目录另有 22 个未随包提供的脚本，包括已终止路线的探索脚本、tabix/1KB 取数工具、稿件排版辅助脚本与后续修订版绘图脚本（`mr_upgrade_figures_v1.1.py`）。包内脚本全部可独立复跑：第二、三层需本机 PostgreSQL 与 CHNN 原始 CSV，第一层需访问 FinnGen 公开存储桶。*
