# SAP 增补记录（Change Log Addendum）— Manuscript A

**适用文件**：`Supplementary_Data_1_SAP_v1.1_with_changelog.pdf`
**增补日期**：2026-12-07
**用途**：把本页内容作为新的一行追加到 SAP v1.1 的 changelog 表中，使正文与 SAP 保持一致。**不改动 SAP 原有内容。**

---

## 增补条目（可直接粘贴）

| 版本 | 日期 | 变更内容 | 理由 | 对结果的影响 |
|---|---|---|---|---|
| v1.2 | 2026-12-07 | **删除第 1 层（MR）中的多变量孟德尔随机化（MVMR）分析及其全部结果**；正文 Methods、Results、Supplementary Table S4 中原有 MVMR 行一并移除 | 原分析将跨易感性关联设为 0 且不设截距，其系数与单变量 IVW 完全相同、标准误被残差方差放大约 3–4 倍，不能回答"控制另一条暴露后效应还剩多少"，以 MVMR 名义报告会被判定为方法学误用 | 主结果（通路对比 −407.5 g、四组差值、MIMIC 外部一致性、MR 方向支持）**均不受影响**，MVMR 结果从未进入任何主结论或摘要 |
| v1.2 | 2026-12-07 | 新增敏感性分析：① 剔除 9 例母亲暴露字段缺失/未知者；② 按母亲聚类的稳健标准误（349 簇，24 对双胎） | 双胎按个体计入，需检验非独立性是否影响推断 | 四组差值变化 ≤ 2 g；通路对比 95% CI 由 −512.1 至 −302.9 变为 −513.3 至 −301.7；交互项 P = 0.031 → 0.026。**结论不变**（见 Supplementary Table S7） |
| v1.2 | 2026-12-07 | 明确 9 例暴露未知者在四组比较中计入参照组、在同期模型中剔除（模型 n = 373） | 原 SAP 未规定未知暴露的处理方式 | 参照组 268 例（含 9 例未知）；剔除后 259 例，结果不变 |

---

## 一句话说明（供 cover letter 或 response letter 使用）

> The analysis plan was amended once, before submission, to remove a multivariable Mendelian randomisation step that could not deliver a conditional estimate with the available data; the amendment affects no reported result, and the amendment itself is recorded in the plan's change log.

---

## 检查清单

- [ ] 把上表三行追加到 SAP v1.1 的 changelog 表末
- [ ] 重新导出 PDF，替换 `Supplementary_Data_1_SAP_v1.1_with_changelog.pdf`
- [ ] 确认导出后的 PDF 中 changelog 最后三行日期为 2026-12-07
- [ ] 若期刊要求上传"原始 SAP + 修订版"，则两份都传，并在 cover letter 中提一句
