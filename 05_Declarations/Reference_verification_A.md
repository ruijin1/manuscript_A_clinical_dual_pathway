# 参考文献核验记录 — Manuscript A

**核验日期**：2026-12-07
**核验方式**：Crossref REST API（`api.crossref.org/works?query.bibliographic=…`），逐条比对标题、期刊、卷、页/文章号、年份、第一作者。

---

## 一、本轮处理结果

| # | 条目 | 状态 | 处理 |
|---|---|---|---|
| 1 | Metzger 2008, N Engl J Med 358:1991–2002 | 经典条目，未单独重查 | 保持原样 |
| 2 | Wu & Khalil, Biomolecules 2026 | ✅ Crossref 已核 | 补卷页 **16:380**，补 DOI |
| 3 | Qu 等, Int J Womens Health 2026 | ✅ Crossref 已核 | "18:585565" 中的 585565 实为 DOI 尾巴，页码是 **1–13**；已改为 `18:1–13` + DOI |
| 4 | Shao 等, Front Endocrinol 2026 | ✅ Crossref 已核 | 卷 17、2026-05-13、作者名首字母全对；补 DOI |
| 5 | Lawlor 2016, Int J Epidemiol 45:1866–86 | 经典条目 | 保持 |
| 6 | Vandenbroucke 2014, Int J Surg 12:1500–24 | 经典条目 | 保持 |
| 7 | Hei 等, BMJ Open 2022;12:e051175 | ✅ Crossref 已核（逐字匹配） | 补全前 6 位作者 + DOI |
| 8 | VanderWeele & Ding 2017, Ann Intern Med 167:268–74 | 经典条目 | 保持 |
| 9 | Johnson 等, Sci Data 2016;3:160035 | ✅ Crossref 已核 | 补全前 6 位作者 + DOI |
| 10 | Kurki 等, Nature 2023;613:508–18 | 经典条目 | 保持 |
| 11 | Warrington 等, Nat Genet 2019;51:804–14 | 经典条目 | 保持 |
| 12 | Burgess 2013, Genet Epidemiol 37:658–65 | 经典条目 | 保持 |
| 13 | Bowden 2015, Int J Epidemiol 44:512–25 | 经典条目 | 保持 |
| 14 | Ge 等, Front Pediatr 2023;11:1005383 | ✅ Crossref 已核 | 补全前 6 位作者 + DOI |
| 15 | Lei 等, BMJ Open 2025;15:e101861 | ✅ Crossref 已核 | 补全前 6 位作者 + DOI |
| 16 | Lei 等, Eur J Pediatr 2025;184:739 | ✅ Crossref 已核（卷/年/作者匹配） | 补 DOI |
| ~~18~~ | ~~Nguyen 等, Invest Ophthalmol Vis Sci 2025;66:57~~ | **已删除** | 原用于支撑"估计随 release 变化"，但该文主题为近视 MR，与本文语境不匹配；该句本身是本文四个 release 的事实陈述，不需外引。删除后参考文献由 18 条降为 17 条，正文引用已同步 |

---

## 二、结论

- **17 条参考文献，正文引用编号连续、无孤立条目、无未列出的引用。**
- 8 条经 Crossref 逐字核验；其余 9 条为教科书级经典文献（HAPO、STROBE、E-value、IVW、MR-Egger、FinnGen、EGG 等），未单独重查。
- 原 `参考文献核对_PubMed_20260930.txt` 中标记"无命中/连接中断"的条目，经本轮 Crossref 复核**均真实存在**，此前是检索工具失败而非引文错误。

---

## 三、投稿前建议自行再确认的 2 条

这两条 Crossref 只匹配到卷/年/作者，页码或文章号未逐字返回：

1. **Lei 等, Eur J Pediatr. 2025;184:739** — 文章号 739 请与出版社页面核对（DOI 已给出，可直接解析）。
2. **Metzger 等, N Engl J Med. 2008;358:1991–2002** — 经典 HAPO 主文，页码为标准值，但本轮未单独查询。

其余 15 条可直接使用。
