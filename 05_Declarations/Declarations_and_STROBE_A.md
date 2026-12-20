# Declarations and STROBE checklist — Manuscript A

**Title:** Opposing maternal metabolic pathways and birth weight in extremely preterm infants: a four-group dual-pathway analysis with an internal cancellation control

---

## 1. Declarations (as they appear in the manuscript)

**Ethics approval and consent to participate.** The genetic layer used publicly available summary statistics and required no ethical approval. MIMIC-III and MIMIC-IV access was granted after completion of the PhysioNet credentialing process (record jin449378708; data use agreements accepted 31 March 2020). The Chinese Neonatal Network database was approved by the Ethics Committee of Children's Hospital of Fudan University (CHFU 2018-296), which remains in force, covers the data collection period reported here and is recognised by all participating sites; a waiver of informed consent was granted. This single-centre secondary analysis of the de-identified site-072 return was approved by the Ethics Committee of Lianyungang Maternal and Child Health Hospital (approval no. 2026-XM-053), also with a waiver of informed consent. All analyses used de-identified data.

**Consent for publication.** Not applicable.

**Availability of data and materials.** The datasets supporting the conclusions of this article are included within the article and its additional files, with the exceptions listed below. FinnGen summary statistics for `GEST_DIABETES` (releases R5, R9, R10 and R11) are available from the FinnGen documentation [13], and the EGG consortium maternal-effect birth-weight summary statistics from the Early Growth Genetics Consortium [15]; the exact file names and versions used are listed in Additional file 7. MIMIC-III v1.4 [10] and MIMIC-IV v1.0 [11] are available from PhysioNet (https://physionet.org) under data use agreements and cannot be redistributed; the item identifiers, DRG band definitions and code lists used to derive every variable are given in the analysis code (Additional file 3). The CHNN site-072 return is not publicly available; it is available from the corresponding author on reasonable request and subject to the registry's data-sharing terms. Analysis code and frozen console run logs are provided as Additional files 3 and 4.

**Competing interests.** The authors declare that they have no competing interests.

**Funding.** No specific grant from any funding agency in the public, commercial or not-for-profit sectors.

**Authors' contributions.** See `CRediT_and_author_confirmation.md`.

**Acknowledgements.** The authors thank the Chinese Neonatal Network for the return of this centre's contributed site-072 records, and the families whose de-identified records were included. The CHNN was not involved in the design, analysis, interpretation or writing of this report.

**Use of artificial intelligence.** No large language model was used to generate the data, the analyses or the conclusions. Language-editing assistance was limited to readability and did not affect the data, analyses or interpretation.

> ✅ 两处批号均已填：CHNN 登记库 **CHFU 2018-296**（复旦大学附属儿科医院伦理委员会），本院二次分析 **2026-XM-053**（连云港市妇幼保健院伦理委员会）。CTRI/ChiCTR 类注册号本稿不适用（观察性二次分析）。

---

## 2. STROBE checklist (cohort / cross-sectional components, v4)

| # | Item | Where addressed | Note |
|---|---|---|---|
| 1a | Title and abstract: design stated | Title; Abstract | "four-group dual-pathway analysis"; abstract is structured |
| 1b | Abstract: informative summary | Abstract | Background, Methods, Results, Conclusions; ~330 words |
| 2 | Background/rationale | Background ¶1–3 | Single-exposure designs cannot answer the co-exposure question |
| 3 | Objectives | Background ¶4; end of Background | Pre-stated asymmetry of evidence per pathway |
| 4 | Study design | Methods §Design and oversight | Secondary analysis of a site-level registry return + 3 external comparisons; SAP v1.1 fixed before final runs |
| 5 | Setting | Methods §The cohort | Site 072, CHNN; entry criteria <32 weeks or <1,500 g; two batches |
| 6a | Eligibility criteria | Methods §The cohort | Gestational age or birth-weight criterion; twins counted individually |
| 6b | Sources and methods of selection | Methods §The cohort; Fig S1 | Consecutive site return; no sampling |
| 7 | Variables: outcomes, exposures, confounders | Methods §Exposures, §Outcome | Outcome: birth weight (g). Exposures: structured maternal variables. Covariates: sex, GA, batch |
| 8 | Data sources and measurement | Methods §Exposures; §External consistency; §MR | Registry fields named; MIMIC item IDs and codes named; GWAS files named |
| 9 | Bias | Methods §External consistency; Discussion §Limitations | Differential recording of birth weight addressed by MI/IPW; entry criterion defined partly by outcome addressed in Discussion |
| 10 | Study size | Methods §The cohort; S3 | Fixed by the site return; precision and MDE reported rather than a power calculation |
| 11 | Quantitative variables | Methods §Statistical analysis | Continuous (g, weeks) and binary; no categorisation except GA strata, pre-specified |
| 12a | Statistical methods | Methods §Statistical analysis | Simultaneous model, pathway contrast, additivity check, product term, E-values |
| 12b | Subgroup and interaction | Methods §Statistical analysis; Results §Effect modification | Four pre-specified formulations, all reported |
| 12c | Missing data | Methods §External consistency | Complete case vs MI (M = 20) vs IPW, all reported |
| 12d | Sensitivity analyses | Results §Directional support; S6 | Outlier-robust MR; removal of two birth-weight loci |
| 13a | Participants / flow | Additional file 5: Figure S1; Table 1 | 384 infants; MIMIC 7,992 → 4,948 analysable |
| 13b | Reasons for non-participation | Additional file 5: Figure S1 | 3,044 without a recorded weight; 444 without a bandable GA |
| 14a | Descriptive data | Table 1; S1 | Four-group characteristics with SMDs |
| 14b | Missing data by group | Table 1 note; S1 | Neonatal outcomes available only in the newer batch, stated |
| 15 | Outcome data | Table 3; S2 | All four MIMIC estimators reported |
| 16a | Main results | Results §The four groups; §Both exposures in one model; Table 1, Fig 2–3 | Estimate, CI, P for every contrast |
| 16b | Category boundaries | Not applicable | Continuous outcome |
| 16c | Relative and absolute measures | Results | Effects on the gram scale; standardised differences where used |
| 17 | Other analyses | Results §Effect modification; §MR; S4, S6 | All four interaction formulations; all four releases |
| 18 | Key results | Discussion §Principal findings | |
| 19 | Limitations | Discussion §Limitations | 4 structural + 5 removable, unnumbered |
| 20 | Interpretation | Discussion §Why the internal contrast…; §What the genetic layer adds… | Explicit statement that no conditional MR was performed |
| 21 | Generalisability | Discussion §Limitations (structural ¶) | Single site; European-ancestry genetic layer |
| 22 | Funding | Declarations | None |

---

## 3. Items specific to this paper that a reviewer is likely to check

| Question | Where answered |
|---|---|
| Why is this not a three-layer triangulation? | Background ¶4; Fig 1 bottom band; S8 last column |
| Why no multivariable MR? | Discussion §"What the genetic layer adds, and what it does not", ¶4 |
| Is the genetic estimate comparable in size to the cohort estimate? | No. Stated in Abstract, Results §MR, Discussion ¶3; no cross-scale comparison appears anywhere |
| How robust is the <32-week claim? | Results §Effect modification (four formulations); Discussion §"Effect modification: a direction, not yet a precision" |
| Is cancellation demonstrated? | No — "compatible with cancellation"; S3 gives the sample size that would be required |
| Why is the co-exposed group's difference from the diabetes-only group not significant? | Results §The four groups, final sentence: stated as a power limitation, not as evidence of no difference |

---

## 4. BMC Pediatrics submission-guideline compliance (2026-12-10)

Checked against the journal's published guide. Items that needed action:

| Guideline item | State before | State now |
|---|---|---|
| Additional files must be named "Additional file 1" and cited in that name, in sequence | cited as "Supplementary Table S1", "Supplementary Data 2" | Additional files 1–7, first citations in ascending order (Methods → Results → Discussion → Declarations) |
| Additional-files list with file name, format, title, description | absent | section "Additional files" added |
| Tables must be cited in sequence | Table 3 cited before Table 2 | interaction table is Table 2, MIMIC-III table is Table 3; order of citation 1, 2, 3 |
| Figures must be cited in sequence | Figures 1 and 3 never cited in text | Figure 1 in Methods, Figure 3 in Results; order 1–5 |
| Table titles ≤15 words | Table 3 title was 24 words | 11, 11 and 13 words; the counts moved into the legend |
| Figure titles ≤15 words, legends ≤300 words | Figure 5 title was 19 words | all titles ≤12 words, all legends ≤86 words |
| Colour and shading not permitted in tables | header row shaded | shading removed; header row in bold only |
| Double line spacing | body 2.0, headings 1.5 | 2.0 throughout |
| "Availability of data and materials" in the prescribed form | free-form prose | opens with the prescribed sentence; public datasets cited with identifiers |
| Publicly available datasets referenced | FinnGen and EGG not in the reference list | added as references 13 and 15, with URL and access date |
| Figures 170 mm maximum, ≥300 dpi at final size | 151–176 mm | 148–170 mm; 600–622 dpi; smallest text 8.1 pt at 170 mm |

One judgement call recorded here: the guide says "commas should not be used to indicate numerical values". This is read as prohibiting the decimal comma, not the thousands separator, which is retained (7,992; 1,406 g) because it is standard in English-language biomedical tables and is used throughout the journal's own published articles.
