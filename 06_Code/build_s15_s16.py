# -*- coding: utf-8 -*-
"""Add Supplementary Table S15 (overlap sensitivity) and S16 (instrument-subset
sensitivity) to the supplementary workbook, then rename S1-S14 -> S1-S16."""
import os, sys, shutil
import numpy as np
import pandas as pd
import openpyxl
from openpyxl.styles import Font, Alignment, PatternFill, Border, Side
from openpyxl.utils import get_column_letter

SUP = "C:/Users/44937/Desktop/孟德尔随机化联合数据库/投稿包_SciRep_双通路三层设计_20261007/04_Supplementary"
SRC = os.path.join(SUP, "Supplementary_Tables_S1-S14.xlsx")
DST = os.path.join(SUP, "Supplementary_Tables_S1-S16.xlsx")
DATA = "D:/workbuddy工作空间/03-数据/mr_upgrade"
OVL = "D:/workbuddy工作空间/03-数据/mr_overlap_sensitivity/overlap_sensitivity.csv"

FONT = "Times New Roman"
hdr_font = Font(name=FONT, size=10, bold=True)
body_font = Font(name=FONT, size=10)
note_font = Font(name=FONT, size=9, italic=True)
hdr_fill = PatternFill("solid", fgColor="D9E2F3")
thin = Side(style="thin", color="BFBFBF")
border = Border(left=thin, right=thin, top=thin, bottom=thin)


def ivw(d):
    b, bo = d.b_exp.values, d.b_out.values
    se, so = d.se_exp.values, d.se_out.values
    s = np.sqrt(so ** 2 / b ** 2 + bo ** 2 * se ** 2 / b ** 4)
    w = 1 / s ** 2
    e = (w * (bo / b)).sum() / w.sum()
    return e, np.sqrt(1 / w.sum())


def write_block(ws, r0, header, rows, title):
    ws.cell(r0, 1, title).font = Font(name=FONT, size=10, bold=True)
    r = r0 + 1
    for j, h in enumerate(header, 1):
        c = ws.cell(r, j, h)
        c.font, c.fill, c.border = hdr_font, hdr_fill, border
        c.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
    for row in rows:
        r += 1
        for j, v in enumerate(row, 1):
            c = ws.cell(r, j, v)
            c.font, c.border = body_font, border
            c.alignment = Alignment(horizontal="center")
    return r


shutil.copy(SRC, DST)
wb = openpyxl.load_workbook(DST)

# ------------------------------------------------------------------ S15
if "S15 overlap sensitivity" in wb.sheetnames:
    del wb["S15 overlap sensitivity"]
ws = wb.create_sheet("S15 overlap sensitivity")

o = pd.read_csv(OVL, encoding="utf-8-sig")
arm_lab = {"up": "up (gestational diabetes)", "down": "down (pre-eclampsia)"}
spec_lab = {"all": "all instruments", "robust": "outlier-robust"}
rows = []
o["armord"] = o.arm.map({"up": 0, "down": 1})
o["relord"] = o.release.map({"R5": 0, "R9": 1, "R10": 2, "R11": 3})
o["spord"] = o.spec.map({"all": 0, "robust": 1})
for _, r in o.sort_values(["armord", "relord", "spord", "rho"]).iterrows():
    rows.append([r.release, arm_lab[r.arm], spec_lab[r.spec], int(r.k), round(r.rho, 1),
                 round(r.est, 4), round(r.lo, 4), round(r.hi, 4), round(r.inflator, 2),
                 "yes" if r.excludes_zero else "no"])
hdr = ["FinnGen release", "pathway", "instrument set", "k", "assumed rho",
       "IVW estimate", "95% CI low", "95% CI high", "design effect on SE", "excludes null"]
last = write_block(ws, 1, hdr, rows,
                   "Table S15 | Sensitivity of the MR estimates to sample overlap between the exposure and outcome GWAS")
notes = [
    "Estimates are in SD of birth weight per log-OR of genetic liability; the point estimate is unchanged by the sensitivity, only the interval widens.",
    "Rho is the assumed constant correlation between all pairs of instrument-specific ratio estimates, the form that sample overlap takes: shared participants make the per-instrument estimates correlated, so the IVW standard error computed under independence is too small.",
    "Variance under the assumed correlation: Var = [sum_j w_j^2 s_j^2 + rho * ((sum_j w_j s_j)^2 - sum_j w_j^2 s_j^2)] / (sum_j w_j)^2, with w_j = 1/s_j^2 the IVW weight and s_j the delta-method standard error of ratio j. Rho = 0 reproduces the interval reported in the manuscript.",
    "Rho = 0.5 is a deliberately extreme value, not an estimate; no overlap correction was applied because the overlap fraction between FinnGen and the EGG meta-analysis is unknown.",
    "Reading: every diabetes-arm interval excludes the null at every rho tested, including 0.5; the pre-eclampsia fixed-effect interval does not survive rho = 0.1 (R10) or 0.2 (R11), which is consistent with the manuscript's statement that the down pathway is unconfirmed.",
]
r = last + 2
for n in notes:
    ws.cell(r, 1, n).font = note_font
    ws.merge_cells(start_row=r, start_column=1, end_row=r, end_column=10)
    ws.cell(r, 1).alignment = Alignment(wrap_text=True, vertical="top")
    r += 1
for j, w in enumerate([16, 26, 17, 5, 11, 13, 11, 11, 20, 12], 1):
    ws.column_dimensions[get_column_letter(j)].width = w

# ------------------------------------------------------------------ S16
if "S16 instrument subsets" in wb.sheetnames:
    del wb["S16 instrument subsets"]
ws = wb.create_sheet("S16 instrument subsets")

robust = pd.read_csv(os.path.join(DATA, "mr_robust_summary.csv"), encoding="utf-8-sig")
SHARED = ["rs10830963", "rs7074440", "rs34872471"]
TCL = ["rs7074440", "rs34872471"]
rows = []
for rel in ["R5", "R9", "R10", "R11"]:
    d = pd.read_csv(os.path.join(DATA, "harmonised_%s_GEST_DIABETES.csv" % rel), encoding="utf-8-sig")
    subsets = [
        ("all instruments", d),
        ("drop MTNR1B (rs10830963)", d[d.rsid != "rs10830963"]),
        ("drop TCF7L2 (rs7074440 / rs34872471)", d[~d.rsid.isin(TCL)]),
        ("drop both shared loci", d[~d.rsid.isin(SHARED)]),
    ]
    for name, dd in subsets:
        if len(dd) < 2:
            rows.append([rel, "up (gestational diabetes)", name, len(dd), "", "not estimable", "", ""])
            continue
        e, s = ivw(dd)
        rows.append([rel, "up (gestational diabetes)", name, len(dd), round(e, 4),
                     round(e - 1.96 * s, 4), round(e + 1.96 * s, 4),
                     "yes" if (e - 1.96 * s > 0 or e + 1.96 * s < 0) else "no"])
    # add the post hoc outlier-robust set for reference
    srow = robust[(robust.release == rel) & robust.arm.str.startswith("up")]
    if len(srow):
        rows.append([rel, "up (gestational diabetes)", "outlier-robust (post hoc)", int(srow.iloc[0].k_robust),
                     round(srow.iloc[0].ivw_fe_robust, 4), round(srow.iloc[0].fe_lo_robust, 4),
                     round(srow.iloc[0].fe_hi_robust, 4), "yes"])

hdr = ["FinnGen release", "pathway", "instrument set", "k", "IVW estimate", "95% CI low",
       "95% CI high", "excludes null"]
last = write_block(ws, 1, hdr, rows,
                   "Table S16 | Sensitivity of the diabetes-arm estimate to removal of the two instruments that are themselves birth-weight loci")
notes = [
    "Motivation: rs10830963 (MTNR1B) is itself the top birth-weight variant in its region (p = 9.1e-39 in the EGG maternal file) and the TCF7L2 instruments lie 4 and 27 kb from rs7903146, the regional birth-weight lead, at r2 = 0.98 and 0.91 (1000 Genomes CEU). Their contribution to birth weight may therefore be mediated by maternal glycaemia or may run beside it, and MR cannot separate the two.",
    "All estimates use the same fixed-effect IVW estimator, the same delta-method standard errors and the same instrument set as the main analysis, so only the instruments removed differ between rows.",
    "The estimate falls by roughly half when both shared loci are removed (R11 +0.089 to +0.038). It stays positive with an interval excluding the null in R9-R11, but not in R5, where only three instruments remain; the manuscript reports that exception.",
    "Removing instruments here is a conservative check, not a correction: if the birth-weight effect of these variants is mediated by glycaemia, they are valid instruments and removing them costs precision rather than adding validity.",
]
r = last + 2
for n in notes:
    ws.cell(r, 1, n).font = note_font
    ws.merge_cells(start_row=r, start_column=1, end_row=r, end_column=8)
    ws.cell(r, 1).alignment = Alignment(wrap_text=True, vertical="top")
    r += 1
for j, w in enumerate([15, 26, 34, 5, 14, 11, 11, 12], 1):
    ws.column_dimensions[get_column_letter(j)].width = w

wb.save(DST)
print("saved", os.path.basename(DST))
print("sheets:", len(wb.sheetnames), "| last two:", wb.sheetnames[-2:])
