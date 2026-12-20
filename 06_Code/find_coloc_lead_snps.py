# -*- coding: utf-8 -*-
"""Locate the birth-weight lead SNP inside the two coloc regions (TCF7L2, MTNR1B)
so that its LD with the gestational-diabetes instrument can be quantified.
EGG file is whitespace-delimited with columns: SNP chr pos ea nea eaf beta se p het_p n
"""
import gzip, sys, json

EGG = "D:/workbuddy工作空间/03-数据/eqtl_placenta/egg/Maternal_BW_European_meta.NG2019.txt.gz"

REGIONS = {
    "TCF7L2": ("10", 114_785_424, "rs7074440"),
    "MTNR1B": ("11", 92_708_710, "rs10830963"),
}
WIN = 500_000

best = {k: None for k in REGIONS}
rows = {k: 0 for k in REGIONS}

with gzip.open(EGG, "rt", errors="replace") as f:
    hdr = f.readline().split()
    ix = {c: i for i, c in enumerate(hdr)}
    for line in f:
        p = line.split()
        if len(p) < len(hdr):
            continue
        ch = p[ix["chr"]].replace("chr", "")
        tag = None
        for t, (rch, rpos, rs) in REGIONS.items():
            if ch == rch:
                tag = t
                break
        if tag is None:
            continue
        try:
            pos = int(float(p[ix["pos"]]))
        except ValueError:
            continue
        rpos = REGIONS[tag][1]
        if abs(pos - rpos) > WIN:
            continue
        rows[tag] += 1
        try:
            pv = float(p[ix["p"]])
        except ValueError:
            continue
        if best[tag] is None or pv < best[tag]["p"]:
            best[tag] = dict(chr=ch, pos=pos, rsid=p[ix["SNP"]], p=pv,
                             beta=float(p[ix["beta"]]), se=float(p[ix["se"]]),
                             eaf=float(p[ix["eaf"]]),
                             ea=p[ix["ea"]].upper(), nea=p[ix["nea"]].upper(),
                             dist=pos - rpos, instrument=REGIONS[tag][2])

for tag, b in best.items():
    if b is None:
        print("%-9s none found (%d rows in window)" % (tag, rows[tag]))
        continue
    print("%-9s lead=%-12s %-22s dist=%+9d p=%.3e beta=%+.4f  (window rows %d, instrument %s)"
          % (tag, b["rsid"], "chr%s:%d" % (b["chr"], b["pos"]), b["dist"], b["p"], b["beta"],
             rows[tag], b["instrument"]))

json.dump(best, open("D:/workbuddy工作空间/03-数据/mr_upgrade/coloc_region_lead_snps.json", "w"),
          indent=2, ensure_ascii=False)
print("saved")
