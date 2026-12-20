# -*- coding: utf-8 -*-
"""Dump the top birth-weight variants in the two coloc regions, plus the instrument's
own birth-weight statistics, so that the 'two distinct signals' claim can be checked
against the regional data rather than against the coloc posterior alone."""
import gzip, sys, json
import numpy as np

EGG = "D:/workbuddy工作空间/03-数据/eqtl_placenta/egg/Maternal_BW_European_meta.NG2019.txt.gz"

REGIONS = {
    "TCF7L2": dict(ch="10", pos=114_785_424, instrument="rs7074440"),
    "MTNR1B": dict(ch="11", pos=92_708_710,  instrument="rs10830963"),
}
WIN = 500_000

recs = {k: [] for k in REGIONS}
with gzip.open(EGG, "rt", errors="replace") as f:
    hdr = f.readline().split()
    ix = {c: i for i, c in enumerate(hdr)}
    for line in f:
        p = line.split()
        if len(p) < len(hdr):
            continue
        ch = p[ix["chr"]].replace("chr", "")
        tag = next((t for t, r in REGIONS.items() if r["ch"] == ch), None)
        if tag is None:
            continue
        try:
            pos = int(float(p[ix["pos"]]))
        except ValueError:
            continue
        r = REGIONS[tag]
        if abs(pos - r["pos"]) > WIN:
            continue
        try:
            recs[tag].append((float(p[ix["p"]]), p[ix["SNP"]], pos,
                              float(p[ix["beta"]]), float(p[ix["se"]]), p[ix["ea"]], p[ix["nea"]]))
        except ValueError:
            continue

out = {}
for tag, rs in recs.items():
    rs.sort()
    inst = REGIONS[tag]["instrument"]
    own = [r for r in rs if r[1] == inst]
    print("=" * 78)
    print("%s   instrument %s   variants in window: %d" % (tag, inst, len(rs)))
    print("  top 8 by p:")
    for p, snp, pos, b, se, ea, nea in rs[:8]:
        mark = "  <-- INSTRUMENT" if snp == inst else ""
        print("    %-12s %10d  p=%.3e  beta=%+.4f (se %.4f)  %s/%s  z=%+.1f%s"
              % (snp, pos, p, b, se, ea, nea, b / se, mark))
    if own:
        p, snp, pos, b, se, ea, nea = own[0]
        print("  instrument itself: p=%.3e  beta=%+.4f (se %.4f)  z=%+.1f  alleles %s/%s"
              % (p, b, se, b / se, ea, nea))
    else:
        print("  instrument itself: NOT PRESENT in this window")
    out[tag] = dict(instrument=inst, n=len(rs),
                    top=[dict(snp=s[1], pos=s[2], p=s[0], beta=s[3], se=s[4], ea=s[5], nea=s[6])
                         for s in rs[:10]],
                    instrument_stat=(None if not own else
                                     dict(snp=own[0][1], pos=own[0][2], p=own[0][0],
                                          beta=own[0][3], se=own[0][4], ea=own[0][5], nea=own[0][6])))
    print()

json.dump(out, open("D:/workbuddy工作空间/03-数据/mr_upgrade/coloc_region_detail.json", "w"),
          indent=2, ensure_ascii=False)
print("saved coloc_region_detail.json")
