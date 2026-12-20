# -*- coding: utf-8 -*-
"""
第一层 MR · 第一步：FinnGen R5 暴露文件下载（断点续传）+ 全基因组显著 SNP 扫描
两条通路：GEST_DIABETES（GDM, ↑）、O15_PRE_OR_ECLAMPSIA（PE/E, ↓）
策略：curl -C - 断点续传整个 .gz（587 MB）到本地，再本地流式扫描 p<5e-8。
     若 .gz 已存在且完整（gzip -t 通过）则跳过下载。
"""
import os, sys, subprocess, gzip, time

D   = r"D:\workbuddy工作空间\03-数据\eqtl_placenta\finngen_r5"
BASE = "https://storage.googleapis.com/finngen-public-data-r5/summary_stats"
ENDPOINTS = ["GEST_DIABETES", "O15_PRE_OR_ECLAMPSIA"]
PMAX = 5e-8
os.makedirs(D, exist_ok=True)

def download(ep):
    gz  = os.path.join(D, "finngen_R5_%s.gz" % ep)
    tbi = gz + ".tbi"
    url = "%s/finngen_R5_%s.gz" % (BASE, ep)
    # tabix 索引很小，直接拉
    if not (os.path.exists(tbi) and os.path.getsize(tbi) > 1000):
        subprocess.run(["curl", "-sL", "-m", "300", "-o", tbi, url + ".tbi"],
                       check=False)
    for attempt in range(1, 9):
        # gzip 完整性测试：通过则不下载
        r = subprocess.run(["gzip", "-t", gz], capture_output=True)
        if r.returncode == 0:
            print("[%s] 文件完整，跳过下载 (%.1f MB)"
                  % (ep, os.path.getsize(gz) / 1048576), flush=True)
            return gz
        print("[%s] 第 %d 次续传下载… (当前 %.1f MB)"
              % (ep, attempt, os.path.getsize(gz) / 1048576
                 if os.path.exists(gz) else 0), flush=True)
        subprocess.run(["curl", "-sL", "-C", "-", "-m", "3600", "-o", gz, url],
                       check=False)
    r = subprocess.run(["gzip", "-t", gz], capture_output=True)
    if r.returncode != 0:
        raise RuntimeError("[%s] 8 次续传后仍不完整" % ep)
    return gz

def scan(gz, ep):
    out = os.path.join(D, "tophits_%s.tsv" % ep)
    t0 = time.time()
    n = 0
    with gzip.open(gz, "rt", encoding="utf-8", errors="replace") as fin, \
         open(out, "w", encoding="utf-8") as fo:
        header = None
        for line in fin:
            if line.startswith("#"):
                header = line.lstrip("#").rstrip("\n")
                fo.write(header + "\n")
                continue
            f = line.rstrip("\n").split("\t")
            try:
                p = float(f[6])
            except (ValueError, IndexError):
                continue
            if p < PMAX:
                fo.write(line)
                n += 1
    print("[%s] 扫描完成: %d 个 SNP p<%.0e, 耗时 %.1f 分钟"
          % (ep, n, PMAX, (time.time() - t0) / 60), flush=True)
    return n

if __name__ == "__main__":
    for ep in ENDPOINTS:
        gz = download(ep)
        scan(gz, ep)
    print("ALL DONE", flush=True)
