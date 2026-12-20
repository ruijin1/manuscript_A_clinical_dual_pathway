# -*- coding: utf-8 -*-
"""B5 第一步：下载 FinnGen R9/R10/R11 两个终点的全量汇总统计（断点续传 + 完整性校验）。
只下这两个终点（每文件约 760-814 MB），不是整套 release。
"""
import os, subprocess, sys, time

D = r"D:\workbuddy工作空间\03-数据\finngen_upgrade"
os.makedirs(D, exist_ok=True)
RELEASES = ["r9", "r10", "r11"]
ENDPOINTS = ["GEST_DIABETES", "O15_PRE_OR_ECLAMPSIA"]


def ok(gz):
    if not os.path.exists(gz) or os.path.getsize(gz) < 1048576:
        return False
    return subprocess.run(["gzip", "-t", gz], capture_output=True).returncode == 0


def fetch(rel, ep):
    R = rel.upper()
    gz = os.path.join(D, f"finngen_{R}_{ep}.gz")
    url = f"https://storage.googleapis.com/finngen-public-data-{rel}/summary_stats/finngen_{R}_{ep}.gz"
    if ok(gz):
        print(f"[{R} {ep}] 已完整，跳过 ({os.path.getsize(gz)/1048576:.0f} MB)", flush=True)
        return gz
    for attempt in range(1, 21):
        cur = os.path.getsize(gz) / 1048576 if os.path.exists(gz) else 0
        print(f"[{R} {ep}] 第 {attempt} 次续传（当前 {cur:.0f} MB）", flush=True)
        subprocess.run(["curl", "-sL", "-C", "-", "-m", "3600", "-o", gz, url], check=False)
        if ok(gz):
            print(f"[{R} {ep}] 完成 ({os.path.getsize(gz)/1048576:.0f} MB)", flush=True)
            return gz
        time.sleep(2)
    raise RuntimeError(f"[{R} {ep}] 续传 20 次仍未通过完整性校验")


if __name__ == "__main__":
    t0 = time.time()
    for rel in RELEASES:
        for ep in ENDPOINTS:
            try:
                fetch(rel, ep)
            except Exception as e:
                print("FAILED:", e, flush=True)
    print(f"ALL DONE in {(time.time()-t0)/60:.1f} min", flush=True)
