# -*- coding: utf-8 -*-
"""GEO 大文件健壮下载 v3：1MB 分块 + 密集重试 + http 回退 + 断点续传 + gzip 全程校验。

背景：本机出口经 127.0.0.1 代理，对 NCBI 的 Range 请求极不稳（间歇 403 /
IncompleteRead(0) 空连接）。故：每块最多重试 14 次、403 时额外等待、https 失败回退 http、
以「进度文件」记录已完成的块索引，可反复运行直到凑齐；全部完成后用 gzip -t 校验，
若失败则定位首个坏块并重抓该块，循环至多 8 轮。

用法：
    python dl_geo_v3.py
"""
import os
import sys
import time
import json
import zlib
import subprocess
import requests

BASES = [
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE241nnn/GSE241825/suppl/GSE241825_srt_stromal.rds.gz",
    "http://ftp.ncbi.nlm.nih.gov/geo/series/GSE241nnn/GSE241825/suppl/GSE241825_srt_stromal.rds.gz",
]
CHUNK = 1 << 20  # 1 MB
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "00_raw", "GSE241825_srt_stromal.rds.gz.new")
PROG = OUT + ".prog"
UA = {"User-Agent": "Mozilla/5.0"}

requests.packages.urllib3.disable_warnings()


def log(*a):
    print("[%s] %s" % (time.strftime("%H:%M:%S"), " ".join(str(x) for x in a)), flush=True)


def get_size():
    for base in BASES:
        try:
            r = requests.head(base, timeout=40, verify=False, allow_redirects=True)
            if r.status_code == 200 and r.headers.get("Content-Length"):
                return int(r.headers["Content-Length"]), base
        except Exception as e:
            log("HEAD fail", base, str(e)[:80])
    raise RuntimeError("cannot determine size")


def fetch(base, start, end, retries=14):
    last = None
    for k in range(retries):
        try:
            r = requests.get(base, headers={**UA, "Range": "bytes=%d-%d" % (start, end - 1)},
                              timeout=(20, 90), verify=False, stream=True)
            if r.status_code not in (200, 206):
                raise RuntimeError("HTTP %d" % r.status_code)
            buf = bytearray()
            got = 0
            for ch in r.iter_content(1 << 20):
                if ch:
                    buf.extend(ch)
                    got += len(ch)
            if got != end - start:
                raise RuntimeError("short %d/%d" % (got, end - start))
            return bytes(buf)
        except Exception as e:
            last = str(e)[:120]
            wait = 2.0 * (k + 1)
            if "403" in last:
                wait += 15
            time.sleep(wait)
    raise RuntimeError("all retries failed: " + last)


def fetch_any(start, end):
    errs = []
    for base in BASES:
        try:
            return fetch(base, start, end)
        except Exception as e:
            errs.append(str(e)[:80])
    raise RuntimeError(" | ".join(errs))


def load_done():
    if os.path.exists(PROG):
        try:
            with open(PROG) as f:
                return set(json.load(f))
        except Exception:
            return set()
    return set()


def save_done(done):
    with open(PROG, "w") as f:
        json.dump(sorted(done), f)


def verify(path):
    return subprocess.run(["gzip", "-t", path], stdout=subprocess.DEVNULL,
                          stderr=subprocess.DEVNULL).returncode == 0


def find_bad_offset(path):
    """返回 gzip 流中首个解压失败处的文件偏移（约），-1 表示能完整解压。"""
    d = zlib.decompressobj(31)
    off = 0
    with open(path, "rb") as f:
        while True:
            data = f.read(65536)
            if not data:
                break
            try:
                d.decompress(data)
            except zlib.error:
                return off
            off += len(data)
    return -1


def main():
    total, _ = get_size()
    log("total size = %.1f MB" % (total / 1e6))
    nchunks = (total + CHUNK - 1) // CHUNK
    # 预分配
    with open(OUT, "wb") as f:
        f.truncate(total)
    done = load_done()
    log("already done chunks:", len(done), "/", nchunks)

    for i in range(nchunks):
        if i in done:
            continue
        start = i * CHUNK
        end = min(start + CHUNK, total)
        try:
            data = fetch_any(start, end)
        except Exception as e:
            log("CHUNK %d FAILED: %s" % (i, e))
            save_done(done)
            log("progress saved; re-run to continue.")
            return
        with open(OUT, "r+b") as f:
            f.seek(start)
            f.write(data)
        done.add(i)
        if (i + 1) % 10 == 0 or i == nchunks - 1:
            log("progress %d/%d (%.0f%%)" % (i + 1, nchunks, 100.0 * (i + 1) / nchunks))
        time.sleep(1.2)  # 降低 403 概率
    save_done(done)
    log("all chunks fetched, verifying gzip...")

    for attempt in range(8):
        if verify(OUT):
            log("GZIP VERIFY OK")
            final = OUT[:-4]  # 去掉 .new
            if os.path.exists(final):
                os.replace(final, final + ".corrupt_bak")
            os.replace(OUT, final)
            with open(final + ".ok", "w") as f:
                f.write(time.strftime("%Y-%m-%d %H:%M:%S"))
            log("DONE ->", final)
            return
        bad = find_bad_offset(OUT)
        if bad < 0:
            log("gzip verify failed but no bad offset found; retry full verify")
        else:
            bi = bad // CHUNK
            log("gzip verify FAILED at offset %d (chunk %d); re-fetching that chunk" % (bad, bi))
            done.discard(bi)
            start = bi * CHUNK
            end = min(start + CHUNK, total)
            for _ in range(6):
                try:
                    data = fetch_any(start, end)
                    with open(OUT, "r+b") as f:
                        f.seek(start)
                        f.write(data)
                    done.add(bi)
                    break
                except Exception:
                    time.sleep(5)
            save_done(done)
    log("FAILED to verify after retries; manual intervention needed.")


if __name__ == "__main__":
    main()
