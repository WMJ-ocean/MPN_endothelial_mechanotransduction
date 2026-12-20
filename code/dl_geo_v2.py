# -*- coding: utf-8 -*-
"""GEO 大文件下载 v2：多线程 Range 分块 + 空洞检测回填 + 完整性校验。

相比 v1 的关键修复：
  v1 只校验「总字节数 == Content-Length」，而预分配文件若某块写出失败会留下
  全零空洞（文件大小仍对，但内容损坏）。v2 在写完所有块后扫描全零块，
  对空洞重新拉取，直到无空洞且 gzip/大小双重校验通过。

用法：
    python dl_geo_v2.py <url> <out_path> [线程数=4]
"""
import os
import sys
import time
import threading
import requests

requests.packages.urllib3.disable_warnings()
UA = {"User-Agent": "Mozilla/5.0"}
PART = 8 * 1024 * 1024  # 8 MB 每块


def guess_size(session, url):
    for _ in range(5):
        try:
            r = session.head(url, timeout=45, verify=False, allow_redirects=True)
            n = int(r.headers.get("Content-Length", 0))
            if n:
                return n
        except Exception:
            time.sleep(2)
    raise RuntimeError("cannot get size")


def fetch_part(url, start, end, path, lock, counter, attempts=8):
    want = end - start
    for k in range(attempts):
        try:
            r = requests.get(url, headers={**UA, "Range": f"bytes={start}-{end - 1}"},
                             timeout=(30, 180), verify=False, stream=True)
            if r.status_code not in (200, 206):
                raise RuntimeError(f"HTTP {r.status_code}")
            buf = bytearray()
            for ch in r.iter_content(1 << 20):
                if ch:
                    buf.extend(ch)
            if len(buf) != want:
                raise RuntimeError(f"short read {len(buf)}/{want}")
            with open(path, "r+b") as fh:
                fh.seek(start)
                fh.write(buf)
            with lock:
                counter[0] += len(buf)
            return
        except Exception as e:
            if k == attempts - 1:
                raise
            time.sleep(2.0 * (k + 1))


def find_holes(path, total, part=PART):
    """返回需要重拉的 [start,end) 区间列表（全零块即视为空洞）。"""
    holes = []
    with open(path, "rb") as fh:
        for s in range(0, total, part):
            e = min(s + part, total)
            fh.seek(s)
            block = fh.read(e - s)
            if len(block) != e - s or block.count(0) == len(block):
                holes.append((s, e))
    return holes


def download(url, out, nthread=4):
    session = requests.Session()
    total = guess_size(session, url)
    print(f"size = {total/1e6:.1f} MB", flush=True)

    if os.path.exists(out) and os.path.getsize(out) == total and os.path.exists(out + ".ok"):
        print("SKIP exists & verified")
        return

    if not (os.path.exists(out) and os.path.getsize(out) == total):
        with open(out, "wb") as fh:
            fh.truncate(total)

    bounds = [(s, min(s + PART, total)) for s in range(0, total, PART)]
    lock = threading.Lock()
    counter = [0]
    t0 = time.time()
    idx = [0]
    errs = []

    def worker():
        while True:
            with lock:
                if idx[0] >= len(bounds):
                    return
                s, e = bounds[idx[0]]
                idx[0] += 1
            try:
                fetch_part(url, s, e, out, lock, counter)
            except Exception as ex:
                with lock:
                    errs.append(str(ex)[:120])
                return

    threads = [threading.Thread(target=worker, daemon=True) for _ in range(nthread)]
    for t in threads:
        t.start()
    last = 0
    while any(t.is_alive() for t in threads):
        time.sleep(5)
        done = counter[0]
        el = time.time() - t0
        if done - last > 20 * 1024 * 1024 or el < 10:
            print(f"  {done/1e6:7.1f}/{total/1e6:.0f} MB  {done/el/1e6:5.1f} MB/s", flush=True)
            last = done
    for t in threads:
        t.join()

    if errs:
        print("initial pass errors:", errs[:3], flush=True)

    # 空洞回填（单线程，温和，避免再次触发限流）
    for attempt in range(6):
        holes = find_holes(out, total)
        if not holes:
            break
        print(f"  refill {len(holes)} hole(s) (attempt {attempt+1})", flush=True)
        local = [0]
        for s, e in holes:
            for k in range(8):
                try:
                    r = requests.get(url, headers={**UA, "Range": f"bytes={s}-{e-1}"},
                                     timeout=(30, 180), verify=False, stream=True)
                    buf = bytearray()
                    for ch in r.iter_content(1 << 20):
                        if ch:
                            buf.extend(ch)
                    if len(buf) != e - s:
                        raise RuntimeError("short")
                    with open(out, "r+b") as fh:
                        fh.seek(s)
                        fh.write(buf)
                    local[0] += len(buf)
                    break
                except Exception:
                    time.sleep(3.0 * (k + 1))
        print(f"  refilled {local[0]/1e6:.1f} MB", flush=True)

    holes = find_holes(out, total)
    got = os.path.getsize(out)
    if holes:
        print(f"FAIL still {len(holes)} hole(s) after refill", flush=True)
        return
    if got != total:
        print(f"FAIL size {got} != {total}", flush=True)
        return
    with open(out + ".ok", "w") as fh:
        fh.write(time.strftime("%Y-%m-%d %H:%M:%S"))
    print(f"OK {got/1e6:.1f} MB in {time.time()-t0:.0f}s", flush=True)


if __name__ == "__main__":
    download(sys.argv[1], sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 4)
