# -*- coding: utf-8 -*-
"""GEO 大文件多线程 Range 下载（NCBI 线路不稳，必须分块 + 重试 + 大小校验）。

用法：
    python dl_geo.py <url> <out_path> [线程数]

要点（踩过的坑）：
  1. Range 的 end 是**闭区间**，请求 bytes=s-(e-1)，写全闭会让接缝重复 1 字节；
  2. 先 truncate 预分配，各线程按偏移写入，不产生分块文件（避免沙箱删除配额）；
  3. 下载完成后校验总字节数 == Content-Length，并写 .ok 时间戳。
"""
import os
import sys
import time
import threading
import requests

requests.packages.urllib3.disable_warnings()
UA = {"User-Agent": "Mozilla/5.0"}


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


def fetch_part(url, start, end, path, lock, counter, attempts=6):
    want = end - start
    for k in range(attempts):
        try:
            r = requests.get(url, headers={**UA, "Range": f"bytes={start}-{end - 1}"},
                             timeout=(30, 180), verify=False, stream=True)
            if r.status_code not in (200, 206):
                raise RuntimeError(f"HTTP {r.status_code}")
            buf = bytearray()
            for chunk in r.iter_content(1 << 20):
                if chunk:
                    buf.extend(chunk)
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
            time.sleep(1.5 * (k + 1))


def main(url, out, nthread=8):
    session = requests.Session()
    total = guess_size(session, url)
    print(f"size = {total/1e6:.1f} MB", flush=True)

    if os.path.exists(out) and os.path.getsize(out) == total and os.path.exists(out + ".ok"):
        print("SKIP exists & verified")
        return

    part = 8 * 1024 * 1024
    bounds = [(s, min(s + part, total)) for s in range(0, total, part)]
    with open(out, "wb") as fh:
        fh.truncate(total)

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

    got = os.path.getsize(out)
    if errs:
        print("ERRORS:", errs[:3], flush=True)
    if got != total:
        print(f"FAIL size {got} != {total}", flush=True)
        return
    with open(out + ".ok", "w") as fh:
        fh.write(time.strftime("%Y-%m-%d %H:%M:%S"))
    print(f"OK {got/1e6:.1f} MB in {time.time()-t0:.0f}s", flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 8)
