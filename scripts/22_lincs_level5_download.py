"""22_lincs_level5_download.py — download LINCS L1000 Level 5 signatures (GSE92742 + GSE70138) for local WTCS.

Big files (~25 GB compressed, ~29 GB unpacked) go to data/raw/LINCS/level5/. If the system drive is short on
space, make that folder a junction/symlink to a larger drive first (on this machine it points to D:).
Download: parallel HTTP Range segments (GEO allows ~2 MB/s per connection), resumable (finished segments are
kept). The segments are streamed through SHA-512 (checked against GEO's SHA512SUMS) and gunzip into .gctx;
the .gctx is opened with h5py to check its shape; then the segments are deleted.

Output: data/raw/LINCS/{sig_info, sig_metrics, SHA512SUMS} files, data/raw/LINCS/level5/*.gctx, MANIFEST.tsv
Usage : python scripts/22_lincs_level5_download.py [--workers 8]
"""
import argparse
import gzip
import hashlib
import shutil
import sys
import threading
import time
import urllib.request
import zlib
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

import h5py

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "LINCS"
BIG = RAW / "level5"
GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series"
D92, D70 = f"{GEO}/GSE92nnn/GSE92742/suppl", f"{GEO}/GSE70nnn/GSE70138/suppl"
SMALL = [
    f"{D92}/GSE92742_Broad_LINCS_sig_info.txt.gz", f"{D92}/GSE92742_Broad_LINCS_sig_metrics.txt.gz",
    f"{D92}/GSE92742_SHA512SUMS.txt.gz",
    f"{D70}/GSE70138_Broad_LINCS_sig_info_2017-03-06.txt.gz",
    f"{D70}/GSE70138_Broad_LINCS_sig_metrics_2017-03-06.txt.gz",
    f"{D70}/GSE70138_Broad_LINCS_gene_info_2017-03-06.txt.gz", f"{D70}/GSE70138_SHA512SUMS.txt.gz",
]
BIGFILES = [  # (url, expected matrix shape: signatures x genes)
    (f"{D70}/GSE70138_Broad_LINCS_Level5_COMPZ_n118050x12328_2017-03-06.gctx.gz", (118050, 12328)),
    (f"{D92}/GSE92742_Broad_LINCS_Level5_COMPZ.MODZ_n473647x12328.gctx.gz", (473647, 12328)),
]
SEG = 64 * 2**20
UA = {"User-Agent": "aga-repurposing/1.0"}
LOCK = threading.Lock()


def log(msg: str) -> None:
    with LOCK:
        print(f"{datetime.now():%H:%M:%S} {msg}", flush=True)


def get(url: str, dest: Path) -> None:
    if dest.exists():
        return
    with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=300) as r, \
            open(dest.with_suffix(".tmp"), "wb") as f:
        shutil.copyfileobj(r, f)
    dest.with_suffix(".tmp").replace(dest)


def size_of(url: str) -> int:
    req = urllib.request.Request(url, method="HEAD", headers=UA)
    with urllib.request.urlopen(req, timeout=60) as r:
        return int(r.headers["Content-Length"])


def fetch_segment(url: str, part: Path, start: int, end: int) -> int:
    want = end - start + 1
    if part.exists() and part.stat().st_size == want:
        return 0
    for attempt in range(8):
        try:
            req = urllib.request.Request(url, headers={**UA, "Range": f"bytes={start}-{end}"})
            tmp = part.with_suffix(".tmp")
            with urllib.request.urlopen(req, timeout=120) as r, open(tmp, "wb") as f:
                if r.status != 206:
                    raise IOError(f"expected 206, got {r.status}")
                shutil.copyfileobj(r, f, 2**20)
            if tmp.stat().st_size != want:
                raise IOError(f"short segment {tmp.stat().st_size} != {want}")
            tmp.replace(part)
            return want
        except Exception as e:  # noqa: BLE001 — retried, then raised
            log(f"  retry {part.name} ({attempt + 1}/8): {e}")
            time.sleep(min(60, 5 * 2**attempt))
    raise IOError(f"segment failed: {part.name}")


def expected_sha(name: str) -> str:
    for f in RAW.glob("*_SHA512SUMS.txt.gz"):
        for line in gzip.open(f, "rt"):
            parts = line.split()
            if len(parts) == 2 and parts[1].lstrip("*") == name:
                return parts[0].lower()
    raise KeyError(f"{name} not in SHA512SUMS")


def assemble(name: str, parts: list[Path], gctx: Path, shape: tuple[int, int]) -> dict:
    """Stream segments -> SHA-512 + gunzip -> .gctx; check hash and matrix shape."""
    sha, dec, n_gz, n_out = hashlib.sha512(), zlib.decompressobj(16 + zlib.MAX_WBITS), 0, 0
    tmp = gctx.with_suffix(".gctx.tmp")
    with open(tmp, "wb") as out:
        for p in parts:
            with open(p, "rb") as f:
                while buf := f.read(2**24):
                    sha.update(buf)
                    n_gz += len(buf)
                    while buf:
                        chunk = dec.decompress(buf)
                        out.write(chunk)
                        n_out += len(chunk)
                        buf = b""
                        if dec.eof and dec.unused_data:  # multi-member gzip
                            buf, dec = dec.unused_data, zlib.decompressobj(16 + zlib.MAX_WBITS)
        out.write(dec.flush())
    digest = sha.hexdigest()
    if digest != expected_sha(name):
        tmp.unlink()
        raise IOError(f"SHA-512 mismatch for {name}")
    with h5py.File(tmp, "r") as h:
        got = h["0/DATA/0/matrix"].shape
    if tuple(got) != shape:
        raise IOError(f"{name}: matrix shape {got} != {shape}")
    tmp.replace(gctx)
    return {"file": name, "gz_bytes": n_gz, "gctx_bytes": gctx.stat().st_size, "sha512_gz": digest,
            "matrix_shape": f"{shape[0]}x{shape[1]}", "verified": "SHA512SUMS+h5py shape"}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()
    BIG.mkdir(parents=True, exist_ok=True)
    for url in SMALL:
        get(url, RAW / url.rsplit("/", 1)[1])
    log("small files ok")
    manifest = BIG / "MANIFEST.tsv"
    rows = []
    for url, shape in BIGFILES:
        name = url.rsplit("/", 1)[1]
        gctx = BIG / name.removesuffix(".gz")
        if gctx.exists():
            log(f"{gctx.name} present, skipping")
            continue
        total = size_of(url)
        segdir = BIG / (name + ".parts")
        segdir.mkdir(exist_ok=True)
        jobs = [(i, s, min(s + SEG, total) - 1) for i, s in enumerate(range(0, total, SEG))]
        parts = [segdir / f"{i:05d}.bin" for i, _, _ in jobs]
        log(f"{name}: {total / 1e9:.2f} GB in {len(jobs)} segments, {args.workers} connections")
        t0, done = time.time(), 0
        with ThreadPoolExecutor(args.workers) as ex:
            futs = [ex.submit(fetch_segment, url, parts[i], s, e) for i, s, e in jobs]
            for k, fut in enumerate(as_completed(futs), 1):
                done += fut.result()
                if k % 10 == 0 or k == len(futs):
                    rate = done / max(time.time() - t0, 1) / 1e6
                    log(f"  {name}: {k}/{len(futs)} segments, {rate:.1f} MB/s this run")
        log(f"{name}: assembling + verifying")
        row = assemble(name, parts, gctx, shape)
        row.update(url=url, downloaded_utc=datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%MZ"))
        rows.append(row)
        shutil.rmtree(segdir)
        log(f"{name}: ok ({row['gctx_bytes'] / 1e9:.1f} GB unpacked)")
    if rows:
        import pandas as pd
        old = pd.read_csv(manifest, sep="\t") if manifest.exists() else None
        new = pd.DataFrame(rows)
        (new if old is None else pd.concat([old, new])).to_csv(manifest, sep="\t", index=False)
    log("done")


if __name__ == "__main__":
    sys.exit(main())
