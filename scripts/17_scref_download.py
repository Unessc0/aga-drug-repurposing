"""17_scref_download.py — single-cell reference: GSE212447 (Ober-Reynolds 2023, human scalp scRNA-seq), healthy only.

Downloads the per-sample 10x matrices (barcodes / features / matrix) of the 6 healthy samples
(C_PB1-3 punch biopsies, C_SD1-3 surgical discards). Alopecia areata samples are not downloaded.
Rerunnable: files already present are skipped. Writes data/raw/GSE212447/MANIFEST.tsv (file, bytes, md5).
"""
import gzip
import hashlib
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "GSE212447"
RAW.mkdir(parents=True, exist_ok=True)
HEALTHY = {"GSM6532923": "C_PB1", "GSM6532924": "C_PB2", "GSM6532925": "C_PB3",
           "GSM6532926": "C_SD1", "GSM6532927": "C_SD2", "GSM6532928": "C_SD3"}
PARTS = ["barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz"]


def md5(p: Path) -> str:
    h = hashlib.md5()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch(url: str, dest: Path) -> None:
    if dest.exists() and dest.stat().st_size > 0:
        return
    tmp = dest.with_suffix(dest.suffix + ".part")
    for i in range(4):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "aga-repurposing-research/1.0"})
            with urllib.request.urlopen(req, timeout=300) as r, open(tmp, "wb") as f:
                while chunk := r.read(1 << 20):
                    f.write(chunk)
            tmp.replace(dest)
            print(f"  got {dest.name} ({dest.stat().st_size / 1e6:.1f} MB)")
            return
        except Exception as e:  # noqa: BLE001
            print(f"  retry {i + 1} {dest.name}: {e}")
            time.sleep(5 * (i + 1))
    raise RuntimeError(f"download failed: {url}")


def main() -> None:
    rows = []
    for gsm, name in HEALTHY.items():
        for part in PARTS:
            fn = f"{gsm}_{name}_{part}"
            url = f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{gsm[:-3]}nnn/{gsm}/suppl/{fn}"
            dest = RAW / fn
            fetch(url, dest)
            # gzip integrity: a truncated download fails here
            with gzip.open(dest, "rb") as g:
                while g.read(1 << 24):
                    pass
            rows.append((fn, dest.stat().st_size, md5(dest)))
    with open(RAW / "MANIFEST.tsv", "w", newline="\n") as f:
        f.write("file\tbytes\tmd5\n")
        for r in rows:
            f.write("\t".join(map(str, r)) + "\n")
    print(f"GSE212447 healthy samples: {len(HEALTHY)} x {len(PARTS)} files OK "
          f"({sum(r[1] for r in rows) / 1e6:.0f} MB)")


if __name__ == "__main__":
    main()
