"""01_download.py — fetch all raw public data for phase 1 into data/raw/.

Rerunnable: files already present are skipped. Writes data/raw/MANIFEST.tsv
(file, bytes, md5) so later runs can confirm the inputs did not change.

Datasets (see RESEARCH_LOG.md for why these were chosen):
  GSE36169  Garza 2012, Affymetrix HG-U133A (GPL96), CEL files
  GSE90594  Michel 2017, Agilent G3 v2 (GPL17077), Feature Extraction txt files
  GSE78722  Agilent G3 v2 (GPL17077), Feature Extraction txt files
Also:
  GPL17077 platform table (probe -> gene symbol / Entrez ID for the Agilent arrays)
  LINCS L1000 gene info (GSE92742) — which genes CLUE can actually use in a query
"""
import gzip
import hashlib
import shutil
import sys
import tarfile
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
GEO = "https://ftp.ncbi.nlm.nih.gov/geo"


def series_url(gse: str, sub: str, fname: str) -> str:
    return f"{GEO}/series/{gse[:-3]}nnn/{gse}/{sub}/{fname}"


DOWNLOADS = [
    # (local path relative to data/raw, url)
    ("GSE36169/GSE36169_series_matrix.txt.gz", series_url("GSE36169", "matrix", "GSE36169_series_matrix.txt.gz")),
    ("GSE36169/GSE36169_RAW.tar", series_url("GSE36169", "suppl", "GSE36169_RAW.tar")),
    ("GSE90594/GSE90594_series_matrix.txt.gz", series_url("GSE90594", "matrix", "GSE90594_series_matrix.txt.gz")),
    ("GSE90594/GSE90594_RAW.tar", series_url("GSE90594", "suppl", "GSE90594_RAW.tar")),
    ("GSE78722/GSE78722_series_matrix.txt.gz", series_url("GSE78722", "matrix", "GSE78722_series_matrix.txt.gz")),
    ("GSE78722/GSE78722_RAW.tar", series_url("GSE78722", "suppl", "GSE78722_RAW.tar")),
    # platform record only: the FTP "family" SOFT bundles every sample ever run on GPL17077 (3.6 GB)
    ("GPL17077/GPL17077_platform.txt",
     "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL17077&targ=self&form=text&view=data"),
    ("LINCS/GSE92742_Broad_LINCS_gene_info.txt.gz",
     series_url("GSE92742", "suppl", "GSE92742_Broad_LINCS_gene_info.txt.gz")),
]


def md5(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch(rel: str, url: str) -> Path:
    dest = RAW / rel
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        print(f"[skip] {rel}")
        return dest
    print(f"[get ] {url}")
    tmp = dest.with_suffix(dest.suffix + ".part")
    with urllib.request.urlopen(url) as r, open(tmp, "wb") as f:
        shutil.copyfileobj(r, f)
    tmp.rename(dest)
    return dest


def extract_tar(tar_path: Path) -> None:
    """Extract into raw_files/; a member is (re)extracted unless an identical-size copy exists."""
    out = tar_path.parent / "raw_files"
    out.mkdir(exist_ok=True)
    n_new = 0
    with tarfile.open(tar_path) as t:
        for m in t.getmembers():
            # only plain files, no paths: guards against path traversal in archives
            if not m.isfile() or Path(m.name).name != m.name:
                print(f"  refusing tar member {m.name!r}")
                continue
            dest = out / m.name
            if dest.exists() and dest.stat().st_size == m.size:
                continue
            t.extract(m, out, filter="data")
            n_new += 1
    for f in out.glob("*.gz"):  # every extracted file must decompress cleanly
        with gzip.open(f) as g:
            while g.read(1 << 20):
                pass
    print(f"[ok  ] {tar_path.name}: {len(list(out.iterdir()))} files ({n_new} newly extracted), all gz intact")


def main() -> int:
    rows = []
    for rel, url in DOWNLOADS:
        try:
            p = fetch(rel, url)
        except Exception as e:  # report, never silently continue
            print(f"[FAIL] {rel}: {e}", file=sys.stderr)
            return 1
        if p.suffix == ".gz":
            with gzip.open(p) as g:  # integrity check: must decompress
                while g.read(1 << 20):
                    pass
        if p.suffix == ".tar":
            extract_tar(p)
        rows.append((rel, p.stat().st_size, md5(p)))
    with open(RAW / "MANIFEST.tsv", "w", newline="\n") as f:
        f.write("file\tbytes\tmd5\n")
        for r in rows:
            f.write("\t".join(map(str, r)) + "\n")
    print("all downloads OK; manifest written")
    return 0


if __name__ == "__main__":
    sys.exit(main())
