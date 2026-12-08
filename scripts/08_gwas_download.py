"""08_gwas_download.py — fetch raw data for phase 2 (GWAS) into data/raw/. Rerunnable; uses caches.

1. GWAS Catalog (REST API v2): every study under the traits
     EFO_0007825 "balding measurement" and MONDO_0005339 "androgenetic alopecia",
   plus Hagenaars 2017 (GCST006661), which the Catalog files under the broad trait "alopecia"
   (that trait also holds alopecia areata, an unrelated autoimmune disease, so it is not taken whole).
   Studies of CNVs, structural variants or gene-based tests are dropped (not SNP associations).
   -> data/raw/GWAS/studies.json, data/raw/GWAS/associations.json
2. GENCODE release 46 gene annotation (GRCh38) + Ensembl->Entrez map -> data/raw/GENCODE/
3. GTEx v10 significant single-tissue eQTLs for every genome-wide significant SNP (p < 5e-8)
   -> data/raw/GTEx/eqtl_cache.jsonl (one line per SNP; resumable)
"""
import json
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
GWAS_API = "https://www.ebi.ac.uk/gwas/rest/api/v2"
GTEX_API = "https://gtexportal.org/api/v2"
TRAITS = ["EFO_0007825", "MONDO_0005339"]
EXTRA_STUDIES = ["GCST006661"]  # Hagenaars 2017
EXCLUDE = re.compile(r"CNV|structural variant|gene-based|\(Gene", re.I)
P_GWS = 5e-8
GENCODE = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46"
GENCODE_FILES = ["gencode.v46.basic.annotation.gtf.gz", "gencode.v46.metadata.EntrezGene.gz"]


def get_json(url: str, tries: int = 6):
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return json.load(r)
        except urllib.error.HTTPError as e:
            if e.code in (429, 500, 502, 503, 504) and i < tries - 1:
                time.sleep(2 ** i)
                continue
            raise
        except (urllib.error.URLError, TimeoutError):
            if i < tries - 1:
                time.sleep(2 ** i)
                continue
            raise


def paged(url: str, key: str):
    out = []
    while url:
        d = get_json(url)
        out += d.get("_embedded", {}).get(key, [])
        url = d.get("_links", {}).get("next", {}).get("href")
        time.sleep(0.2)
    return out


def gwas() -> list:
    sdir = RAW / "GWAS"
    sdir.mkdir(parents=True, exist_ok=True)
    if (sdir / "associations.json").exists():
        print("[skip] GWAS Catalog (cached)")
        return json.loads((sdir / "associations.json").read_text())
    studies = {}
    for t in TRAITS:
        for s in paged(f"{GWAS_API}/studies?efo_id={t}&size=200", "studies"):
            studies[s["accession_id"]] = s
    for acc in EXTRA_STUDIES:
        studies[acc] = get_json(f"{GWAS_API}/studies/{acc}")
    kept = {a: s for a, s in studies.items() if not EXCLUDE.search(s["disease_trait"])}
    for a, s in sorted(studies.items()):
        print(f"  {'KEEP' if a in kept else 'drop'} {a} {s['disease_trait'][:70]}")
    assoc = []
    for acc in sorted(kept):
        a = paged(f"{GWAS_API}/associations?accession_id={acc}&size=200", "associations")
        print(f"  {acc}: {len(a)} associations")
        assoc += a
    (sdir / "studies.json").write_text(json.dumps(list(kept.values()), indent=1))
    (sdir / "associations.json").write_text(json.dumps(assoc))
    return assoc


def gencode() -> None:
    d = RAW / "GENCODE"
    d.mkdir(parents=True, exist_ok=True)
    for f in GENCODE_FILES:
        if (d / f).exists():
            print(f"[skip] {f}")
            continue
        print(f"[get ] {f}")
        urllib.request.urlretrieve(f"{GENCODE}/{f}", d / f)


def gtex(assoc: list) -> None:
    rsids = sorted({s["rs_id"] for a in assoc if a.get("p_value") is not None and a["p_value"] < P_GWS
                    for s in a.get("snp_allele") or [] if s.get("rs_id", "").startswith("rs")})
    d = RAW / "GTEx"
    d.mkdir(parents=True, exist_ok=True)
    cache = d / "eqtl_cache.jsonl"
    good = {}
    if cache.exists():  # keep only complete lines (an interrupted run can leave a half-written one)
        for line in cache.read_text().splitlines():
            try:
                rec = json.loads(line)
                good[rec["rsid"]] = line
            except (json.JSONDecodeError, KeyError):
                pass
        cache.write_text("".join(l + "\n" for l in good.values()))
    todo = [r for r in rsids if r not in good]
    print(f"GTEx: {len(rsids)} genome-wide significant SNPs, {len(good)} cached, {len(todo)} to query")

    def one(rs: str) -> dict:
        v = get_json(f"{GTEX_API}/dataset/variant?snpId={rs}")["data"]
        rec = {"rsid": rs, "variant_ids": [x["variantId"] for x in v], "eqtls": []}
        for vid in rec["variant_ids"]:
            q = urllib.parse.urlencode({"variantId": vid, "datasetId": "gtex_v10"})
            rec["eqtls"] += get_json(f"{GTEX_API}/association/singleTissueEqtl?{q}")["data"]
        return rec

    # 4 parallel requests; only this thread writes the cache
    with open(cache, "a") as f, ThreadPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(one, rs) for rs in todo]
        for i, fu in enumerate(as_completed(futs), 1):
            f.write(json.dumps(fu.result()) + "\n")
            f.flush()
            if i % 100 == 0:
                print(f"  {i}/{len(todo)}")


def main() -> int:
    assoc = gwas()
    gencode()
    gtex(assoc)
    print("phase 2 downloads OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
