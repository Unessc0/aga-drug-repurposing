"""16_sc_dataset_search.py — phase 3b: find human scalp single-cell / single-nucleus RNA-seq datasets with AGA samples.

Search only (no analysis). Three systematic sources:
  1. GEO (E-utilities, db=gds): human series mentioning alopecia/balding/hair follicle + single-cell terms.
     For hits that mention AGA, the per-sample metadata (title, source, characteristics) is downloaded.
  2. CELLxGENE Discover (curation API): human datasets whose tissue is scalp/hair follicle or disease is alopecia.
  3. PubMed: AGA + single-cell papers; accession numbers text-mined by Europe PMC (open-access full text only).
Literature beyond these (GSA-Human/NGDC, CNGB, bioRxiv) is searched by hand and recorded in RESEARCH_LOG.
Raw   : data/raw/sc_search/
Output: results/sc_datasets/geo_hits.csv, geo_aga_samples.csv, cellxgene_hits.csv, pubmed_hits.csv
"""
import gzip
import json
import re
import time
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "sc_search"
OUT = ROOT / "results" / "sc_datasets"
RAW.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
SC_TERMS = ('("single cell" OR "single-cell" OR "single nucleus" OR "single-nucleus" OR scRNA-seq OR snRNA-seq '
            'OR scRNAseq OR snRNAseq OR "10x Genomics")')
GEO_TERM = (f'(alopecia OR baldness OR balding OR "hair loss" OR "hair follicle" OR "dermal papilla" OR scalp) '
            f'AND {SC_TERMS} AND "Homo sapiens"[Organism] AND gse[Entry Type]')
PUBMED_TERM = ('("androgenetic alopecia"[tiab] OR "alopecia, androgenetic" OR "androgenic alopecia"[tiab] '
               'OR "male pattern baldness"[tiab] OR "pattern hair loss"[tiab] OR balding[tiab] OR "Alopecia"[mh]) '
               'AND ("single-cell"[tiab] OR "single cell"[tiab] OR "single-nucleus"[tiab] OR "single nucleus"[tiab] '
               'OR scRNA-seq[tiab] OR snRNA-seq[tiab] OR "spatial transcriptom*"[tiab])')
AGA = re.compile(r"androgen\w* alopecia|\bAGA\b|balding|bald\b|baldness|pattern hair loss|\bMPHL\b|\bFPHL\b|\bMPB\b",
                 re.I)
ACCESSION = re.compile(r"\b(GSE\d{4,}|HRA\d{6}|CRA\d{6}|PRJNA\d+|PRJCA\d+|CNP\d{7}|E-MTAB-\d+|SRP\d+)\b")


def get(url, data=None, tries=4):
    for i in range(tries):
        try:
            req = urllib.request.Request(url, data=data, headers={"User-Agent": "aga-repurposing-research/1.0"})
            with urllib.request.urlopen(req, timeout=120) as r:
                return r.read()
        except Exception as e:  # noqa: BLE001
            if i == tries - 1:
                raise
            print(f"  retry {i + 1} {url[:80]}: {e}")
            time.sleep(3 * (i + 1))


def cached(name, url, data=None):
    p = RAW / name
    if not p.exists():
        p.write_bytes(get(url, data))
        time.sleep(0.4)  # NCBI: <= 3 requests/s without an API key
    return p.read_bytes()


def esearch(db, term, name):
    q = urllib.parse.urlencode({"db": db, "term": term, "retmax": 500, "retmode": "json"})
    return json.loads(cached(name, f"{EUTILS}/esearch.fcgi?{q}"))["esearchresult"]


def esummary(db, ids, name):
    if not ids:
        return {}
    body = urllib.parse.urlencode({"db": db, "id": ",".join(ids), "retmode": "json"}).encode()
    res = json.loads(cached(name, f"{EUTILS}/esummary.fcgi", body))["result"]
    return {k: v for k, v in res.items() if k != "uids"}


# ---------------------------------------------------------------- GEO
def geo():
    s = esearch("gds", GEO_TERM, "geo_esearch.json")
    print(f"GEO: {s['count']} series for: {GEO_TERM}")
    summ = esummary("gds", s["idlist"], "geo_esummary.json")
    rows = []
    for v in summ.values():
        text = f"{v.get('title', '')} {v.get('summary', '')}"
        rows.append({"accession": v["accession"], "title": v["title"], "n_samples": v.get("n_samples"),
                     "platforms": "GPL" + ";GPL".join(v.get("gpl", "").split(";")), "release": v.get("pdat"),
                     "pubmed_ids": ";".join(str(x) for x in v.get("pubmedids", [])),
                     "mentions_AGA": bool(AGA.search(text)), "supp_files": v.get("suppfile", ""),
                     "summary": re.sub(r"\s+", " ", v.get("summary", ""))[:600]})
    g = pd.DataFrame(rows).sort_values(["mentions_AGA", "accession"], ascending=[False, True])
    g.to_csv(OUT / "geo_hits.csv", index=False)
    print(f"  {len(g)} series, {g.mentions_AGA.sum()} mention AGA/balding: {', '.join(g[g.mentions_AGA].accession)}")

    samples = []
    for acc in g[g.mentions_AGA].accession:
        txt = cached(f"{acc}_gsm_brief.txt",
                     f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ=gsm&form=text&view=brief")
        cur = None
        for line in txt.decode("utf-8", "replace").splitlines():
            if line.startswith("^SAMPLE"):
                cur = {"series": acc, "gsm": line.split("=", 1)[1].strip(), "characteristics": []}
                samples.append(cur)
            elif cur is None or " = " not in line:
                continue
            else:
                k, v = line.split(" = ", 1)
                if k == "!Sample_title":
                    cur["title"] = v
                elif k == "!Sample_source_name_ch1":
                    cur["source"] = v
                elif k == "!Sample_characteristics_ch1":
                    cur["characteristics"].append(v)
                elif k == "!Sample_library_strategy":
                    cur["library_strategy"] = v
                elif k == "!Sample_organism_ch1":
                    cur["organism"] = v
    S = pd.DataFrame(samples)
    if not S.empty:
        S["characteristics"] = S.characteristics.str.join(" | ")
        S.to_csv(OUT / "geo_aga_samples.csv", index=False)
        print(f"  per-sample metadata: {len(S)} samples from {S.series.nunique()} series")
    return g


# ---------------------------------------------------------------- CELLxGENE
def cellxgene():
    p = RAW / "cellxgene_datasets.json.gz"
    if not p.exists():
        p.write_bytes(gzip.compress(get("https://api.cellxgene.cziscience.com/curation/v1/datasets")))
    ds = json.loads(gzip.decompress(p.read_bytes()))
    print(f"CELLxGENE: {len(ds)} public datasets")
    hits = []
    for d in ds:
        org = {o["label"] for o in d.get("organism", [])}
        tis = [t["label"] for t in d.get("tissue", [])]
        dis = [t["label"] for t in d.get("disease", [])]
        if "Homo sapiens" not in org:
            continue
        if not (any(re.search(r"scalp|hair|head skin|skin of head", t, re.I) for t in tis)
                or any(re.search(r"alopecia", x, re.I) for x in dis)):
            continue
        hits.append({"dataset_id": d.get("dataset_id"), "collection_id": d.get("collection_id"),
                     "title": d.get("title"), "tissue": "; ".join(tis), "disease": "; ".join(dis),
                     "assay": "; ".join(a["label"] for a in d.get("assay", [])),
                     "cell_count": d.get("cell_count"), "n_donors": len(d.get("donor_id") or []),
                     "citation": (d.get("citation") or "")[:200]})
    h = pd.DataFrame(hits, columns=["dataset_id", "collection_id", "title", "tissue", "disease", "assay",
                                    "cell_count", "n_donors", "citation"])
    h.to_csv(OUT / "cellxgene_hits.csv", index=False)
    print(f"  human scalp/hair-follicle or alopecia datasets: {len(h)}; "
          f"with alopecia disease label: {h.disease.str.contains('alopecia', case=False).sum()}")
    return h


# ---------------------------------------------------------------- PubMed (+ Europe PMC accession mining)
def pubmed():
    s = esearch("pubmed", PUBMED_TERM, "pubmed_esearch.json")
    print(f"PubMed: {s['count']} papers for AGA/alopecia + single-cell")
    summ = esummary("pubmed", s["idlist"], "pubmed_esummary.json")
    rows = []
    for pmid, v in summ.items():
        name = f"epmc_acc_{pmid}.json"
        q = urllib.parse.urlencode({"articleIds": f"MED:{pmid}", "type": "Accession Numbers", "format": "JSON"})
        try:
            ann = json.loads(cached(name, f"https://www.ebi.ac.uk/europepmc/annotations_api/annotationsByArticleIds?{q}"))
            accs = sorted({a["exact"] for art in ann for a in art.get("annotations", [])
                           if ACCESSION.fullmatch(a.get("exact", ""))})
        except Exception as e:  # noqa: BLE001
            accs = [f"lookup failed: {e}"]
        rows.append({"pmid": pmid, "year": v.get("pubdate", "")[:4], "journal": v.get("source"),
                     "first_author": (v.get("authors") or [{}])[0].get("name"), "title": v.get("title"),
                     "mentions_AGA": bool(AGA.search(v.get("title", ""))),
                     "accessions_epmc": ";".join(accs)})
    p = pd.DataFrame(rows).sort_values(["mentions_AGA", "year"], ascending=[False, False])
    p.to_csv(OUT / "pubmed_hits.csv", index=False)
    print(f"  {len(p)} papers; AGA/balding in title: {p.mentions_AGA.sum()}; "
          f"with mined accessions: {(p.accessions_epmc != '').sum()}")
    return p


def soft_brief(acc, targ):
    """GEO SOFT 'brief' text for a series (targ=self) or its samples (targ=gsm) -> list of {key: [values]}."""
    txt = cached(f"{acc}_{targ}_brief.txt",
                 f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ={targ}&form=text&view=brief")
    recs, cur = [], None
    for line in txt.decode("utf-8", "replace").splitlines():
        if line.startswith("^"):
            cur = {"_id": [line.split("=", 1)[1].strip()]}
            recs.append(cur)
        elif cur is not None and " = " in line:
            k, v = line.split(" = ", 1)
            cur.setdefault(k.lstrip("!"), []).append(v)
    return recs


def geo_candidates(accs):
    """Series + sample metadata for every candidate accession (GEO AGA hits + accessions mined from AGA papers +
    accessions named in papers found by hand, see LIT_ACCESSIONS)."""
    ser, smp = [], []
    queue, seen = sorted(accs), set()
    while queue:
        acc = queue.pop(0)
        if acc in seen:
            continue
        seen.add(acc)
        try:
            s = soft_brief(acc, "self")
        except Exception as e:  # noqa: BLE001
            ser.append({"accession": acc, "title": f"GEO lookup failed: {e}"})
            continue
        s = s[0] if s else {}
        one = lambda k: " ".join(s.get(k, []))  # noqa: E731
        ser.append({"accession": acc, "title": one("Series_title"), "status": one("Series_status"),
                    "n_samples": len(s.get("Series_sample_id", [])), "platform": ";".join(s.get("Series_platform_id", [])),
                    "pubmed_ids": ";".join(s.get("Series_pubmed_id", [])),
                    "superseries_of": ";".join(r.split(": ")[-1] for r in s.get("Series_relation", []) if "SuperSeries of" in r),
                    "subseries_of": ";".join(r.split(": ")[-1] for r in s.get("Series_relation", []) if "SubSeries of" in r),
                    "overall_design": re.sub(r"\s+", " ", one("Series_overall_design"))[:500],
                    "summary": re.sub(r"\s+", " ", one("Series_summary"))[:700],
                    "supplementary": ";".join(f.rsplit("/", 1)[-1] for f in s.get("Series_supplementary_file", []))})
        subs = [r.split(": ")[-1] for r in s.get("Series_relation", []) if "SuperSeries of" in r]
        queue += subs  # a SuperSeries holds no samples of its own: describe its sub-series instead
        if s.get("Series_sample_id") and not subs:
            for r in soft_brief(acc, "gsm"):
                smp.append({"series": acc, "gsm": r["_id"][0], "title": " ".join(r.get("Sample_title", [])),
                            "organism": " ".join(r.get("Sample_organism_ch1", [])),
                            "source": " ".join(r.get("Sample_source_name_ch1", [])),
                            "characteristics": " | ".join(r.get("Sample_characteristics_ch1", [])),
                            "library": " ".join(r.get("Sample_library_strategy", [])),
                            "molecule": " ".join(r.get("Sample_molecule_ch1", []))})
    pd.DataFrame(ser).to_csv(OUT / "geo_candidates.csv", index=False)
    pd.DataFrame(smp).to_csv(OUT / "geo_candidate_samples.csv", index=False)
    return pd.DataFrame(ser), pd.DataFrame(smp)


# accessions named in AGA single-cell papers found outside the automatic searches (literature search 2026-12-10):
# none are in GEO. Li 2026 (HRA005629, HRA012638) and Fu 2025 (HRA007210, HRA009430) are in GSA-Human (NGDC, China),
# whose pages are JavaScript-only (not scriptable); Wei 2026 preprint reportedly CNGB CNP0006019. Luo 2026 is in SRA:
LIT_ACCESSIONS: list[str] = []
SRA_PROJECTS = ["PRJNA1252963"]  # Luo 2026 Adv Sci, PMID 42584938


def sra_runinfo(projects):
    rows = []
    for prj in projects:
        s = esearch("sra", f"{prj}[BioProject]", f"sra_esearch_{prj}.json")
        body = urllib.parse.urlencode({"db": "sra", "id": ",".join(s["idlist"]), "rettype": "runinfo",
                                       "retmode": "text"}).encode()
        txt = cached(f"sra_runinfo_{prj}.csv", f"{EUTILS}/efetch.fcgi", body).decode()
        df = pd.read_csv(pd.io.common.StringIO(txt))
        rows.append(df[[c for c in ["Run", "BioProject", "BioSample", "SampleName", "LibraryName", "LibraryStrategy",
                                    "LibrarySource", "Platform", "Model", "spots", "bases", "size_MB", "ReleaseDate",
                                    "ScientificName", "Sex", "Body_Site"] if c in df.columns]])
    r = pd.concat(rows) if rows else pd.DataFrame()
    r.to_csv(OUT / "sra_runinfo.csv", index=False)
    return r


# Curated table (2026-12-10). Every value was checked against the source given in `verified_from`; values seen only in
# secondary sources are marked "(unverified)". "not found" = not stated in what was read. No estimates.
CURATED = [
    {"study": "Li G 2026 Nat Commun", "pmid_or_doi": "PMID 41748637", "role": "AGA: primary candidate",
     "accession": "HRA005629 (scRNA); HRA012638 (Stereo-seq)", "repository": "GSA-Human (NGDC)",
     "access": "not confirmed (GSA-Human pages are JavaScript-only)", "technology": "10x Chromium 3' v3.1, NovaSeq 6000",
     "tissue": "anagen hair follicles from scalp", "donors": "4 AGA men + 4 healthy men",
     "samples": "balding + non-balding from each AGA man, plus healthy scalp: 12",
     "paired": "yes (balding vs non-balding within AGA men); healthy unpaired", "cells": "76,368 after QC (per-condition counts in Supp. Data 1, not read)",
     "dermal_papilla": "yes (5 DP subclusters; DP DEGs balding vs non-balding)", "dermal_fibroblast_or_sheath": "DS yes",
     "outer_root_sheath": "yes", "mast_cells": "not reported", "processed_matrix_public": "not found",
     "verified_from": "PMC13062005 full text (Europe PMC)"},
    {"study": "Luo R 2026 Adv Sci", "pmid_or_doi": "PMID 42584938", "role": "AGA: only openly downloadable one",
     "accession": "PRJNA1252963 (SRR33222184-89)", "repository": "SRA", "access": "open (raw FASTQ only, 6 runs, ~212 GB)",
     "technology": "Methods: DNBelab C Series kit, MGISEQ-2000RS (SRA agrees: BGISEQ). Results text says 10x: inconsistent",
     "tissue": "follicular units by FUE (hair-transplant extraction)", "donors": "3 AGA men",
     "samples": "F1-F3 frontal (balding) + O1-O3 occipital (non-balding): 6", "paired": "yes",
     "cells": "not found", "dermal_papilla": "no (authors: not captured, blamed on FUE)",
     "dermal_fibroblast_or_sheath": "fibroblasts yes (unverified detail)", "outer_root_sheath": "yes",
     "mast_cells": "not reported", "processed_matrix_public": "no (code + sample sheet on GitHub KeFang2004/ScRNAseq-of-AGA)",
     "verified_from": "PMC13464553 full text; SRA run info (results/sc_datasets/sra_runinfo.csv)"},
    {"study": "Fu H 2025 J Inflamm Res", "pmid_or_doi": "PMID 40463861", "role": "AGA: replication candidate",
     "accession": "HRA007210 + HRA009430 (snRNA and bulk; which is which not stated)", "repository": "GSA-Human (NGDC)",
     "access": "not confirmed (GSA-Human pages are JavaScript-only)", "technology": "snRNA-seq (platform per secondary source: 10x, unverified)",
     "tissue": "hair follicles (transplant surgery)", "donors": "3 AGA men, Norwood grade 5, aged 25-40",
     "samples": "frontal balding + occipital follicles from each man: 6", "paired": "yes (same men, both regions)",
     "cells": "total not found; 7,515 immune cells", "dermal_papilla": "not reported",
     "dermal_fibroblast_or_sheath": "fibroblasts yes", "outer_root_sheath": "yes", "mast_cells": "not reported",
     "processed_matrix_public": "not stated",
     "verified_from": "PMC12132621 full text (Europe PMC). Also: bulk RNA-seq of 9 AGA men (3 per grade 3/4/5), frontal vs occipital"},
    {"study": "Wei X 2026 bioRxiv (preprint)", "pmid_or_doi": "doi 10.64898/2026.09.22.753364", "role": "AGA: unverified",
     "accession": "CNP0006019 (as cited by a reanalysis, Du J 2026 Front Med)", "repository": "CNGB",
     "access": "not confirmed (CNGB page JavaScript-only / 404)", "technology": "scRNA + scATAC (per reanalysis)",
     "tissue": "not found", "donors": "conflicting in reanalysis (7 vs 8 AGA) + healthy controls",
     "samples": "not verified", "paired": "occipital vs frontal reported (unverified)", "cells": "not found",
     "dermal_papilla": "reported by reanalysis (unverified)", "dermal_fibroblast_or_sheath": "DS reported (unverified)",
     "outer_root_sheath": "not found", "mast_cells": "reported by reanalysis (unverified)", "processed_matrix_public": "not found",
     "verified_from": "nothing first-hand: preprint full text blocked; abstract only"},
    {"study": "Ober-Reynolds B 2023 Nat Genet", "pmid_or_doi": "PMID 37500727", "role": "reference (no AGA)",
     "accession": "GSE212447 (scRNA), GSE212448 (scATAC); SuperSeries GSE212450", "repository": "GEO",
     "access": "open (per-sample processed files)", "technology": "10x scRNA + scATAC",
     "tissue": "scalp punch biopsies and surgical discards", "donors": "scRNA: 3 healthy biopsy + 3 surgical-discard + 4 alopecia areata",
     "samples": "scRNA: 10", "paired": "n/a", "cells": "54,288 scRNA (per secondary source, not re-checked)",
     "dermal_papilla": "not checked", "dermal_fibroblast_or_sheath": "not checked", "outer_root_sheath": "not checked",
     "mast_cells": "not checked", "processed_matrix_public": "yes",
     "verified_from": "GEO sample metadata (results/sc_datasets/geo_candidate_samples.csv)"},
    {"study": "Takahashi R 2020 J Invest Dermatol", "pmid_or_doi": "PMC7093259", "role": "reference (no AGA)",
     "accession": "GSE129611", "repository": "GEO", "access": "open", "technology": "Drop-seq + 10x (unverified)",
     "tissue": "hair-transplant micrografts (unverified)", "donors": "5 (unverified)", "samples": "not checked", "paired": "n/a",
     "cells": "5,270 (per secondary source, not re-checked)", "dermal_papilla": "not checked",
     "dermal_fibroblast_or_sheath": "not checked", "outer_root_sheath": "not checked", "mast_cells": "not checked",
     "processed_matrix_public": "yes (unverified)", "verified_from": "secondary source only"},
]


def main():
    pd.set_option("display.width", 250)
    pd.DataFrame(CURATED).to_csv(OUT / "datasets.csv", index=False)
    pd.set_option("display.max_colwidth", 90)
    g = geo()
    print(g[g.mentions_AGA][["accession", "n_samples", "release", "pubmed_ids", "title"]].to_string(index=False))
    h = cellxgene()
    print(h[["title", "tissue", "disease", "cell_count", "n_donors"]].to_string(index=False))
    p = pubmed()
    print(p[p.mentions_AGA][["pmid", "year", "first_author", "accessions_epmc", "title"]].to_string(index=False))
    # minus our own bulk dataset (GSE36169) and the testis datasets of the AGA-drugs/infertility paper (PMID 42784576)
    mined = {a for v in p[p.mentions_AGA | p.title.str.contains("CXCL12|scalp", case=False)].accessions_epmc
             for a in str(v).split(";") if a.startswith("GSE")} - {"GSE36169", "GSE45885", "GSE45887", "GSE149512"}
    accs = set(g[g.mentions_AGA].accession) | mined | set(LIT_ACCESSIONS)
    ser, smp = geo_candidates(accs)
    print(f"\nGEO candidates ({len(ser)}): {', '.join(sorted(accs))}")
    print(ser[["accession", "n_samples", "platform", "pubmed_ids", "superseries_of", "subseries_of", "title"]]
          .to_string(index=False))
    r = sra_runinfo(SRA_PROJECTS)
    print(f"\nSRA run info ({', '.join(SRA_PROJECTS)}):")
    print(r.to_string(index=False))


if __name__ == "__main__":
    main()
