"""25_kit_literature.py — PubMed evidence for KIT/ABL inhibitors in hair and skin (Track A x Track B cross-check).

Drugs: approved (ChEMBL max phase 4) inhibitors of KIT or ABL1 from data/raw/LINCS/chembl_kit_abl.json (script 24).
Per drug, PubMed counts for: hair (same query as script 15), alopecia/hair loss, hair growth, pigmentation, mast cells; plus the 5 'Best Match' papers
per non-empty query (PMID, year, journal, title). Background queries: mast cells in androgenetic alopecia; KIT /
stem cell factor and hair. Counts are a measure of attention, not of effect direction: read the titles.

Output: results/trackA/kit_literature.csv (counts), results/trackA/kit_literature_papers.csv (top papers)
Raw   : data/raw/LINCS/pubmed_kit_cache.json
"""
import json
import re
import time
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "LINCS"
OUT = ROOT / "results" / "trackA"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
CACHE_P = RAW / "pubmed_kit_cache.json"
CACHE = json.loads(CACHE_P.read_text()) if CACHE_P.exists() else {}
HAIR = ('(alopecia[mh] OR alopecia[tiab] OR hair[mh] OR "hair follicle"[tiab] OR "hair follicles"[tiab] '
        'OR "hair growth"[tiab] OR "hair loss"[tiab] OR hypertrichosis[tiab] OR scalp[tiab]) '
        'NOT ("hair cell"[tiab] OR "hair cells"[tiab])')  # = script 15
PIGMENT = ('(pigment*[tiab] OR depigment*[tiab] OR hypopigment*[tiab] OR repigment*[tiab] OR vitiligo[tiab] '
           'OR "hair color"[tiab] OR "hair colour"[tiab] OR "gray hair"[tiab] OR "grey hair"[tiab] '
           'OR canities[tiab] OR melanocyte*[tiab])')
ALOPECIA = '(alopecia[mh] OR alopecia[tiab] OR "hair loss"[tiab])'
GROWTH = '("hair growth"[tiab] OR "hair regrowth"[tiab] OR hypertrichosis[tiab] OR anagen[tiab])'
MAST = '("mast cell"[tiab] OR "mast cells"[tiab] OR mastocytosis[tiab])'
AGA = ('("alopecia, androgenetic"[mh] OR "androgenetic alopecia"[tiab] OR "male pattern baldness"[tiab] '
       'OR "pattern hair loss"[tiab])')
BACKGROUND = {
    "mast cells AND androgenetic alopecia": f'("mast cells"[mh] OR {MAST}) AND {AGA}',
    "KIT / stem cell factor AND hair": f'("c-kit"[tiab] OR "KIT"[tiab] OR "stem cell factor"[tiab] OR "kit ligand"[tiab]) '
                                       f'AND {HAIR}',
    "tyrosine kinase inhibitor AND hair": f'("tyrosine kinase inhibitor"[tiab] OR "tyrosine kinase inhibitors"[tiab]) '
                                          f'AND {HAIR}',
}


def get(url):
    if url not in CACHE:
        for i in range(5):
            try:
                req = urllib.request.Request(url, headers={"User-Agent": "aga-repurposing/1.0"})
                with urllib.request.urlopen(req, timeout=120) as r:
                    CACHE[url] = json.load(r)
                break
            except Exception:  # noqa: BLE001 — retried, then raised
                if i == 4:
                    raise
                time.sleep(2 ** i)
        CACHE_P.write_text(json.dumps(CACHE))
        time.sleep(0.35)  # NCBI: max 3 requests/s without a key
    return CACHE[url]


def search(q: str, n: int = 5) -> tuple[int, list]:
    d = get(f"{EUTILS}/esearch.fcgi?db=pubmed&retmode=json&sort=relevance&retmax={n}&term={urllib.parse.quote(q)}")
    return int(d["esearchresult"]["count"]), d["esearchresult"]["idlist"]


def papers(ids: list) -> list:
    if not ids:
        return []
    s = get(f"{EUTILS}/esummary.fcgi?db=pubmed&retmode=json&id={','.join(ids)}")["result"]
    return [{"pmid": i, "year": s[i].get("pubdate", "")[:4], "journal": s[i].get("source", ""),
             "title": s[i].get("title", "")} for i in ids]


def main() -> None:
    d = json.loads((RAW / "chembl_kit_abl.json").read_text())
    mech = pd.DataFrame(d["mechanisms"])
    mech["parent"] = mech.parent.fillna(mech.molecule_chembl_id)
    genes = mech.groupby("parent").gene.agg(lambda x: "+".join(sorted(set(x))))
    form = r"\b(ANHYDROUS|HYDROCHLORIDE|MESYLATE|MALEATE|SODIUM|POTASSIUM|CITRATE|TOSYLATE|PHOSPHATE|ACETATE|SULFATE)\b"
    drugs = sorted({(re.sub(r"\s+", " ", re.sub(form, "", m["pref_name"].upper())).strip().lower(), cid) for cid, m in d["molecules"].items()
                    if m.get("pref_name") and float(m.get("max_phase") or 0) == 4})
    counts, tops = [], []
    for name, cid in drugs:
        row = {"drug": name, "chembl_id": cid, "targets_in_class": genes.get(cid, "")}
        for topic, term in [("hair", HAIR), ("alopecia", ALOPECIA), ("hair_growth", GROWTH), ("pigmentation", PIGMENT), ("mast_cells", MAST), ("AGA", AGA)]:
            q = f'"{name}"[tiab] AND {term}'
            n, ids = search(q)
            row[f"pubmed_{topic}"] = n
            tops += [{"query_set": name, "topic": topic, **p, "query": q} for p in papers(ids)]
        counts.append(row)
    for label, q in BACKGROUND.items():
        n, ids = search(q, 10)
        counts.append({"drug": f"(background) {label}", "pubmed_background": n})
        tops += [{"query_set": "background", "topic": label, **p, "query": q} for p in papers(ids)]
    C = pd.DataFrame(counts)
    C.to_csv(OUT / "kit_literature.csv", index=False)
    pd.DataFrame(tops).to_csv(OUT / "kit_literature_papers.csv", index=False)
    print(C.to_string(index=False))


if __name__ == "__main__":
    main()
