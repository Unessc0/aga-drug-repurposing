"""12_trackB_download.py — drug-target data for the Track B genes. Rerunnable; caches raw JSON.

For each gene in results/trackB/gene_set.csv:
  Open Targets (GraphQL, API 26.9)  target -> UniProt IDs + drugAndClinicalCandidates (+ mechanisms)
  ChEMBL (REST)                     UniProt -> ChEMBL targets (single protein, complexes, families) -> mechanisms
  DGIdb v5 (GraphQL)                gene -> drug interactions with interaction types and sources
Then every ChEMBL molecule referenced is fetched (approval phase, withdrawn flag, topical flag, size, ATC).
Output: data/raw/drugs/{opentargets,chembl_targets,chembl_mechanisms}/<entrez>.json,
        data/raw/drugs/dgidb.json, data/raw/drugs/chembl_molecules.json, data/raw/drugs/chembl_name_lookup.json
"""
import json
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "drugs"
OT = "https://api.platform.opentargets.org/api/v4/graphql"
CHEMBL = "https://www.ebi.ac.uk/chembl/api/data"
DGIDB = "https://dgidb.org/api/graphql"

OT_QUERY = """query($id: String!) { target(ensemblId: $id) {
  id approvedSymbol proteinIds { id source }
  drugAndClinicalCandidates { count rows { maxClinicalStage drug { id name drugType maximumClinicalStage
    mechanismsOfAction { rows { mechanismOfAction actionType targets { id approvedSymbol } } } } } } } }"""
DGIDB_QUERY = """query($names: [String!]) { genes(names: $names) { nodes { name conceptId
  interactions { interactionScore drug { name conceptId approved }
    interactionTypes { type directionality } sources { sourceDbName } publications { pmid } } } } }"""


def request(url, body=None, tries=6):
    data = json.dumps(body).encode() if body is not None else None
    headers = {"Content-Type": "application/json", "Accept": "application/json"}
    for i in range(tries):
        try:
            req = urllib.request.Request(url, data=data, headers=headers)
            with urllib.request.urlopen(req, timeout=120) as r:
                return json.load(r)
        except (urllib.error.HTTPError, urllib.error.URLError, TimeoutError) as e:
            code = getattr(e, "code", None)
            if code in (400, 404) or i == tries - 1:
                raise
            time.sleep(2 ** i)


def cached(path: Path, fn):
    if path.exists():
        return json.loads(path.read_text())
    res = fn()
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(res))
    return res


def chembl_all(endpoint: str, params: dict) -> list:
    """Follow ChEMBL paging."""
    out, url = [], f"{CHEMBL}/{endpoint}.json?" + urllib.parse.urlencode({**params, "limit": 1000})
    while url:
        d = request(url)
        key = [k for k in d if k != "page_meta"][0]
        out += d[key]
        nxt = d["page_meta"].get("next")
        url = f"https://www.ebi.ac.uk{nxt}" if nxt else None
    return out


def fetch_parents(mols: dict) -> None:
    """Add the parent molecule of every salt / child form already in mols."""
    parents = {(m.get("molecule_hierarchy") or {}).get("parent_chembl_id") for m in mols.values()} - {None} - set(mols)
    for i in range(0, len(parents), 50):
        for m in chembl_all("molecule", {"molecule_chembl_id__in": ",".join(sorted(parents)[i:i + 50])}):
            mols[m["molecule_chembl_id"]] = m


def per_gene(row) -> str:
    e, ens = row.Index, row.ensembl
    ot = cached(RAW / "opentargets" / f"{e}.json",
                lambda: request(OT, {"query": OT_QUERY, "variables": {"id": ens}}))
    if "errors" in ot:
        raise RuntimeError(f"Open Targets error for {row.symbol}: {ot['errors']}")
    t = ot["data"]["target"] or {}
    uniprot = sorted({p["id"] for p in t.get("proteinIds", []) if p["source"].startswith("uniprot_swissprot")})
    targets = cached(RAW / "chembl_targets" / f"{e}.json",
                     lambda: [x for acc in uniprot for x in chembl_all("target", {"target_components__accession": acc})])
    tids = sorted({x["target_chembl_id"] for x in targets if x.get("organism") == "Homo sapiens"})
    cached(RAW / "chembl_mechanisms" / f"{e}.json",
           lambda: [m for i in range(0, len(tids), 50)
                    for m in chembl_all("mechanism", {"target_chembl_id__in": ",".join(tids[i:i + 50])})] if tids else [])
    return f"{row.symbol}: UniProt {','.join(uniprot) or '-'}, {len(tids)} ChEMBL targets"


def main() -> int:
    genes = pd.read_csv(ROOT / "results/trackB/gene_set.csv", dtype={"entrez": str}).set_index("entrez")
    with ThreadPoolExecutor(max_workers=4) as ex:
        msgs = list(ex.map(per_gene, genes.itertuples()))
    print(f"Open Targets + ChEMBL done for {len(msgs)} genes")

    dg = cached(RAW / "dgidb.json", lambda: request(DGIDB, {"query": DGIDB_QUERY,
                                                            "variables": {"names": list(genes.symbol)}}))
    nodes = dg["data"]["genes"]["nodes"]
    print(f"DGIdb: {len(nodes)} of {len(genes)} genes found, "
          f"{sum(len(n['interactions']) for n in nodes)} interactions")

    # every ChEMBL molecule we may need
    ids = set()
    for e in genes.index:
        ids |= {m["molecule_chembl_id"] for m in json.loads((RAW / "chembl_mechanisms" / f"{e}.json").read_text())}
        ids |= {m["parent_molecule_chembl_id"] for m in json.loads((RAW / "chembl_mechanisms" / f"{e}.json").read_text())}
        t = json.loads((RAW / "opentargets" / f"{e}.json").read_text())["data"]["target"] or {}
        ids |= {r["drug"]["id"] for r in (t.get("drugAndClinicalCandidates") or {}).get("rows", [])}
    for n in nodes:
        ids |= {i["drug"]["conceptId"].split(":", 1)[1].upper() for i in n["interactions"]
                if (i["drug"]["conceptId"] or "").lower().startswith("chembl:")}
    mol_path = RAW / "chembl_molecules.json"
    mols = json.loads(mol_path.read_text()) if mol_path.exists() else {}
    todo = sorted(ids - set(mols))
    print(f"ChEMBL molecules: {len(ids)} referenced, {len(todo)} to fetch")
    for i in range(0, len(todo), 50):
        for m in chembl_all("molecule", {"molecule_chembl_id__in": ",".join(todo[i:i + 50])}):
            mols[m["molecule_chembl_id"]] = m
        mol_path.write_text(json.dumps(mols))
    fetch_parents(mols)
    mol_path.write_text(json.dumps(mols))

    # DGIdb drugs without a ChEMBL ID: look up by name (only approved ones with a typed interaction matter)
    names = sorted({i["drug"]["name"] for n in nodes for i in n["interactions"]
                    if i["drug"]["approved"] and i["interactionTypes"]
                    and not (i["drug"]["conceptId"] or "").lower().startswith("chembl:")})
    lk_path = RAW / "chembl_name_lookup.json"
    lk = json.loads(lk_path.read_text()) if lk_path.exists() else {}
    for nm in names:
        if nm in lk:
            continue
        hits = chembl_all("molecule", {"pref_name__iexact": nm})
        if not hits:
            hits = chembl_all("molecule", {"molecule_synonyms__molecule_synonym__iexact": nm})
        lk[nm] = [h["molecule_chembl_id"] for h in hits]
        for h in hits:
            mols.setdefault(h["molecule_chembl_id"], h)
        time.sleep(0.1)
    lk_path.write_text(json.dumps(lk))
    fetch_parents(mols)  # salts found by name also need their parent molecule
    mol_path.write_text(json.dumps(mols))
    print(f"DGIdb approved drugs without ChEMBL ID: {len(names)}; matched by name: {sum(bool(v) for v in lk.values())}")
    print("Track B downloads OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
