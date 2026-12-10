"""14_trackA_lincs.py — Track A: which LINCS L1000 compound signatures reverse the balding signature?

Engines: CLUE (needs an account key) and SigCom LINCS are checked first and their status is recorded;
L1000CDS2 (Ma'ayan lab, reverse mode, gene-set method; returns the top 50 signatures) does the query.
Also run: a sensitivity query with only the genes kept in all 5 leave-one-man-out reruns.

Input : results/top150_{up,down}.txt, results/signature.csv, results/loo/list_stability.csv,
        results/top150_details.csv, results/trackB/ranking.csv, results/robust_genes.csv
Output: results/trackA/engines.txt, coverage.txt, signatures_main.csv, signatures_stable.csv, drugs.csv
Raw   : data/raw/LINCS/ (LINCS perturbagen + cell info files, L1000CDS2 responses, ChEMBL lookups)
"""
import json
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "LINCS"
OUT = ROOT / "results" / "trackA"
OUT.mkdir(parents=True, exist_ok=True)
GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series"
INFO_FILES = {
    "GSE92742_Broad_LINCS_pert_info.txt.gz": f"{GEO}/GSE92nnn/GSE92742/suppl/GSE92742_Broad_LINCS_pert_info.txt.gz",
    "GSE92742_Broad_LINCS_cell_info.txt.gz": f"{GEO}/GSE92nnn/GSE92742/suppl/GSE92742_Broad_LINCS_cell_info.txt.gz",
    "GSE70138_Broad_LINCS_pert_info_2017-03-06.txt.gz":
        f"{GEO}/GSE70nnn/GSE70138/suppl/GSE70138_Broad_LINCS_pert_info_2017-03-06.txt.gz",
    "GSE70138_Broad_LINCS_cell_info_2017-04-28.txt.gz":
        f"{GEO}/GSE70nnn/GSE70138/suppl/GSE70138_Broad_LINCS_cell_info_2017-04-28.txt.gz",
}
CDS2 = "https://maayanlab.cloud/L1000CDS2/query"
CHEMBL = "https://www.ebi.ac.uk/chembl/api/data"


def http(url, body=None, timeout=180):
    req = urllib.request.Request(url, data=None if body is None else json.dumps(body).encode(),
                                 headers={"Content-Type": "application/json", "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.load(r)


def status(url, body=None) -> str:
    try:
        http(url, body, timeout=60)
        return "OK"
    except urllib.error.HTTPError as e:
        if e.code in (307, 308) and e.headers.get("Location"):  # urllib does not re-POST on redirect
            return status(e.headers["Location"], body)
        return f"HTTP {e.code}: {e.read()[:120].decode(errors='replace')}"
    except Exception as e:  # noqa: BLE001 — any failure is reported as unavailable
        return f"error: {e}"


def engines() -> None:
    clue = status("https://api.clue.io/api/perts?filter=" + urllib.parse.quote('{"limit":1}'))
    sig = status("https://maayanlab.cloud/sigcom-lincs/data-api/api/v1/enrich/ranktwosided",
                 {"up_entities": [], "down_entities": [], "limit": 1, "database": "l1000_cp"})
    txt = (f"checked {time.strftime('%Y-%m-%d %H:%M')}\nCLUE API without key: {clue}\nSigCom LINCS search: {sig}\n"
           f"Used: L1000CDS2 ({CDS2}), reverse mode, gene-set search, top 50 signatures\n")
    (OUT / "engines.txt").write_text(txt)
    print(txt, end="")


def lincs_info():
    RAW.mkdir(parents=True, exist_ok=True)
    for f, u in INFO_FILES.items():
        if not (RAW / f).exists():
            urllib.request.urlretrieve(u, RAW / f)
    pert = pd.concat([pd.read_csv(RAW / f, sep="\t", dtype=str) for f in INFO_FILES if "pert_info" in f])
    pert = pert.drop_duplicates("pert_id").set_index("pert_id")
    cell = pd.concat([pd.read_csv(RAW / f, sep="\t", dtype=str) for f in INFO_FILES if "cell_info" in f])
    cell = cell.drop_duplicates("cell_id").set_index("cell_id")
    return pert, cell


def coverage() -> None:
    gi = pd.read_csv(ROOT / "data/raw/LINCS/GSE92742_Broad_LINCS_gene_info.txt.gz", sep="\t", dtype={"pr_gene_id": str})
    bing = set(gi[gi.pr_is_bing == 1].pr_gene_id)
    lm = set(gi[gi.pr_is_lm == 1].pr_gene_id)
    sig = pd.read_csv(ROOT / "results/signature.csv", dtype={"entrez": str}, low_memory=False)
    c = sig[sig.dataset.str.startswith("consensus")]
    sets = {"consensus signature (FDR<0.05, same direction)": set(c[(c.fdr < 0.05) & (c.direction_agrees == True)].entrez),  # noqa: E712
            "robust genes (both datasets)": set(pd.read_csv(ROOT / "results/robust_genes.csv", dtype={"entrez": str}).entrez),
            "CLUE lists (top 150 up + down)": set(pd.read_csv(ROOT / "results/top150_details.csv", dtype={"entrez": str}).entrez)}
    lines = ["Gene coverage in the L1000 gene space (BING = the ~10k genes CLUE scores; landmark = the 978 measured genes)"]
    for k, s in sets.items():
        lines.append(f"  {k}: {len(s)} genes; in BING {len(s & bing)} ({len(s & bing) / len(s):.0%}); "
                     f"landmark {len(s & lm)} ({len(s & lm) / len(s):.0%})")
    (OUT / "coverage.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


def cds2(name: str, up: list, dn: list) -> list:
    p = RAW / f"l1000cds2_{name}.json"
    if not p.exists():
        d = http(CDS2, {"data": {"upGenes": up, "dnGenes": dn},
                        "config": {"aggravate": False, "searchMethod": "geneSet", "share": False,
                                   "combination": False, "db-version": "latest"}})
        p.write_text(json.dumps(d))
    return json.loads(p.read_text())["topMeta"]


def chembl_by_inchikey(keys: set) -> dict:
    p = RAW / "chembl_by_inchikey.json"
    cache = json.loads(p.read_text()) if p.exists() else {}
    for k in sorted(keys - set(cache)):
        d = http(f"{CHEMBL}/molecule.json?molecule_structures__standard_inchi_key={k}")
        hits = d["molecules"]
        if not hits:  # salt-free / tautomer differences: match on the 14-character skeleton
            d = http(f"{CHEMBL}/molecule.json?molecule_structures__standard_inchi_key__startswith={k[:14]}&limit=20")
            hits = d["molecules"]
        cache[k] = [{x: h.get(x) for x in ["molecule_chembl_id", "pref_name", "max_phase", "withdrawn_flag"]}
                    | {"parent": (h.get("molecule_hierarchy") or {}).get("parent_chembl_id")} for h in hits]
        p.write_text(json.dumps(cache))
        time.sleep(0.1)
    return cache


def signatures(meta: list, pert, cell) -> pd.DataFrame:
    rows = []
    for i, m in enumerate(meta, 1):
        pi = pert.loc[m["pert_id"]] if m["pert_id"] in pert.index else None
        ci = cell.loc[m["cell_id"]] if m["cell_id"] in cell.index else None
        rows.append({"rank": i, "score": m["score"], "pert_id": m["pert_id"],
                     "name": (pi["pert_iname"] if pi is not None else m["pert_desc"]),
                     "cds2_name": m["pert_desc"], "inchi_key": (pi.get("inchi_key") if pi is not None else None),
                     "cell_id": m["cell_id"],
                     "cell_type": None if ci is None else ci.get("cell_type"),
                     "primary_site": None if ci is None else ci.get("primary_site"),
                     "sample_type": None if ci is None else ci.get("sample_type"),
                     "dose_um": m["pert_dose"], "time_h": m["pert_time"],
                     "reversed_up_genes": ";".join(m["overlap"].get("up/dn", [])),
                     "reversed_down_genes": ";".join(m["overlap"].get("dn/up", [])),
                     "pubchem_cid": m.get("pubchem_id"), "sig_id": m["sig_id"]})
    return pd.DataFrame(rows)


def main() -> None:
    engines()
    coverage()
    pert, cell = lincs_info()
    up = Path(ROOT / "results/top150_up.txt").read_text().split()
    dn = Path(ROOT / "results/top150_down.txt").read_text().split()
    stab = pd.read_csv(ROOT / "results/loo/list_stability.csv", dtype={"entrez": str})
    det = pd.read_csv(ROOT / "results/top150_details.csv", dtype={"entrez": str}).set_index("entrez")
    keep = stab[stab.kept_in_n_of_5 == 5]
    up_s = list(det.loc[keep[keep.list == "up"].entrez, "lincs_symbol"])
    dn_s = list(det.loc[keep[keep.list == "down"].entrez, "lincs_symbol"])
    S = {"main": signatures(cds2("main", up, dn), pert, cell),
         "stable": signatures(cds2("stable_genes", up_s, dn_s), pert, cell)}
    print(f"L1000CDS2: main query {len(up)}/{len(dn)} genes, stable-genes query {len(up_s)}/{len(dn_s)} genes")

    keys = {k for s in S.values() for k in s.inchi_key.dropna()}
    lk = chembl_by_inchikey(keys)
    for s in S.values():
        def best(k):
            hits = lk.get(k) or []
            parents = {h["parent"] or h["molecule_chembl_id"] for h in hits}
            return sorted(parents)[0] if len(parents) == 1 else (None if not parents else "AMBIGUOUS")
        s["chembl_parent"] = [best(k) if isinstance(k, str) else None for k in s.inchi_key]
        phase = {h["molecule_chembl_id"]: (float(h["max_phase"] or 0), bool(h["withdrawn_flag"]), h["pref_name"])
                 for v in lk.values() for h in v}
        s["max_phase"] = [phase.get(c, (np.nan,))[0] for c in s.chembl_parent]
        s["approved"] = [phase.get(c, (0, True))[0] == 4 and not phase.get(c, (0, True))[1] for c in s.chembl_parent]
        s["chembl_name"] = [phase.get(c, (None, None, None))[2] for c in s.chembl_parent]
    S["main"].to_csv(OUT / "signatures_main.csv", index=False)
    S["stable"].to_csv(OUT / "signatures_stable.csv", index=False)

    tb = pd.read_csv(ROOT / "results/trackB/ranking.csv").set_index("drug")
    m, st = S["main"], S["stable"]
    m["key"] = m.chembl_parent.where(m.chembl_parent.notna() & (m.chembl_parent != "AMBIGUOUS"), m.pert_id)
    st["key"] = st.chembl_parent.where(st.chembl_parent.notna() & (st.chembl_parent != "AMBIGUOUS"), st.pert_id)

    def per_drug(d):
        cells = d.groupby("cell_id").size().sort_values(ascending=False)
        ctype = d.drop_duplicates("cell_id").set_index("cell_id")
        return pd.Series({
            "name": d.chembl_name.dropna().iloc[0] if d.chembl_name.notna().any() else d["name"].iloc[0],
            "chembl_parent": d.chembl_parent.iloc[0], "approved": bool(d.approved.iloc[0]),
            "n_signatures_top50": len(d), "best_rank": int(d["rank"].min()), "best_score": d.score.max(),
            "cell_lines": "; ".join(f"{c} x{n} ({ctype.loc[c, 'primary_site'] or '?'}, {ctype.loc[c, 'sample_type'] or '?'})"
                                    for c, n in cells.items()),
            "doses_um": ";".join(sorted({str(x) for x in d.dose_um})), "times_h": ";".join(sorted({str(x) for x in d.time_h}))})
    D = m.groupby("key").apply(per_drug, include_groups=False).reset_index()
    D["in_stable_genes_query"] = D.key.isin(set(st.key))
    D["in_trackB"] = D.key.isin(tb.index)
    D["trackB_rank"] = D.key.map(tb["rank"])
    D["both_tracks"] = D.approved & D.in_trackB
    D = D.sort_values("best_rank")
    D.to_csv(OUT / "drugs.csv", index=False, float_format="%.4g")

    print(f"Main query: {len(m)} signatures, {len(D)} distinct compounds; mapped to ChEMBL {D.chembl_parent.notna().sum()}; "
          f"approved {D.approved.sum()}; also in stable-genes top 50: {D.in_stable_genes_query.sum()}; "
          f"in both tracks: {D.both_tracks.sum()}")
    print("Cell lines across the 50 signatures:", m.groupby(["cell_id", "primary_site"], dropna=False).size()
          .sort_values(ascending=False).to_dict())
    pd.set_option("display.width", 250)
    pd.set_option("display.max_colwidth", 80)
    print(D[["best_rank", "name", "approved", "n_signatures_top50", "cell_lines", "in_stable_genes_query",
             "both_tracks"]].head(25).to_string(index=False))


if __name__ == "__main__":
    main()
