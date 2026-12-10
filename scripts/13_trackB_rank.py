"""13_trackB_rank.py — match drugs to Track B genes, check direction, rank, run the positive-control gate.

Input : results/trackB/gene_set.csv, data/raw/drugs/* (from 12)
Output: results/trackB/links.csv          every drug-gene link found, with action and direction check
        results/trackB/ranking.csv        approved, direction-matched drugs, ranked (Track B only)
        results/trackB/positive_control.txt
Exit code 2 if bicalutamide or clascoterone is not in the top 10 % (the gate in RESEARCH_LOG).
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "drugs"
OUT = ROOT / "results" / "trackB"
POSITIVE_CONTROLS = {"CHEMBL409": "BICALUTAMIDE", "CHEMBL3590187": "CLASCOTERONE"}
GATE = 0.10

INHIBIT = {"INHIBITOR", "ANTAGONIST", "BLOCKER", "NEGATIVE ALLOSTERIC MODULATOR", "INVERSE AGONIST", "DEGRADER",
           "ANTISENSE INHIBITOR", "RNAI INHIBITOR", "HYDROLYTIC ENZYME", "PROTEOLYTIC ENZYME",
           # DGIdb wording
           "NEGATIVE MODULATOR", "ANTISENSE OLIGONUCLEOTIDE", "SUPPRESSOR", "CHANNEL BLOCKER", "GATING INHIBITOR",
           "INHIBITORY ALLOSTERIC MODULATOR", "CLEAVAGE"}
ACTIVATE = {"AGONIST", "PARTIAL AGONIST", "ACTIVATOR", "POSITIVE ALLOSTERIC MODULATOR", "OPENER", "STABILISER",
            "EXOGENOUS PROTEIN", "EXOGENOUS GENE",
            "POSITIVE MODULATOR", "INDUCER", "STIMULATOR", "POTENTIATOR", "ALLOSTERIC MODULATOR (POSITIVE)"}


def action_class(a: str) -> str:
    a = (a or "").upper().strip()
    return "inhibit" if a in INHIBIT else "activate" if a in ACTIVATE else "unclear"


def main() -> int:
    genes = pd.read_csv(OUT / "gene_set.csv", dtype={"entrez": str}).set_index("entrez")
    mols = json.loads((RAW / "chembl_molecules.json").read_text())
    name_lk = json.loads((RAW / "chembl_name_lookup.json").read_text())

    def parent(cid):
        m = mols.get(cid)
        p = ((m or {}).get("molecule_hierarchy") or {}).get("parent_chembl_id")
        return p or cid

    rows = []
    for e, g in genes.iterrows():
        tgt = {t["target_chembl_id"]: t["target_type"]
               for t in json.loads((RAW / "chembl_targets" / f"{e}.json").read_text())}
        for m in json.loads((RAW / "chembl_mechanisms" / f"{e}.json").read_text()):
            rows.append({"entrez": e, "drug": parent(m["parent_molecule_chembl_id"] or m["molecule_chembl_id"]),
                         "source": "ChEMBL", "action_raw": m["action_type"],
                         "mechanism": m["mechanism_of_action"],
                         "target_type": tgt.get(m["target_chembl_id"], "")})
        t = json.loads((RAW / "opentargets" / f"{e}.json").read_text())["data"]["target"] or {}
        for r in (t.get("drugAndClinicalCandidates") or {}).get("rows", []):
            moas = [x for x in (r["drug"].get("mechanismsOfAction") or {}).get("rows", [])
                    if any(tt["id"] == g.ensembl for tt in x["targets"])]
            for x in moas or [{"actionType": None, "mechanismOfAction": None}]:
                rows.append({"entrez": e, "drug": parent(r["drug"]["id"]), "source": "OpenTargets",
                             "action_raw": x["actionType"], "mechanism": x["mechanismOfAction"], "target_type": ""})
    dg = json.loads((RAW / "dgidb.json").read_text())["data"]["genes"]["nodes"]
    sym2e = {s: e for e, s in genes.symbol.items()}
    unmapped = 0
    for n in dg:
        e = sym2e.get(n["name"])
        if e is None:
            continue
        for i in n["interactions"]:
            cid = (i["drug"]["conceptId"] or "")
            if cid.lower().startswith("chembl:"):
                ids = [cid.split(":", 1)[1].upper()]
            else:
                ids = name_lk.get(i["drug"]["name"], [])
            pids = sorted({parent(x) for x in ids})
            if len(pids) != 1:
                unmapped += 1
                continue
            types = sorted({t["type"] for t in i["interactionTypes"]})
            classes = {action_class(t) for t in types} - {"unclear"}
            rows.append({"entrez": e, "drug": pids[0], "source": "DGIdb",
                         "action_raw": ";".join(types) or None,
                         "mechanism": ";".join(sorted(s["sourceDbName"] for s in i["sources"])),
                         "target_type": "",
                         "_class": classes.pop() if len(classes) == 1 else "unclear"})
    L = pd.DataFrame(rows)
    L["action_class"] = [c if isinstance(c, str) else action_class(a) for c, a in
                         zip(L.get("_class", pd.Series([np.nan] * len(L))), L.action_raw)]
    L = L.drop(columns=[c for c in ["_class"] if c in L])
    print(f"Raw links: {len(L)} ({L.source.value_counts().to_dict()}); DGIdb drugs not mapped to one ChEMBL parent: {unmapped}")

    # ---- collapse to one row per drug-gene pair ----
    def agg(d):
        cur = d[d.source.isin(["ChEMBL", "OpenTargets"])]
        cur_cls = set(cur.action_class) - {"unclear"}
        dg_cls = set(d[d.source == "DGIdb"].action_class) - {"unclear"}
        if cur_cls:
            cls, curated = (cur_cls.pop() if len(cur_cls) == 1 else "conflicting"), True
        else:
            cls, curated = (dg_cls.pop() if len(dg_cls) == 1 else ("conflicting" if dg_cls else "unclear")), False
        return pd.Series({"action_class": cls, "curated": curated,
                          "sources": ";".join(sorted(set(d.source))), "n_sources": d.source.nunique(),
                          "actions_raw": ";".join(sorted({str(a) for a in d.action_raw if a})),
                          "mechanism": ";".join(sorted({str(m) for m in d[d.source != "DGIdb"].mechanism if m})),
                          "dgidb_sources": ";".join(sorted({x for m in d[d.source == "DGIdb"].mechanism if m
                                                             for x in str(m).split(";")})),
                          "target_types": ";".join(sorted({t for t in d.target_type if t}))})
    P = L.groupby(["entrez", "drug"]).apply(agg, include_groups=False).reset_index()
    P = P.join(genes[["symbol", "tier", "direction", "wanted_action", "usable", "consensus_z"]], on="entrez")

    def mol(cid, key, default=None):
        return (mols.get(cid) or {}).get(key, default)
    P["drug_name"] = [mol(c, "pref_name") or c for c in P.drug]
    P["max_phase"] = [float(mol(c, "max_phase") or 0) for c in P.drug]
    P["withdrawn"] = [bool(mol(c, "withdrawn_flag")) for c in P.drug]
    P["approved"] = (P.max_phase == 4) & ~P.withdrawn
    P["direction_check"] = np.select(
        [~P.usable, P.action_class == P.wanted_action, P.action_class.isin(["inhibit", "activate"])],
        ["blocked: structural gene", "match", "MISMATCH"], "unclear")
    # ChEMBL annotated the mechanism to a protein family / complex / selectivity group, not this protein alone
    P["group_target_only"] = P.target_types.str.len().gt(0) & ~P.target_types.str.contains("SINGLE PROTEIN")
    P.sort_values(["symbol", "drug_name"]).to_csv(OUT / "links.csv", index=False, float_format="%.4g")
    A = P[P.approved]
    print(f"Drug-gene pairs: {len(P)}; approved: {len(A)} -> direction match {int((A.direction_check == 'match').sum())}, "
          f"mismatch {int((A.direction_check == 'MISMATCH').sum())}, unclear {int((A.direction_check == 'unclear').sum())}, "
          f"blocked structural {int((A.direction_check == 'blocked: structural gene').sum())}")

    # ---- rank approved, direction-matched drugs ----
    M = A[A.direction_check == "match"].copy()
    M["abs_z"] = M.consensus_z.abs()

    def drug_row(d):
        best = d[d.tier == d.tier.min()]
        return pd.Series({
            "drug_name": d.drug_name.iloc[0], "best_tier": int(d.tier.min()),
            "curated": bool(best.curated.any()),
            "max_abs_z": best.abs_z.max(), "n_sources": int(best.n_sources.max()),
            "targets": ";".join(f"{s}({w})" for s, w in sorted(set(zip(d.symbol, d.wanted_action)))),
            "target_genes": ";".join(sorted(set(d.symbol))),
            "n_targets": d.symbol.nunique(),
            "tier1_targets": ";".join(sorted(set(d[d.tier == 1].symbol))),
            "mechanisms": ";".join(sorted({m for m in d.mechanism if m})),
            "group_target_only": bool(d.group_target_only.all()),
            "dgidb_sources": ";".join(sorted({x for v in d.dgidb_sources if v for x in v.split(";")})),
            "positive_control_only": set(d.symbol) == {"AR"}})
    R = M.groupby("drug").apply(drug_row, include_groups=False).reset_index()
    R = R.sort_values(["best_tier", "curated", "max_abs_z", "n_sources", "drug_name"],
                      ascending=[True, False, False, False, True]).reset_index(drop=True)
    key = list(zip(R.best_tier, ~R.curated, -R.max_abs_z.round(6)))
    R["rank"] = pd.Series(key).rank(method="min").astype(int).values  # ties on tier, curated, |z| share a rank
    R["percentile"] = R["rank"] / len(R)
    R.to_csv(OUT / "ranking.csv", index=False, float_format="%.4g")
    print(f"Ranked drugs: {len(R)} (tier 1: {(R.best_tier == 1).sum()}, tier 2: {(R.best_tier == 2).sum()}; "
          f"positive-control-only (AR): {R.positive_control_only.sum()})")

    # ---- positive control gate ----
    lines, ok = [], True
    for cid, nm in POSITIVE_CONTROLS.items():
        r = R[R.drug == cid]
        if r.empty:
            why = P[(P.drug == cid)][["symbol", "direction_check", "approved", "sources"]].to_dict("records")
            lines.append(f"{nm} ({cid}): NOT RANKED. Links found: {why}")
            ok = False
        else:
            r = r.iloc[0]
            inside = r.percentile <= GATE
            ok &= inside
            lines.append(f"{nm} ({cid}): rank {r['rank']} of {len(R)} (top {r.percentile:.1%}) — "
                         f"{'PASS' if inside else 'FAIL'}; tier {r.best_tier}, curated {r.curated}, sources {r.n_sources}")
    agon = P[(P.symbol == "AR") & P.approved & (P.direction_check == "MISMATCH")].drug_name.tolist()
    lines.append(f"AR agonists correctly rejected (direction mismatch): {len(agon)} ({', '.join(sorted(agon)[:8])}...)")
    lines.append(f"Gate (top {GATE:.0%}): {'PASSED' if ok else 'FAILED'}")
    (OUT / "positive_control.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    print("\nTop 25:")
    pd.set_option("display.width", 220)
    print(R.head(25)[["rank", "drug_name", "best_tier", "curated", "max_abs_z", "n_sources", "targets",
                      "positive_control_only", "group_target_only"]].to_string(index=False))
    return 0 if ok else 2


if __name__ == "__main__":
    sys.exit(main())
