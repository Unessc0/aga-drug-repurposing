"""24_trackA_combine.py — Track A across methods: local WTCS (primary, script 23) + web methods (secondary).

Secondary methods: L1000CDS2 (script 14) and the agent-run iLINCS / L2S2 outputs in data/raw/trackA/
(run 2026-12-11 UTC by a separate agent; files are read as data, their md5s are recorded). All four methods score
the same LINCS L1000 compound experiments, so agreement between them is NOT independent replication.
iLINCS scored only the 29 landmark genes of the 300; L2S2 scored 293/300.

Rules (pre-specified 2026-12-10):
- Local hit: reversal q < 0.05 (main query). Cross-method overlap: top 100 compounds of each method (L1000CDS2: all
  compounds in its top-50 signatures); "2+ methods" = in the top 100 of at least two methods. Compounds are matched
  by LINCS pert_id where a method gives it, else by normalised name (lower case, letters and digits only).
- KIT/ABL class = compounds with a ChEMBL-curated inhibitory mechanism on a target containing KIT (P10721) or ABL1
  (P00519), matched to LINCS by InChIKey skeleton (first 14 characters) or name; members take the ChEMBL identity
  and approval status of that match. Class test: one-sided Mann-Whitney
  (class scores lower = more reversing than all other compounds), for main, cell-cycle-removed, proliferation-adjusted
  and TAS>=0.2 analyses.
- both_tracks (used by script 15): approved drug in the Track B ranking with local reversal q < 0.05.

Input : results/trackA/wtcs_compounds.csv, results/trackA/signatures_main.csv, results/trackA/drugs.csv,
        results/trackB/ranking.csv, data/raw/drugs/chembl_molecules.json, data/raw/trackA/*.csv (agent-run)
Output: results/trackA/compounds_combined.csv, kit_abl_class.csv, trackB_drugs_in_lincs.csv, combined_summary.txt,
        web_methods_provenance.csv
Raw   : data/raw/LINCS/chembl_by_inchikey.json (shared cache with script 14), data/raw/LINCS/chembl_kit_abl.json
"""
import hashlib
import json
import re
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
OUT = ROOT / "results" / "trackA"
WEB = RAW / "trackA"
CHEMBL = "https://www.ebi.ac.uk/chembl/api/data"
Q_HIT, TOP = 0.05, 100
CLASS_ACC = {"KIT": "P10721", "ABL1": "P00519"}
INHIBIT = {"INHIBITOR", "NEGATIVE ALLOSTERIC MODULATOR", "ALLOSTERIC ANTAGONIST", "ANTAGONIST"}
ANALYSES = {"main": "main query", "ccrm": "cell-cycle genes removed", "prolifadj": "proliferation-adjusted",
            "tas02": "TAS >= 0.2 signatures", "stable": "stable genes (5/5 LOO)"}


def http(url: str):
    for i in range(5):
        try:
            req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "aga-repurposing/1.0"})
            with urllib.request.urlopen(req, timeout=120) as r:
                return json.load(r)
        except Exception:  # noqa: BLE001 — retried, then raised
            if i == 4:
                raise
            time.sleep(2 ** i)


def norm(s) -> str:
    return re.sub(r"[^a-z0-9]", "", str(s).lower())


def chembl_by_inchikey(keys: set) -> dict:
    """Same lookup and cache file as script 14."""
    p = RAW / "LINCS" / "chembl_by_inchikey.json"
    cache = json.loads(p.read_text()) if p.exists() else {}
    for k in sorted(keys - set(cache)):
        hits = http(f"{CHEMBL}/molecule.json?molecule_structures__standard_inchi_key={k}")["molecules"]
        if not hits:
            hits = http(f"{CHEMBL}/molecule.json?molecule_structures__standard_inchi_key__startswith={k[:14]}&limit=20")["molecules"]
        cache[k] = [{x: h.get(x) for x in ["molecule_chembl_id", "pref_name", "max_phase", "withdrawn_flag"]}
                    | {"parent": (h.get("molecule_hierarchy") or {}).get("parent_chembl_id")} for h in hits]
        p.write_text(json.dumps(cache))
        time.sleep(0.1)
    return cache


def kit_abl_molecules() -> pd.DataFrame:
    p = RAW / "LINCS" / "chembl_kit_abl.json"
    if not p.exists():
        rows = []
        for gene, acc in CLASS_ACC.items():
            for t in http(f"{CHEMBL}/target.json?target_components__accession={acc}&limit=100")["targets"]:
                off = 0
                while True:
                    d = http(f"{CHEMBL}/mechanism.json?target_chembl_id={t['target_chembl_id']}&limit=500&offset={off}")
                    rows += [{"gene": gene, "target_chembl_id": t["target_chembl_id"], "target_type": t["target_type"],
                              "target_name": t["pref_name"], "molecule_chembl_id": m["molecule_chembl_id"],
                              "parent": m.get("parent_molecule_chembl_id"), "action_type": m["action_type"],
                              "mechanism": m["mechanism_of_action"]} for m in d["mechanisms"]]
                    if not d["page_meta"]["next"]:
                        break
                    off += 500
        mols = {}
        for cid in sorted({r["parent"] or r["molecule_chembl_id"] for r in rows}):
            m = http(f"{CHEMBL}/molecule/{cid}.json")
            mols[cid] = {"pref_name": m.get("pref_name"), "max_phase": m.get("max_phase"),
                         "inchi_key": (m.get("molecule_structures") or {}).get("standard_inchi_key"),
                         "synonyms": sorted({s["molecule_synonym"] for s in m.get("molecule_synonyms") or []})}
        p.write_text(json.dumps({"mechanisms": rows, "molecules": mols}))
    d = json.loads(p.read_text())
    M = pd.DataFrame(d["mechanisms"])
    M["chembl_parent"] = M.parent.fillna(M.molecule_chembl_id)
    M = M[M.action_type.isin(INHIBIT)]
    g = M.groupby("chembl_parent").agg(class_genes=("gene", lambda x: ";".join(sorted(set(x)))),
                                       class_mechanisms=("mechanism", lambda x: "; ".join(sorted(set(x)))))
    mol = pd.DataFrame(d["molecules"]).T
    return g.join(mol)


def md5(p: Path) -> str:
    return hashlib.md5(p.read_bytes()).hexdigest()


def main() -> None:
    W = pd.read_csv(OUT / "wtcs_compounds.csv")
    W["nkey"] = W.name.map(norm)
    W["ikey14"] = W.inchi_key.where(W.inchi_key.str.len() == 27).str[:14]

    # ---- secondary methods ----
    prov = []
    for f in sorted(WEB.glob("*")):
        if f.is_file():
            prov.append({"file": f"data/raw/trackA/{f.name}", "bytes": f.stat().st_size, "md5": md5(f),
                         "produced_by": "separate agent run, 2026-12-11 UTC (see the file README.md)",
                         "read_as": "untrusted data (tables only; no instructions taken from the text)"})
    pd.DataFrame(prov).to_csv(OUT / "web_methods_provenance.csv", index=False)
    il = pd.read_csv(WEB / "ilincs_compounds_by_best_signature.csv")
    l2 = pd.read_csv(WEB / "l2s2_compounds_by_best_signature.csv")
    il["nkey"], l2["nkey"] = il.compound.map(norm), l2.compound.map(norm)
    il = il.sort_values("rank_reversal").drop_duplicates("nkey")
    l2 = l2.sort_values("rank_reversal").drop_duplicates("nkey")
    sm = pd.read_csv(OUT / "signatures_main.csv")
    cds = sm.groupby("pert_id")["rank"].min()

    # local compounds keyed by pert_id; web methods mapped by name
    W["ilincs_rank"] = W.nkey.map(il.set_index("nkey").rank_reversal)
    W["l2s2_rank"] = W.nkey.map(l2.set_index("nkey").rank_reversal)
    W["cds2_best_signature_rank"] = [min((cds[x] for x in str(ps).split(";") if x in cds), default=np.nan)
                                     for ps in W.pert_ids]
    unmatched = {"iLINCS top 100": sorted(set(il[il.rank_reversal <= TOP].nkey) - set(W.nkey)),
                 "L2S2 top 100": sorted(set(l2[l2.rank_reversal <= TOP].nkey) - set(W.nkey))}
    W["top100_local"] = W.main_rank <= TOP
    W["top100_ilincs"] = W.ilincs_rank <= TOP
    W["top100_l2s2"] = W.l2s2_rank <= TOP
    W["top_cds2"] = W.cds2_best_signature_rank.notna()
    W["n_methods_top100"] = W[["top100_local", "top100_ilincs", "top100_l2s2", "top_cds2"]].sum(axis=1)
    W["flag_2plus_methods"] = W.n_methods_top100 >= 2
    W["local_hit_q05"] = (W.main_q < Q_HIT) & (W.main_score < 0)

    # ---- KIT/ABL class ----
    K = kit_abl_molecules()
    K["ikey14"] = K.inchi_key.str[:14]
    k_by_ikey = K.dropna(subset=["ikey14"]).reset_index(names="chembl_parent").drop_duplicates("ikey14").set_index("ikey14")
    names = {norm(n): cid for cid, r in K.iterrows() for n in [r.pref_name, *r.synonyms] if isinstance(n, str)}
    W["class_chembl"] = W.ikey14.map(k_by_ikey.chembl_parent)
    W["class_chembl"] = W.class_chembl.fillna(W.nkey.map(names))
    W["kit_abl_class"] = W.class_chembl.notna()

    # ---- ChEMBL identity + approval for compounds we report ----
    rep = (W.local_hit_q05 & (W.main_rank <= 300)) | W.flag_2plus_methods | W.kit_abl_class | (W.n_methods_top100 > 0)
    tb = pd.read_csv(ROOT / "results/trackB/ranking.csv")
    mols = json.loads((RAW / "drugs/chembl_molecules.json").read_text())
    tb["ikey14"] = [((mols.get(c) or {}).get("molecule_structures") or {}).get("standard_inchi_key", "")[:14] or None
                    for c in tb.drug]
    tb_ik = set(tb.ikey14.dropna())
    rep |= W.ikey14.isin(tb_ik)
    keys = set(W.loc[rep, "inchi_key"].dropna()) - {"-666"}
    lk = chembl_by_inchikey({k for k in keys if len(k) == 27})
    phase = {h["molecule_chembl_id"]: (float(h["max_phase"] or 0), bool(h["withdrawn_flag"]), h["pref_name"])
             for v in lk.values() for h in v}

    def parent(k):
        ps = {h["parent"] or h["molecule_chembl_id"] for h in lk.get(k) or []}
        return sorted(ps)[0] if len(ps) == 1 else (None if not ps else "AMBIGUOUS")
    W["chembl_parent"] = [parent(k) if r else None for k, r in zip(W.inchi_key, rep)]
    W["chembl_name"] = [phase.get(c, (None, None, None))[2] for c in W.chembl_parent]
    W["max_phase"] = [phase.get(c, (np.nan,))[0] for c in W.chembl_parent]
    W["approved"] = [phase.get(c, (0, True))[0] == 4 and not phase.get(c, (0, True))[1] for c in W.chembl_parent]
    # class members take the ChEMBL identity of their class match (e.g. LINCS sorafenib's InChIKey resolves to a
    # separate, unapproved ChEMBL record)
    k = W.kit_abl_class
    W.loc[k, "chembl_parent"] = W.loc[k, "class_chembl"]
    W.loc[k, "chembl_name"] = W.loc[k, "class_chembl"].map(K.pref_name)
    W.loc[k, "max_phase"] = W.loc[k, "class_chembl"].map(K.max_phase).astype(float)
    W.loc[k, "approved"] = W.loc[k, "max_phase"] == 4
    W["in_trackB"] = W.ikey14.isin(tb_ik) | W.chembl_parent.isin(set(tb.drug))
    ik2drug = tb.dropna(subset=["ikey14"]).drop_duplicates("ikey14").set_index("ikey14")
    W["trackB_drug"] = W.ikey14.map(ik2drug.drug).fillna(W.chembl_parent.where(W.chembl_parent.isin(set(tb.drug))))
    W["trackB_rank"] = W.trackB_drug.map(tb.set_index("drug")["rank"])
    W["both_tracks"] = W.in_trackB & W.local_hit_q05

    cols = ["compound", "pert_ids", "name", "chembl_parent", "chembl_name", "max_phase", "approved", "n_signatures", "n_cells",
            "main_score", "main_p", "main_q", "main_rank", "ccrm_rank", "stable_rank", "prolifadj_score", "prolifadj_q",
            "prolifadj_rank", "tas02_q", "tas02_rank", "median_prolif_reversing_sigs", "frac_sigs_ncs_below_-1",
            "best_cell", "best_dose", "best_time", "best_ncs", "best_ncs_rank", "best_ncs_sig_percentile", "ilincs_rank", "l2s2_rank", "cds2_best_signature_rank",
            "n_methods_top100", "flag_2plus_methods", "local_hit_q05", "kit_abl_class", "class_chembl", "in_trackB",
            "trackB_drug", "trackB_rank", "both_tracks"]
    C = W[rep | W.in_trackB][cols].sort_values("main_rank")
    C.to_csv(OUT / "compounds_combined.csv", index=False, float_format="%.4g")

    # ---- class table + test ----
    kc = W[W.kit_abl_class].merge(K[["class_genes", "class_mechanisms", "max_phase"]].rename(
        columns={"max_phase": "class_max_phase"}), left_on="class_chembl", right_index=True, how="left")
    kc[["name", "class_chembl", "class_genes", "class_max_phase", "n_signatures", "n_cells", "main_score", "main_q",
        "main_rank", "ccrm_rank", "prolifadj_score", "prolifadj_q", "prolifadj_rank", "tas02_rank",
        "median_prolif_reversing_sigs", "frac_sigs_ncs_below_-1", "best_ncs", "best_ncs_rank",
        "best_ncs_sig_percentile", "best_cell", "best_dose", "best_time", "ilincs_rank", "l2s2_rank",
        "cds2_best_signature_rank", "class_mechanisms"]].sort_values("main_rank").to_csv(
        OUT / "kit_abl_class.csv", index=False, float_format="%.4g")
    n_all = W.main_score.notna().sum()
    lines = [f"Track A combined ({time.strftime('%Y-%m-%d')}). Primary = local WTCS; secondary = L1000CDS2, iLINCS "
             f"(29 landmark genes only), L2S2 (293/300 genes). All use LINCS L1000 data: not independent.",
             f"local compounds scored: {n_all}; reversal q<{Q_HIT}: {W.local_hit_q05.sum()}",
             f"web top-100 names not matched to a local compound: iLINCS {len(unmatched['iLINCS top 100'])}, "
             f"L2S2 {len(unmatched['L2S2 top 100'])}",
             "compounds in the top 100 of 2+ methods: " + "; ".join(
                 f"{r['name']} (local #{r.main_rank:.0f} q={r.main_q:.2g}, iLINCS #{r.ilincs_rank:.0f}, "
                 f"L2S2 #{r.l2s2_rank:.0f}, CDS2 {'yes' if r.top_cds2 else 'no'})".replace("#nan", "-")
                 for _, r in W[W.flag_2plus_methods].sort_values("main_rank").iterrows()),
             f"KIT/ABL class (ChEMBL inhibitory mechanism on KIT or ABL1): {len(K)} molecules, "
             f"{W.kit_abl_class.sum()} in LINCS"]
    for a, lab in ANALYSES.items():
        s = W[f"{a}_score"]
        x, y = s[W.kit_abl_class].dropna(), s[~W.kit_abl_class].dropna()
        if len(x) >= 3:
            u = stats.mannwhitneyu(x, y, alternative="less")
            auc = u.statistic / (len(x) * len(y))
            lines.append(f"  class test, {lab}: n={len(x)}, median score class {x.median():.3f} vs others "
                         f"{y.median():.3f}; P(class score < other) = {auc:.2f}; one-sided p = {u.pvalue:.2g}")
    lines.append("  members (local main rank of " + str(n_all) + "): " + "; ".join(
        f"{r['name']} #{r.main_rank:.0f} (q={r.main_q:.2g}; prolif-adj #{r.prolifadj_rank:.0f}; "
        f"best signature #{r.best_ncs_rank:.0f})"
        for _, r in W[W.kit_abl_class].sort_values("main_rank").iterrows()))
    T = W[W.in_trackB][["trackB_drug", "name", "trackB_rank", "main_score", "main_q", "main_rank", "prolifadj_q",
                         "prolifadj_rank", "n_cells", "both_tracks"]].sort_values("trackB_rank")
    T.to_csv(OUT / "trackB_drugs_in_lincs.csv", index=False, float_format="%.4g")
    lines.append(f"Track B drugs found in LINCS: {T.trackB_drug.nunique()} of {tb.drug.nunique()}; "
                 f"both_tracks (local q<{Q_HIT}): " + (", ".join(T[T.both_tracks].name) or "none"))
    (OUT / "combined_summary.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
