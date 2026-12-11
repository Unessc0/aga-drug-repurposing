"""15_shortlist.py — the phase-3 shortlist: top 10 approved drugs, annotated.

Rules (fixed in RESEARCH_LOG before results): Track B ranking order, with "found in both tracks" as the first
tie-breaker after evidence tier (both tracks = Track B drug with local-WTCS reversal q < 0.05, script 24; until
2026-12-10 it was the L1000CDS2 top 50); drugs whose only matched target is AR are positive controls (reported separately);
at most 2 drugs per target gene; drugs in EXCLUDED (published evidence against, with PMID) are skipped.
Input : results/trackB/ranking.csv, results/trackB/links.csv, results/trackA/compounds_combined.csv (script 24),
        results/trackA/drugs.csv (L1000CDS2), data/raw/drugs/chembl_molecules.json
Run after scripts 22-24 (run_all.sh does).
Output: results/shortlist.csv           the 10 drugs
        results/shortlist_context.csv   same annotation for the positive controls, excluded drugs, approved Track A
                                        reversers (local WTCS; L1000CDS2; 2+ methods) and approved KIT/ABL inhibitors
Raw   : data/raw/drugs/annotation_cache.json (ChEMBL ATC/indications, PubMed counts; cached)
"""
import json
import re
import time
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "drugs"
RES = ROOT / "results"
N_SHORT = 10
N_CONTEXT_WTCS = 10  # approved local-WTCS reversers (q < 0.05) annotated in shortlist_context.csv
CAP_PER_TARGET = 2
CHEMBL = "https://www.ebi.ac.uk/chembl/api/data"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
# "hair cell(s)" = sensory cells of the inner ear, not hair: excluded (correction, see RESEARCH_LOG 2026-12-10)
HAIR = ('(alopecia[mh] OR alopecia[tiab] OR hair[mh] OR "hair follicle"[tiab] OR "hair follicles"[tiab] '
        'OR "hair growth"[tiab] OR "hair loss"[tiab] OR hypertrichosis[tiab] OR scalp[tiab]) '
        'NOT ("hair cell"[tiab] OR "hair cells"[tiab])')
SKIN = "(skin[tiab] OR dermatol*[tiab] OR cutaneous[tiab] OR topical[tiab])"
FORM_WORDS = r"\b(ANHYDROUS|HYDROCHLORIDE|MESYLATE|MALEATE|SODIUM|POTASSIUM|CITRATE|TOSYLATE|PHOSPHATE|ACETATE|SULFATE)\b"
POSITIVE_CONTROLS = ["CHEMBL409", "CHEMBL3590187"]
# Drugs dropped on published evidence against them (kept in Track B ranking.csv; listed in shortlist_context.csv).
EXCLUDED = {
    "CHEMBL3137309": "venetoclax: BCL2 inhibition kills hair-follicle bulge stem cells and impairs hair regrowth "
                     "in mice (PMID 34342114); BCL2 up in balding scalp likely marks surviving stem cells, "
                     "not a defect to reverse (RESEARCH_LOG 2026-12-10)",
}

CACHE_P = RAW / "annotation_cache.json"
CACHE = json.loads(CACHE_P.read_text()) if CACHE_P.exists() else {}


def get(url):
    if url not in CACHE:
        for i in range(5):
            try:
                with urllib.request.urlopen(url, timeout=120) as r:
                    CACHE[url] = json.load(r)
                break
            except Exception:  # noqa: BLE001 — retried, then raised
                if i == 4:
                    raise
                time.sleep(2 ** i)
        CACHE_P.write_text(json.dumps(CACHE))
        time.sleep(0.35)  # NCBI: max 3 requests/s without a key
    return CACHE[url]


def search_name(pref_name: str) -> str:
    return re.sub(r"\s+", " ", re.sub(FORM_WORDS, "", pref_name.upper())).strip().lower()


TITLE_HAIR = re.compile(r"\b(hair(?!\s+cells?\b)|alopecia|hypertrichosis|scalp|follic\w*|baldness)", re.I)
TITLE_SKIN = re.compile(r"\b(skin|derm\w*|cutaneous|topical\w*)", re.I)


def key_paper(query: str, title_re) -> str:
    """Highest PubMed 'Best Match' hit (of the top 20) whose title has a hair (or skin) term."""
    ids = get(f"{EUTILS}/esearch.fcgi?db=pubmed&retmode=json&sort=relevance&retmax=20&term={urllib.parse.quote(query)}")
    ids = ids["esearchresult"]["idlist"]
    if not ids:
        return ""
    summ = get(f"{EUTILS}/esummary.fcgi?db=pubmed&retmode=json&id={','.join(ids)}")["result"]
    for i in ids:
        d = summ[i]
        if title_re.search(d.get("title", "")):
            return f"PMID {i} ({d.get('pubdate', '')[:4]}, {d.get('source', '')}): {d.get('title', '')}"
    return "none of the top 20 hits has the term in its title"


def pubmed(name: str) -> dict:
    q_hair = f'"{name}"[tiab] AND {HAIR}'
    q_skin = f'"{name}"[tiab] AND {SKIN}'
    h = get(f"{EUTILS}/esearch.fcgi?db=pubmed&retmode=json&retmax=0&term={urllib.parse.quote(q_hair)}")
    s = get(f"{EUTILS}/esearch.fcgi?db=pubmed&retmode=json&retmax=0&term={urllib.parse.quote(q_skin)}")
    nh, ns = int(h["esearchresult"]["count"]), int(s["esearchresult"]["count"])
    paper = key_paper(q_hair, TITLE_HAIR) if nh else ""
    if nh and paper.startswith("none"):
        paper = "hair query: " + paper
    elif not nh and ns:
        paper = "no hair papers; skin: " + key_paper(q_skin, TITLE_SKIN)
    return {"pubmed_hair_hits": nh, "pubmed_skin_hits": ns, "key_paper": paper, "pubmed_query_hair": q_hair}


def chembl_info(cid: str, mol: dict) -> dict:
    ind = get(f"{CHEMBL}/drug_indication.json?molecule_chembl_id={cid}&max_phase_for_ind=4&limit=100")
    uses = sorted({i["mesh_heading"] for i in ind["drug_indications"] if i.get("mesh_heading")})
    atc = mol.get("atc_classifications") or []
    atc_desc = ""
    if atc:
        a = get(f"{CHEMBL}/atc_class/{atc[0]}.json")
        atc_desc = f"{atc[0]} {a.get('level1_description', '')} > {a.get('level3_description', '')}"
    props = mol.get("molecule_properties") or {}
    mw = float(props["full_mwt"]) if props.get("full_mwt") else np.nan
    mtype = mol.get("molecule_type") or ""
    if mol.get("topical"):
        top = "yes: an approved topical product exists"
    elif mtype == "Small molecule" and mw <= 500:
        top = f"plausible: small molecule, {mw:.0f} Da (<=500 Da rule of thumb), logP {props.get('alogp')}; untested on scalp"
    else:
        top = f"unlikely: {mtype or 'unknown type'}" + (f", {mw:.0f} Da" if mw == mw else "")
    return {"approved_for": "; ".join(uses[:4]) + (" ..." if len(uses) > 4 else ""), "atc": atc_desc,
            "first_approval": mol.get("first_approval"), "molecule_type": mtype, "mw": mw, "topical_use": top,
            "systemic_concern": "antineoplastic/immunomodulating (ATC L)" if atc and atc[0].startswith("L") else ""}


def main() -> None:
    R = pd.read_csv(RES / "trackB/ranking.csv")
    L = pd.read_csv(RES / "trackB/links.csv", dtype={"entrez": str})
    A = pd.read_csv(RES / "trackA/drugs.csv")
    C = pd.read_csv(RES / "trackA/compounds_combined.csv")
    mols = json.loads((RAW / "chembl_molecules.json").read_text())
    both = set(C[C.both_tracks].trackB_drug.dropna())
    R["both_tracks"] = R.drug.isin(both)
    tbc = C.dropna(subset=["trackB_drug"]).sort_values("main_rank").drop_duplicates("trackB_drug").set_index("trackB_drug")
    R["trackA_wtcs_rank"] = R.drug.map(tbc.main_rank)
    R["trackA_wtcs_q"] = R.drug.map(tbc.main_q)
    a_ok = A[A.chembl_parent.notna() & (A.chembl_parent != "AMBIGUOUS")]
    R["trackA_cds2_rank"] = R.drug.map(a_ok.groupby("chembl_parent").best_rank.min())
    R = R.sort_values(["best_tier", "both_tracks", "curated", "max_abs_z", "n_sources", "drug_name"],
                      ascending=[True, False, False, False, False, True])

    chosen, per_target = [], {}
    for _, r in R.iterrows():
        if r.positive_control_only or r.drug in EXCLUDED:
            continue
        tg = r.target_genes.split(";")
        if any(per_target.get(t, 0) >= CAP_PER_TARGET for t in tg):
            continue
        chosen.append(r)
        for t in tg:
            per_target[t] = per_target.get(t, 0) + 1
        if len(chosen) == N_SHORT:
            break
    S = pd.DataFrame(chosen).reset_index(drop=True)
    print(f"Shortlist: {len(S)} drugs (skipped {R.positive_control_only.sum()} AR-only positive controls, "
          f"{R.drug.isin(EXCLUDED).sum()} excluded on evidence; cap {CAP_PER_TARGET}/target)")

    def annotate(cid, name, extra):
        mol = mols.get(cid) or get(f"{CHEMBL}/molecule/{cid}.json")
        return {**extra, **chembl_info(cid, mol), **pubmed(search_name(name))}

    rows = []
    for i, r in S.iterrows():
        m = L[(L.drug == r.drug) & (L.direction_check == "match")]
        direction = "; ".join(f"{a} {s} ({d.replace('_', ' ')}): {ac} -> match"
                              for s, d, a, ac in zip(m.symbol, m.direction, m.wanted_action, m.actions_raw))
        flags = []
        if not r.curated:
            flags.append("link only in DGIdb (not ChEMBL-curated)")
        if r.group_target_only:
            flags.append("mechanism annotated to a protein group, not the single protein")
        if re.search(r"hydrolytic|proteolytic", str(r.mechanisms), re.I):
            flags.append("enzyme that digests structural proteins (collagen/laminin), not a signalling drug")
        rows.append(annotate(r.drug, r.drug_name, {
            "shortlist_rank": i + 1, "drug": r.drug_name, "chembl_id": r.drug, "target_genes": r.target_genes,
            "evidence_tier": "1: GWAS + expression" if r.best_tier == 1 else "2: expression only (both datasets)",
            "tier1_targets": r.tier1_targets if isinstance(r.tier1_targets, str) else "",
            "direction_check": direction, "curated_link": r.curated, "link_sources_n": r.n_sources,
            "trackB_rank": r["rank"], "both_tracks": r.both_tracks, "trackA_wtcs_rank": r.trackA_wtcs_rank,
            "trackA_wtcs_q": r.trackA_wtcs_q, "trackA_cds2_rank": r.trackA_cds2_rank,
            "mechanism": r.mechanisms, "review_flags": "; ".join(flags)}))
    out = pd.DataFrame(rows)
    for i, row in out.iterrows():
        if row.systemic_concern:
            out.loc[i, "review_flags"] = "; ".join(x for x in [row.review_flags, "systemic use: " + row.systemic_concern] if x)
    cols = ["shortlist_rank", "drug", "chembl_id", "target_genes", "evidence_tier", "tier1_targets", "direction_check",
            "both_tracks", "trackB_rank", "trackA_wtcs_rank", "trackA_wtcs_q", "trackA_cds2_rank", "curated_link", "link_sources_n", "mechanism",
            "approved_for", "atc", "first_approval", "pubmed_hair_hits", "pubmed_skin_hits",
            "key_paper", "topical_use", "molecule_type", "mw", "review_flags", "pubmed_query_hair"]
    out[cols].to_csv(RES / "shortlist.csv", index=False, float_format="%.4g")

    # ---- context: positive controls and approved Track A hits ----
    ctx = []
    for cid in POSITIVE_CONTROLS:
        r = R[R.drug == cid].iloc[0]
        ctx.append(annotate(cid, r.drug_name, {"group": "positive control (AR antagonist)", "drug": r.drug_name,
                                               "chembl_id": cid, "trackB_rank": r["rank"],
                                               "trackB_percentile": r.percentile, "target_genes": r.target_genes}))
    for cid, why in EXCLUDED.items():
        r = R[R.drug == cid]
        if r.empty:
            continue
        r = r.iloc[0]
        ctx.append(annotate(cid, r.drug_name, {"group": "excluded: published evidence against", "drug": r.drug_name,
                                               "chembl_id": cid, "trackB_rank": r["rank"],
                                               "trackB_percentile": r.percentile, "target_genes": r.target_genes,
                                               "excluded_reason": why}))
    def wtcs_cols(c):
        return {"trackA_wtcs_rank": c.main_rank, "trackA_wtcs_score": c.main_score, "trackA_wtcs_q": c.main_q,
                "trackA_prolifadj_rank": c.prolifadj_rank, "trackA_prolifadj_q": c.prolifadj_q,
                "trackA_n_cells": c.n_cells, "trackA_best_cell": c.best_cell, "ilincs_rank": c.ilincs_rank,
                "l2s2_rank": c.l2s2_rank, "cds2_best_signature_rank": c.cds2_best_signature_rank,
                "n_methods_top100": c.n_methods_top100}
    ok = C[C.approved & C.chembl_parent.notna() & (C.chembl_parent != "AMBIGUOUS")].sort_values("main_rank")
    ok = ok.drop_duplicates("chembl_parent")
    groups = [("Track A primary: approved local-WTCS reverser (q<0.05), top " + str(N_CONTEXT_WTCS),
               ok[ok.local_hit_q05].head(N_CONTEXT_WTCS)),
              ("Track A: approved, top 100 in 2+ methods (not independent)", ok[ok.flag_2plus_methods]),
              ("KIT/ABL inhibitor (approved; cross-track check)", ok[ok.kit_abl_class])]
    for g, df in groups:
        for _, c in df.iterrows():
            ctx.append(annotate(c.chembl_parent, c.chembl_name or c["name"],
                                {"group": g, "drug": c.chembl_name or c["name"], "chembl_id": c.chembl_parent,
                                 **wtcs_cols(c)}))
    for _, a in A[A.approved].iterrows():
        c = C[C.chembl_parent == a.chembl_parent]
        ctx.append(annotate(a.chembl_parent, a["name"], {"group": "Track A secondary: L1000CDS2 approved hit (top 50)",
                                                         "drug": a["name"], "chembl_id": a.chembl_parent,
                                                         "trackA_cds2_rank": a.best_rank,
                                                         "trackA_signatures_top50": a.n_signatures_top50,
                                                         "trackA_cell_lines": a.cell_lines,
                                                         "in_stable_genes_query": a.in_stable_genes_query,
                                                         **(wtcs_cols(c.iloc[0]) if len(c) else {})}))
    pd.DataFrame(ctx).to_csv(RES / "shortlist_context.csv", index=False, float_format="%.4g")

    pd.set_option("display.width", 250)
    pd.set_option("display.max_colwidth", 60)
    print(out[["shortlist_rank", "drug", "target_genes", "evidence_tier", "both_tracks", "pubmed_hair_hits",
               "pubmed_skin_hits", "topical_use"]].to_string(index=False))
    print()
    print(pd.DataFrame(ctx)[["group", "drug", "pubmed_hair_hits", "pubmed_skin_hits", "topical_use"]].to_string(index=False))


if __name__ == "__main__":
    main()
