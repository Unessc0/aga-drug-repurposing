"""04_signature.py — combine per-dataset DE results into the balding signature.

Input : results/de/{GSE36169,GSE90594,GSE78722}_limma.csv  (from scripts 02, 03)
        data/raw/LINCS/GSE92742_Broad_LINCS_gene_info.txt.gz (from 01)
Output: results/signature.csv          long table: one row per gene per dataset, plus 'consensus' rows
        results/top150_up.txt          CLUE query input: up in balding (LINCS symbols, one per line)
        results/top150_down.txt        CLUE query input: down in balding
        results/top150_details.csv     per-dataset effect sizes for every gene in the two lists
        results/sensitivity_3datasets.txt  overlap with lists built from all three datasets

Consensus = equal-weight Stouffer over the scalp-biopsy datasets GSE36169 + GSE90594
(genes measured in both). GSE78722 is reported but not combined: see RESEARCH_LOG.md (2026-12-07).
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm, false_discovery_control

ROOT = Path(__file__).resolve().parents[1]
DE = ROOT / "results" / "de"
OUT = ROOT / "results"
CORE = ["GSE36169", "GSE90594"]
ALL = ["GSE36169", "GSE90594", "GSE78722"]
N_TOP = 150
FDR_MAX = 0.05
# Hemoglobin mRNA comes from blood in the biopsy, not from scalp cells; a drug acting on a
# cultured cell line cannot "reverse" it. Kept in signature.csv, excluded from the CLUE lists.
HEMOGLOBIN = {"HBA1", "HBA2", "HBB", "HBD", "HBG1", "HBG2", "HBE1", "HBZ", "HBM", "HBQ1"}


def load(gse: str) -> pd.DataFrame:
    d = pd.read_csv(DE / f"{gse}_limma.csv", dtype={"entrez": str})
    # signed z-score: two-sided moderated-t p-value -> |z|, sign from the t statistic
    d["z"] = np.sign(d["t"]) * norm.isf(d["P.Value"] / 2)
    return d.set_index("entrez")


def consensus(tabs: dict, sets: list) -> pd.DataFrame:
    common = sorted(set.intersection(*(set(tabs[g].index) for g in sets)))
    z = pd.concat({g: tabs[g].loc[common, "z"] for g in sets}, axis=1)
    lfc = pd.concat({g: tabs[g].loc[common, "logFC"] for g in sets}, axis=1)
    c = pd.DataFrame(index=pd.Index(common, name="entrez"))
    c["symbol"] = tabs[sets[0]].loc[common, "symbol"]
    c["z"] = z.sum(axis=1) / np.sqrt(len(sets))
    c["logFC"] = lfc.mean(axis=1)  # note: platforms compress fold changes differently
    c["p_value"] = 2 * norm.sf(c["z"].abs())
    c["fdr"] = false_discovery_control(c["p_value"].clip(lower=1e-300), method="bh")
    c["direction_agrees"] = (np.sign(lfc).nunique(axis=1) == 1)
    return c


def top_lists(c: pd.DataFrame, bing: pd.DataFrame):
    ok = c[(c["fdr"] < FDR_MAX) & c["direction_agrees"] & ~c["symbol"].isin(HEMOGLOBIN)]
    ok = ok.join(bing, how="inner")  # only genes CLUE can use
    ok = ok.reindex(ok["z"].abs().sort_values(ascending=False).index)
    up = ok[ok["z"] > 0].head(N_TOP)
    down = ok[ok["z"] < 0].head(N_TOP)
    return up, down, ok


def main() -> None:
    tabs = {g: load(g) for g in ALL}

    gi = pd.read_csv(ROOT / "data/raw/LINCS/GSE92742_Broad_LINCS_gene_info.txt.gz", sep="\t",
                     dtype={"pr_gene_id": str})
    bing = gi[gi["pr_is_bing"] == 1].set_index("pr_gene_id")[["pr_gene_symbol"]]
    print(f"LINCS BING genes: {len(bing)}")

    core = consensus(tabs, CORE)
    up, down, eligible = top_lists(core, bing)
    n_sig = ((core["fdr"] < FDR_MAX) & core["direction_agrees"]).sum()
    print(f"Consensus ({' + '.join(CORE)}): {len(core)} shared genes; "
          f"{n_sig} at FDR<{FDR_MAX} with agreeing direction; {len(eligible)} of those are BING genes "
          f"(after removing hemoglobin)")
    print(f"Lists: {len(up)} up, {len(down)} down")

    # ---- signature.csv: long format ----
    rows = []
    for g in ALL:
        t = tabs[g]
        rows.append(pd.DataFrame({"gene_symbol": t["symbol"], "entrez": t.index, "logFC": t["logFC"],
                                  "p_value": t["P.Value"], "fdr": t["adj.P.Val"], "dataset": g}))
    rows.append(pd.DataFrame({"gene_symbol": core["symbol"], "entrez": core.index, "logFC": core["logFC"],
                              "p_value": core["p_value"], "fdr": core["fdr"],
                              "dataset": "consensus_" + "+".join(CORE),
                              "consensus_z": core["z"], "direction_agrees": core["direction_agrees"]}))
    sig = pd.concat(rows, ignore_index=True).sort_values(["dataset", "p_value"])
    sig.to_csv(OUT / "signature.csv", index=False, float_format="%.6g")

    # ---- CLUE input lists (LINCS symbols so CLUE recognises them) ----
    (OUT / "top150_up.txt").write_text("\n".join(up["pr_gene_symbol"]) + "\n")
    (OUT / "top150_down.txt").write_text("\n".join(down["pr_gene_symbol"]) + "\n")

    # ---- details: effect size in each dataset for every list gene ----
    det = pd.concat([up.assign(list="up"), down.assign(list="down")])
    det = det[["list", "symbol", "pr_gene_symbol", "z", "logFC", "fdr"]].rename(
        columns={"z": "consensus_z", "logFC": "consensus_logFC", "fdr": "consensus_fdr",
                 "pr_gene_symbol": "lincs_symbol"})
    for g in ALL:
        t = tabs[g]
        det[f"{g}_logFC"] = t["logFC"].reindex(det.index)
        det[f"{g}_fdr"] = t["adj.P.Val"].reindex(det.index)
    # flag genes resting on one dataset: significant in only one of the two at FDR<0.05
    det["weak_flag"] = np.where((det[[f"{g}_fdr" for g in CORE]] < 0.05).sum(axis=1) < 2,
                                "significant in only one dataset", "")
    det.to_csv(OUT / "top150_details.csv", float_format="%.4g")
    for lst in ["up", "down"]:
        d = det[det["list"] == lst]
        print(f"  {lst}: {(d['weak_flag'] == '').sum()} genes significant in both datasets, "
              f"{(d['weak_flag'] != '').sum()} in only one; median |logFC| GSE36169 "
              f"{d['GSE36169_logFC'].abs().median():.2f}, GSE90594 {d['GSE90594_logFC'].abs().median():.2f}")

    # ---- sensitivity: lists built from all three datasets ----
    c3 = consensus(tabs, ALL)
    up3, down3, _ = top_lists(c3, bing)
    o_up = len(set(up.index) & set(up3.index))
    o_dn = len(set(down.index) & set(down3.index))
    msg = (f"Sensitivity: consensus over all three datasets ({len(c3)} shared genes) gives "
           f"{len(up3)} up / {len(down3)} down; overlap with main lists: up {o_up}/{len(up)}, "
           f"down {o_dn}/{len(down)}\n")
    (OUT / "sensitivity_3datasets.txt").write_text(msg)
    print(msg, end="")


if __name__ == "__main__":
    main()
