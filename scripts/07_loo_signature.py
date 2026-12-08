"""07_loo_signature.py — how stable are the CLUE lists when one man is left out of GSE36169?

For each of the 5 leave-one-man-out GSE36169 results (from 06), rebuild the consensus with GSE90594
exactly as 04_signature.py does, and compare the new top-150 lists with the originals.

Input : results/loo/GSE36169_drop_S<k>_limma.csv, results/de/*_limma.csv, LINCS gene info
Output: results/loo/loo_summary.csv          Jaccard overlap and retention per left-out man
        results/loo/list_stability.csv       every original list gene: how many of the 5 reruns keep it
        results/loo/dropped_without_S1.csv   original list genes that leave the lists when Subject 1 is removed
"""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

ROOT = Path(__file__).resolve().parents[1]
LOO = ROOT / "results" / "loo"

# reuse the exact consensus / list functions of script 04
_spec = importlib.util.spec_from_file_location("sig04", ROOT / "scripts" / "04_signature.py")
sig04 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(sig04)


def load_table(path: Path) -> pd.DataFrame:
    d = pd.read_csv(path, dtype={"entrez": str})
    d["z"] = np.sign(d["t"]) * norm.isf(d["P.Value"] / 2)
    return d.set_index("entrez")


def jaccard(a: set, b: set) -> float:
    return len(a & b) / len(a | b) if a | b else np.nan


def main() -> None:
    gi = pd.read_csv(ROOT / "data/raw/LINCS/GSE92742_Broad_LINCS_gene_info.txt.gz", sep="\t",
                     dtype={"pr_gene_id": str})
    bing = gi[gi["pr_is_bing"] == 1].set_index("pr_gene_id")[["pr_gene_symbol"]]

    base = {g: sig04.load(g) for g in sig04.CORE}
    core0 = sig04.consensus(base, sig04.CORE)
    up0, dn0, elig0 = sig04.top_lists(core0, bing)
    orig = {"up": set(up0.index), "down": set(dn0.index)}
    sym = core0["symbol"]

    rows, keep_count, s1 = [], {}, None
    for k in range(1, 6):
        s = f"S{k}"
        tabs = {"GSE36169": load_table(LOO / f"GSE36169_drop_{s}_limma.csv"), "GSE90594": base["GSE90594"]}
        core = sig04.consensus(tabs, sig04.CORE)
        up, dn, elig = sig04.top_lists(core, bing)
        new = {"up": set(up.index), "down": set(dn.index)}
        r = {"left_out": s,
             "GSE36169_fdr05_genes": int((tabs["GSE36169"]["adj.P.Val"] < 0.05).sum()),
             "consensus_eligible_genes": len(elig)}
        for lst in ("up", "down"):
            r[f"{lst}_n"] = len(new[lst])
            r[f"{lst}_jaccard"] = round(jaccard(orig[lst], new[lst]), 3)
            r[f"{lst}_retained"] = len(orig[lst] & new[lst])
            lost = orig[lst] - new[lst]
            # a lost gene may still pass FDR/direction and only have slipped below rank 150
            r[f"{lst}_lost_but_still_eligible"] = len(lost & set(elig.index))
            for g in orig[lst]:
                keep_count[g] = keep_count.get(g, 0) + (g in new[lst])
        rows.append(r)
        if s == "S1":
            s1 = (core, new, set(elig.index), tabs["GSE36169"])

    summ = pd.DataFrame(rows)
    summ.to_csv(LOO / "loo_summary.csv", index=False)
    print(summ.to_string(index=False))

    # ---- per-gene stability ----
    stab = pd.DataFrame({"entrez": list(keep_count), "kept_in_n_of_5": list(keep_count.values())})
    stab["list"] = np.where(stab["entrez"].isin(orig["up"]), "up", "down")
    stab["symbol"] = sym.reindex(stab["entrez"]).values
    stab["original_rank"] = [
        (list(up0.index) if l == "up" else list(dn0.index)).index(e) + 1 for e, l in zip(stab["entrez"], stab["list"])]
    stab = stab.sort_values(["list", "original_rank"])
    stab.to_csv(LOO / "list_stability.csv", index=False)
    for lst in ("up", "down"):
        d = stab[stab["list"] == lst]["kept_in_n_of_5"]
        print(f"{lst}: kept in all 5 reruns: {(d == 5).sum()}/{len(d)}; in >=4: {(d >= 4).sum()}; "
              f"in <=2: {(d <= 2).sum()}")

    # ---- genes that leave the lists when Subject 1 is removed ----
    core1, new1, elig1, t1 = s1
    out = []
    for lst in ("up", "down"):
        for g in sorted(orig[lst] - new1[lst], key=lambda e: abs(core0.loc[e, "z"]), reverse=True):
            if g not in core1.index:
                why = "not tested without S1 (below expression filter)"
            elif g in elig1:
                why = "still significant, slipped below rank 150"
            elif not core1.loc[g, "direction_agrees"]:
                why = "direction flips in GSE36169 without S1"
            else:
                why = "consensus FDR >= 0.05 without S1"
            out.append({"list": lst, "symbol": sym[g], "entrez": g,
                        "consensus_z_all": core0.loc[g, "z"],
                        "consensus_z_without_S1": core1["z"].get(g, np.nan),
                        "GSE36169_logFC_all": base["GSE36169"].loc[g, "logFC"],
                        "GSE36169_logFC_without_S1": t1["logFC"].get(g, np.nan),
                        "GSE36169_fdr_without_S1": t1["adj.P.Val"].get(g, np.nan),
                        "kept_in_n_of_5": keep_count[g], "reason": why})
    d1 = pd.DataFrame(out)
    d1.to_csv(LOO / "dropped_without_S1.csv", index=False, float_format="%.4g")
    print(f"\nWithout S1: {len(d1)} original list genes drop out")
    print(d1.groupby(["list", "reason"]).size().to_string())


if __name__ == "__main__":
    main()
