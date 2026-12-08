"""10_gwas_enrichment.py — do balding-signature genes overlap GWAS genes more than expected?

Input : results/signature.csv, results/top150_details.csv, results/loo/list_stability.csv,
        results/gwas/gwas_genes.csv, data/processed/gencode_genes.csv
Output: results/gwas/enrichment.csv     Fisher + gene-length-matched permutation test, 3 signature sets x 3 GWAS sets
        results/gwas/overlap_genes.csv  every signature gene that is also a GWAS gene, with its evidence
        results/robust_genes.csv        genes significant (FDR<0.05) in both datasets, same direction (Track B input)
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, false_discovery_control

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
GW = RES / "gwas"
N_PERM = 10_000
rng = np.random.default_rng(20261207)


def load_sets():
    sig = pd.read_csv(RES / "signature.csv", dtype={"entrez": str}, low_memory=False)
    wide = sig[sig.dataset.isin(["GSE36169", "GSE90594"])].pivot(index="entrez", columns="dataset",
                                                                values=["logFC", "fdr"])
    wide.columns = [f"{d}_{v}" for v, d in wide.columns]
    cons = sig[sig.dataset.str.startswith("consensus")].set_index("entrez")
    genes = pd.read_csv(ROOT / "data/processed/gencode_genes.csv", dtype={"entrez": str})
    pc = genes[(genes.gene_type == "protein_coding") & genes.entrez.notna()].drop_duplicates("entrez")
    pc = pc.set_index("entrez")
    background = cons.index.intersection(pc.index)        # measured in both datasets AND protein-coding

    s_cons = cons[(cons.fdr < 0.05) & (cons.direction_agrees == True)].index  # noqa: E712
    w = wide.loc[cons.index.intersection(wide.index)]
    robust_mask = ((w.GSE36169_fdr < 0.05) & (w.GSE90594_fdr < 0.05)
                   & (np.sign(w.GSE36169_logFC) == np.sign(w.GSE90594_logFC)))
    s_rob = w[robust_mask].index
    det = pd.read_csv(RES / "top150_details.csv", dtype={"entrez": str}).set_index("entrez")
    s_clue = det.index

    rob = w[robust_mask].join(cons[["gene_symbol", "consensus_z", "logFC", "fdr"]])
    rob = rob.rename(columns={"logFC": "consensus_logFC", "fdr": "consensus_fdr"})
    rob["direction"] = np.where(rob.consensus_z > 0, "up_in_balding", "down_in_balding")
    rob["in_clue_list"] = rob.index.isin(s_clue)
    rob = rob.reindex(rob.consensus_z.abs().sort_values(ascending=False).index)
    rob.to_csv(RES / "robust_genes.csv", float_format="%.4g")

    sets = {"consensus_signature": s_cons, "robust_both_datasets": s_rob, "clue_lists_300": s_clue}
    sets = {k: pd.Index(v).intersection(background) for k, v in sets.items()}
    return sets, background, pc, cons, wide, det


def main() -> None:
    sets, bg, pc, cons, wide, det = load_sets()
    g = pd.read_csv(GW / "gwas_genes.csv", dtype={"entrez": str}).set_index("entrez")
    gwas_all = {"nearest": g[g.n_snps_nearest > 0].index, "skin_eqtl": g[g.n_snps_skin_eqtl > 0].index,
                "nearest_or_skin_eqtl": g.index}
    gwas = {k: pd.Index(v).intersection(bg) for k, v in gwas_all.items()}
    print(f"Background: {len(bg)} protein-coding genes measured in both datasets")
    for k, v in sets.items():
        print(f"  signature set {k}: {len(v)}")
    for k, v in gwas.items():
        print(f"  GWAS set {k}: {len(v)} in background (of {len(gwas_all[k])} GWAS genes)")

    # gene length deciles over the background (for the matched permutation)
    length = pc.loc[bg, "length"]
    dec = pd.qcut(length.rank(method="first"), 10, labels=False)
    bg_arr = np.array(bg)
    dec_members = {d: np.where(dec.values == d)[0] for d in range(10)}
    print(f"Median gene length (kb): background {length.median()/1e3:.0f}; "
          + "; ".join(f"{k} {length.loc[v].median()/1e3:.0f}" for k, v in {**sets, **gwas}.items()))

    rows = []
    for sk, S in sets.items():
        counts = dec.loc[S].value_counts().reindex(range(10), fill_value=0)
        for gk, G in gwas.items():
            in_g = np.isin(bg_arr, np.array(G))
            a = len(S.intersection(G)); b = len(S) - a
            c = len(G) - a; d = len(bg) - a - b - c
            odds, p = fisher_exact([[a, b], [c, d]], alternative="greater")
            null = np.zeros(N_PERM, dtype=int)
            for dd, k in counts.items():
                if k == 0:
                    continue
                idx = dec_members[dd]
                pick = np.argsort(rng.random((N_PERM, len(idx))), axis=1)[:, :k]
                null += in_g[idx][pick].sum(axis=1)
            rows.append({"signature_set": sk, "gwas_set": gk, "n_signature": len(S), "n_gwas": len(G),
                         "n_background": len(bg), "overlap": a,
                         "expected_overlap": len(S) * len(G) / len(bg), "fold_enrichment": a / (len(S) * len(G) / len(bg)),
                         "odds_ratio": odds, "fisher_p": p,
                         "length_matched_null_mean": null.mean(),
                         "length_matched_perm_p": (np.sum(null >= a) + 1) / (N_PERM + 1)})
    E = pd.DataFrame(rows)
    E["fisher_fdr_bh"] = false_discovery_control(E.fisher_p, method="bh")
    E["perm_fdr_bh"] = false_discovery_control(E.length_matched_perm_p, method="bh")
    E["primary"] = (E.signature_set == "consensus_signature") & (E.gwas_set == "nearest")
    E.to_csv(GW / "enrichment.csv", index=False, float_format="%.4g")
    pd.set_option("display.width", 220)
    print(E[["signature_set", "gwas_set", "n_signature", "n_gwas", "overlap", "expected_overlap",
             "fold_enrichment", "fisher_p", "length_matched_null_mean", "length_matched_perm_p",
             "fisher_fdr_bh", "primary"]].round(4).to_string(index=False))

    # ---- overlap genes: signature (consensus) genes that are GWAS genes ----
    S, G = sets["consensus_signature"], gwas["nearest_or_skin_eqtl"]
    ov = g.loc[S.intersection(G), ["symbol", "evidence", "best_snp_p", "loci"]].copy()
    ov = ov.join(cons[["consensus_z", "logFC", "fdr"]]).join(wide)
    ov["direction"] = np.where(ov.consensus_z > 0, "up_in_balding", "down_in_balding")
    ov["robust_both_datasets"] = ov.index.isin(sets["robust_both_datasets"])
    ov["in_clue_list"] = ov.index.isin(det.index)
    stab = pd.read_csv(RES / "loo/list_stability.csv", dtype={"entrez": str}).set_index("entrez")
    ov["loo_kept_in_n_of_5"] = stab.kept_in_n_of_5.reindex(ov.index)
    ov = ov.rename(columns={"logFC": "consensus_logFC", "fdr": "consensus_fdr"})
    ov = ov.reindex(ov.consensus_z.abs().sort_values(ascending=False).index)
    ov.to_csv(GW / "overlap_genes.csv", float_format="%.4g")
    print(f"\nOverlap genes (consensus signature ∩ any GWAS gene): {len(ov)}; robust: {ov.robust_both_datasets.sum()}; "
          f"in CLUE lists: {ov.in_clue_list.sum()}")
    print(ov[["symbol", "direction", "consensus_logFC", "consensus_fdr", "evidence", "best_snp_p",
              "robust_both_datasets", "in_clue_list"]].head(40).round(4).to_string())


if __name__ == "__main__":
    main()
