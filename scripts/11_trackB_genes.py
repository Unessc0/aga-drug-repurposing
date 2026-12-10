"""11_trackB_genes.py — the gene set for Track B (target-based drug lookup).

Gene set = robust genes (FDR<0.05 in both datasets) ∪ GWAS-overlap nearest genes (the 65) ∪ AR (positive control).
Input : results/robust_genes.csv, results/gwas/overlap_genes.csv, results/signature.csv,
        data/processed/gencode_genes.csv
Output: results/trackB/gene_set.csv
"""
import re
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "trackB"
OUT.mkdir(parents=True, exist_ok=True)
FORCED = {"367": "AR"}  # androgen receptor, forced positive control
# Structural proteins move because the tissue's make-up changes (follicle cells lost -> keratins down; perifollicular
# fibrosis -> collagens/laminins up), not because they are drug targets: blocked in BOTH directions.
# (2026-12-10: was "activate" only; extended to inhibit + collagens/laminins after ocriplasmin/collagenase topped the list.)
STRUCTURAL = re.compile(r"^(KRT\d.*|KRTAP.*|TCHH.*|S100A3|DSG\d|DSC\d|LCE.*|SPRR.*|IVL|LOR|FLG.*|CDSN|PADI3|HRNR|RPTN"
                        r"|COL\d+A\d+|LAM[ABC]\d)$")


def main() -> None:
    rob = pd.read_csv(ROOT / "results/robust_genes.csv", dtype={"entrez": str}).set_index("entrez")
    ov = pd.read_csv(ROOT / "results/gwas/overlap_genes.csv", dtype={"entrez": str}).set_index("entrez")
    ov65 = ov[ov.evidence.str.contains("nearest")]
    sig = pd.read_csv(ROOT / "results/signature.csv", dtype={"entrez": str}, low_memory=False)
    cons = sig[sig.dataset.str.startswith("consensus")].set_index("entrez")
    per = sig[sig.dataset.isin(["GSE36169", "GSE90594"])].pivot(index="entrez", columns="dataset",
                                                                values=["logFC", "fdr"])
    per.columns = [f"{d}_{v}" for v, d in per.columns]

    ids = sorted(set(rob.index) | set(ov65.index) | set(FORCED))
    g = pd.DataFrame(index=pd.Index(ids, name="entrez"))
    g["symbol"] = cons["gene_symbol"].reindex(g.index)
    g["in_robust"] = g.index.isin(rob.index)
    g["in_gwas_overlap"] = g.index.isin(ov65.index)
    g["forced_positive_control"] = g.index.isin(list(FORCED))
    g["tier"] = np.where(g.in_gwas_overlap, 1, 2)
    g["tier_label"] = np.where(g.tier == 1, "GWAS + expression", "expression only (both datasets)")
    g["consensus_z"] = cons["consensus_z"].reindex(g.index)
    g["consensus_logFC"] = cons["logFC"].reindex(g.index)
    g["consensus_fdr"] = cons["fdr"].reindex(g.index)
    g = g.join(per)
    g["direction"] = np.where(g.consensus_z > 0, "up_in_balding", "down_in_balding")
    g["wanted_action"] = np.where(g.consensus_z > 0, "inhibit", "activate")
    g["structural"] = g.symbol.str.match(STRUCTURAL)
    g["usable"] = ~g.structural
    genes = pd.read_csv(ROOT / "data/processed/gencode_genes.csv", dtype={"entrez": str})
    ens = genes.dropna(subset=["entrez"]).drop_duplicates("entrez").set_index("entrez")["ensembl"]
    g["ensembl"] = ens.reindex(g.index)
    g = g.sort_values(["tier", "consensus_z"], key=lambda s: s.abs() if s.name == "consensus_z" else s,
                      ascending=[True, False])
    g.to_csv(OUT / "gene_set.csv", float_format="%.4g")

    print(f"Track B genes: {len(g)} (robust {g.in_robust.sum()}, GWAS-overlap {g.in_gwas_overlap.sum()}, "
          f"both {(g.in_robust & g.in_gwas_overlap).sum()}); AR included: {'367' in g.index}")
    print(f"Tier 1: {(g.tier == 1).sum()}, tier 2: {(g.tier == 2).sum()}; "
          f"want inhibit {(g.wanted_action == 'inhibit').sum()}, activate {(g.wanted_action == 'activate').sum()}")
    print(f"Structural genes blocked (both directions): "
          f"{', '.join(f'{s} ({a})' for s, a in zip(g[~g.usable].symbol, g[~g.usable].wanted_action))}")
    print(f"Missing Ensembl ID: {g.ensembl.isna().sum()} ({', '.join(g[g.ensembl.isna()].symbol)})")


if __name__ == "__main__":
    main()
