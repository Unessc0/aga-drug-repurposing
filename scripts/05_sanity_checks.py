"""05_sanity_checks.py — PCA (do samples split by balding status or by person?) and known-gene checks.

Input : data/processed/<GSE>_expr.csv, <GSE>_samples.csv (from 02, 03); results/signature.csv (04)
Output: results/figures/pca_<GSE>.png
        results/sanity_pca_scores.csv        PC scores (table view of the figures)
        results/sanity_variance_split.csv    share of expression variance explained by person vs status
        results/sanity_known_genes.csv       expected vs observed direction for genes named in RESEARCH_LOG
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"
OUT = ROOT / "results"
FIG = OUT / "figures"
FIG.mkdir(parents=True, exist_ok=True)

BLUE, ORANGE = "#257de0", "#f47230"          # validated categorical slots 1, 2
INK, INK2, GRID = "#191919", "#666666", "#e7e7e7"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.titlecolor": INK,
                     "axes.spines.top": False, "axes.spines.right": False})

# group = what the figure colours; pair = person (None if unpaired)
DATASETS = {
    "GSE36169": dict(group="status", affected={"Bald"}, pair="subject",
                     label="GSE36169 — scalp biopsy, 5 men, bald vs haired"),
    "GSE90594": dict(group="status", affected={"AGA"}, pair=None,
                     label="GSE90594 — vertex biopsy, 14 AGA vs 14 healthy men"),
    "GSE78722": dict(group="region", affected={"frontal", "vertex"}, pair="subject",
                     label="GSE78722 — plucked hairs, 6 men, frontal/vertex vs occiput"),
}
MARKERS = {"Haired": "o", "Bald": "^", "Healthy": "o", "AGA": "^",
           "occiput": "o", "frontal": "^", "vertex": "s"}


def pca(x: np.ndarray, k: int = 5):
    """x: genes x samples. Returns sample scores (samples x k) and % variance per PC."""
    xc = x - x.mean(axis=1, keepdims=True)
    u, s, vt = np.linalg.svd(xc, full_matrices=False)
    var = s**2 / np.sum(s**2) * 100
    return (vt[:k].T * s[:k]), var[:k]


def r2(scores: np.ndarray, groups: pd.Series) -> np.ndarray:
    """Share of each PC's variance explained by a factor (one-way ANOVA R²)."""
    out = []
    for j in range(scores.shape[1]):
        y = pd.Series(scores[:, j])
        means = y.groupby(groups.values).transform("mean")
        out.append(((means - y.mean()) ** 2).sum() / ((y - y.mean()) ** 2).sum())
    return np.array(out)


def variance_split(x: np.ndarray, s: pd.DataFrame, cfg: dict) -> dict:
    """Across all genes: share of total variance explained by person and by status (balanced designs)."""
    xc = x - x.mean(axis=1, keepdims=True)
    ss_tot = (xc**2).sum()
    aff = s[cfg["group"]].isin(cfg["affected"]).values
    row = {}
    st = np.where(aff[None, :], xc[:, aff].mean(1, keepdims=True), xc[:, ~aff].mean(1, keepdims=True))
    row["status_share"] = (st**2).sum() / ss_tot
    n = x.shape[1]
    row["status_null_expectation"] = 1 / (n - 1)
    if cfg["pair"]:
        subj = s[cfg["pair"]].values
        sm = np.column_stack([xc[:, subj == v].mean(1) for v in subj])
        row["person_share"] = (sm**2).sum() / ss_tot
        k = len(set(subj))
        row["person_null_expectation"] = (k - 1) / (n - 1)
    return row


def plot_dataset(gse: str, cfg: dict, score_rows: list, var_rows: list) -> None:
    e = pd.read_csv(PROC / f"{gse}_expr.csv")
    s = pd.read_csv(PROC / f"{gse}_samples.csv")
    x = e[s["gsm"]].to_numpy(dtype=float)
    groups = s[cfg["group"]]
    aff = groups.isin(cfg["affected"])

    panels = [("All variation", x)]
    if cfg["pair"]:
        # remove each person's average profile: what is left is within-person (status) variation
        xw = x.copy()
        for v in s[cfg["pair"]].unique():
            idx = (s[cfg["pair"]] == v).values
            xw[:, idx] -= xw[:, idx].mean(axis=1, keepdims=True)
        panels.append(("Person effect removed", xw))

    fig, axes = plt.subplots(1, len(panels), figsize=(4.6 * len(panels), 4.2), squeeze=False)
    for ax, (title, mat) in zip(axes[0], panels):
        sc, var = pca(mat)
        rs = r2(sc, groups.where(~aff, "affected").where(aff, "unaffected"))
        rp = r2(sc, s[cfg["pair"]]) if cfg["pair"] else None
        for j in range(len(var)):
            var_rows.append({"dataset": gse, "view": title, "PC": j + 1, "pct_variance": var[j],
                             "R2_status": rs[j], "R2_person": rp[j] if rp is not None else np.nan})
        for i, row in s.iterrows():
            score_rows.append({"dataset": gse, "view": title, "gsm": row["gsm"],
                               "group": row[cfg["group"]], "person": row.get(cfg["pair"], ""),
                               "PC1": sc[i, 0], "PC2": sc[i, 1]})
        if cfg["pair"] and title == "All variation":
            for v in s[cfg["pair"]].unique():     # thin grey line joins one person's samples
                idx = np.where(s[cfg["pair"]] == v)[0]
                ax.plot(sc[idx, 0], sc[idx, 1], color="#c4c4c4", lw=1, zorder=1)
        for g in groups.unique():
            idx = np.where(groups == g)[0]
            col = ORANGE if g in cfg["affected"] else BLUE
            ax.scatter(sc[idx, 0], sc[idx, 1], s=46, marker=MARKERS[g], color=col,
                       edgecolor="white", linewidth=1.2, zorder=3, label=g)
        if cfg["pair"]:
            for i, row in s.iterrows():
                ax.annotate(str(row[cfg["pair"]]), (sc[i, 0], sc[i, 1]), xytext=(4, 3),
                            textcoords="offset points", fontsize=7, color=INK2)
        ax.set_xlabel(f"PC1 ({var[0]:.0f}% of variance)")
        ax.set_ylabel(f"PC2 ({var[1]:.0f}%)")
        sub = f"status explains {rs[0]*100:.0f}% of PC1"
        if rp is not None:
            sub += f", person {rp[0]*100:.0f}%"
        ax.set_title(f"{title}\n{sub}", fontsize=9, loc="left")
        ax.grid(color=GRID, lw=0.6)
        ax.set_axisbelow(True)
    axes[0][0].legend(frameon=False, fontsize=8, loc="best")
    fig.suptitle(cfg["label"], x=0.01, ha="left", fontsize=10, color=INK)
    fig.tight_layout()
    fig.savefig(FIG / f"pca_{gse}.png", dpi=160)
    plt.close(fig)

    vs = variance_split(x, s, cfg)
    vs["dataset"] = gse
    var_rows_split.append(vs)


# ---------------- known genes ----------------
EXPECTED = [  # gene, expected direction in balding, why (from RESEARCH_LOG, written before results)
    ("PTGDS", "up", "Garza 2012 headline finding (same data as GSE36169)"),
    ("KRT31", "down", "hair keratin: miniaturized follicles"),
    ("KRT33B", "down", "hair keratin"),
    ("KRT35", "down", "hair keratin"),
    ("KRT81", "down", "hair keratin"),
    ("KRT83", "down", "hair keratin"),
    ("KRT85", "down", "hair keratin"),
    ("LEF1", "down", "Wnt pathway effector in hair growth"),
    ("WNT10B", "down", "Wnt ligand promoting hair growth"),
    ("DKK1", "up", "Wnt inhibitor, androgen-induced in balding DP cells"),
    ("AR", "up (weak)", "higher in balding DP cells; DP is a small share of a biopsy"),
]


def verdict(lfc, fdr, exp):
    if pd.isna(lfc):
        return "not tested (absent or below expression filter)"
    want = 1 if exp.startswith("up") else -1
    same = np.sign(lfc) == want
    if same and fdr < 0.05:
        return "as expected, FDR<0.05"
    if same:
        return "expected direction, not significant"
    return "OPPOSITE, FDR<0.05" if fdr < 0.05 else "opposite direction, not significant"


def known_genes() -> pd.DataFrame:
    sig = pd.read_csv(OUT / "signature.csv", dtype={"entrez": str}, low_memory=False)
    rows = []
    for gene, exp, why in EXPECTED:
        r = {"gene": gene, "expected": exp, "why": why}
        for ds, d in sig[sig["gene_symbol"] == gene].groupby("dataset"):
            short = "consensus" if ds.startswith("consensus") else ds
            r[f"{short}_logFC"] = d["logFC"].iloc[0]
            r[f"{short}_fdr"] = d["fdr"].iloc[0]
        rows.append(r)
    t = pd.DataFrame(rows)
    for ds in ["GSE36169", "GSE90594", "GSE78722", "consensus"]:
        for c in ("logFC", "fdr"):
            if f"{ds}_{c}" not in t:
                t[f"{ds}_{c}"] = np.nan
        t[f"{ds}_verdict"] = [verdict(a, b, e) for a, b, e in zip(t[f"{ds}_logFC"], t[f"{ds}_fdr"], t["expected"])]
    # keratin-associated proteins as a group
    for ds in ["GSE36169", "GSE90594", "GSE78722"]:
        d = sig[(sig["dataset"] == ds) & sig["gene_symbol"].str.startswith("KRTAP", na=False)]
        print(f"  KRTAP genes in {ds}: {len(d)} tested, {(d['logFC'] < 0).sum()} down, "
              f"{((d['logFC'] < 0) & (d['fdr'] < 0.05)).sum()} down at FDR<0.05")
    return t


if __name__ == "__main__":
    score_rows, var_rows, var_rows_split = [], [], []
    for gse, cfg in DATASETS.items():
        plot_dataset(gse, cfg, score_rows, var_rows)
    pd.DataFrame(score_rows).to_csv(OUT / "sanity_pca_scores.csv", index=False, float_format="%.4g")
    pv = pd.DataFrame(var_rows)
    vs = pd.DataFrame(var_rows_split).set_index("dataset")
    vs.to_csv(OUT / "sanity_variance_split.csv", float_format="%.3f")
    print("PCA: % variance and R² of status / person, first 3 PCs")
    print(pv[pv["PC"] <= 3].round(2).to_string(index=False))
    print("\nShare of total expression variance (all genes) — observed vs expected by chance:")
    print(vs.round(3).to_string())
    print("\nKnown genes:")
    kg = known_genes()
    kg.to_csv(OUT / "sanity_known_genes.csv", index=False, float_format="%.4g")
    cols = ["gene", "expected"] + [f"{d}_{c}" for d in ["GSE36169", "GSE90594", "GSE78722"] for c in ("logFC", "fdr")]
    print(kg[cols].round(4).to_string(index=False))
