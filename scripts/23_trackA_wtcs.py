"""23_trackA_wtcs.py — Track A primary: local CMap connectivity (WTCS -> NCS) of the balding signature against
every LINCS L1000 compound signature (GSE92742 + GSE70138 Level 5), with a random-query null for FDR.

Method (pre-specified 2026-12-10, CMap 2017 / Subramanian et al. Cell 2017 conventions):
- Gene space: BING genes (10,174; what CLUE scores). Query = results/top150_details.csv up/down Entrez IDs.
- Per signature: genes ranked by moderated z; weighted Kolmogorov-Smirnov ES (weight |z|) for the up set and the
  down set; WTCS = (ES_up - ES_down)/2 when the two ES have opposite signs, else 0. Negative = reversal.
- NCS: WTCS divided by the mean positive (or |mean negative|) WTCS of the same dataset x cell line.
- Compound summary: max-quantile (33rd vs 67th percentile, keep the larger |value|) across a cell line's
  signatures, then again across cell lines. A compound = one LINCS pert_iname (some drugs have several BRD ids;
  grouping by name instead of pert_id is a logged deviation, 2026-12-10). Descriptive only: best (most negative)
  single-signature NCS and its rank, comparable to how the web methods rank; it favours compounds with many
  signatures and has no FDR.
- Null: 200 random queries (150 up / 150 down BING genes) scored on every signature, normalised and summarised the
  same way; p(reversal) = share of null compound summaries <= observed, pooled within strata of number of cell
  lines (1, 2-3, 4-9, 10+); BH FDR.
- Queries in the same pass: main; cell-cycle genes removed (MSigDB Hallmark E2F targets, G2-M checkpoint,
  mitotic spindle); stable genes (kept in 5/5 leave-one-man-out reruns, as in script 14).
- Proliferation check: per-signature proliferation score = mean z of Hallmark E2F + G2-M genes (BING);
  Spearman correlation with WTCS, compared with the same correlation for the 200 random queries; proliferation-adjusted analysis = WTCS residual after a per dataset x cell line
  linear fit on the proliferation score (same for the null queries).
- Sensitivity: signatures with TAS >= 0.2 only (TAS = CMap transcriptional activity score).

Input : data/raw/LINCS/level5/*.gctx (script 22), sig_info/sig_metrics/pert_info/gene_info, results/top150_details.csv,
        results/loo/list_stability.csv, data/raw/genesets/MSigDB_Hallmark_2020.txt (Enrichr text library)
Output: results/trackA/wtcs_compounds.csv, wtcs_summary.txt, wtcs_prolif.csv;
        data/processed/lincs_wtcs/ (per-signature scores, null matrix)
"""
import sys
import time
import warnings
import urllib.request
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from cmapPy.pandasGEXpress.parse import parse
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "LINCS"
BIG = RAW / "level5"
PROC = ROOT / "data" / "processed" / "lincs_wtcs"
OUT = ROOT / "results" / "trackA"
GS = ROOT / "data" / "raw" / "genesets" / "MSigDB_Hallmark_2020.txt"
GS_URL = "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=MSigDB_Hallmark_2020"
GCTX = {"GSE92742": "GSE92742_Broad_LINCS_Level5_COMPZ.MODZ_n473647x12328.gctx",
        "GSE70138": "GSE70138_Broad_LINCS_Level5_COMPZ_n118050x12328_2017-03-06.gctx"}
SIG_INFO = {"GSE92742": ("GSE92742_Broad_LINCS_sig_info.txt.gz", "GSE92742_Broad_LINCS_sig_metrics.txt.gz"),
            "GSE70138": ("GSE70138_Broad_LINCS_sig_info_2017-03-06.txt.gz",
                         "GSE70138_Broad_LINCS_sig_metrics_2017-03-06.txt.gz")}
N_RANDOM, SEED, BLOCK, TAS_MIN = 200, 2026, 4000, 0.2
CC_SETS = ["E2F Targets", "G2-M Checkpoint", "Mitotic Spindle"]
PROLIF_SETS = ["E2F Targets", "G2-M Checkpoint"]
STRATA = [0, 1, 3, 9, np.inf]  # n_cells bins: 1, 2-3, 4-9, 10+


# ---------- scoring core ----------
def ranks(Z: np.ndarray) -> np.ndarray:
    """0-based position of each gene when the signature is sorted by z, descending."""
    order = np.argsort(-Z, axis=1, kind="stable")
    pos = np.empty_like(order)
    np.put_along_axis(pos, order, np.broadcast_to(np.arange(Z.shape[1]), Z.shape), axis=1)
    return pos


def es(pos: np.ndarray, Z: np.ndarray, idx: np.ndarray) -> np.ndarray:
    """Weighted KS enrichment score (weight |z|) of gene set idx in every row; vectorised over rows."""
    N, n = Z.shape[1], len(idx)
    P, W = pos[:, idx], np.abs(Z[:, idx]).astype(np.float64)
    s = np.argsort(P, axis=1)
    P, W = np.take_along_axis(P, s, 1), np.take_along_axis(W, s, 1)
    tot = np.maximum(W.sum(1, keepdims=True), 1e-12)
    cw = np.cumsum(W, 1) / tot
    miss = (P + 1 - np.arange(1, n + 1)) / (N - n)  # misses before each hit
    hi = (cw - miss).max(1)
    lo = (cw - W / tot - miss).min(1)
    return np.where(np.abs(hi) > np.abs(lo), hi, lo)


def wtcs(pos, Z, up, dn) -> np.ndarray:
    eu, ed = es(pos, Z, up), es(pos, Z, dn)
    return np.where(np.sign(eu) != np.sign(ed), (eu - ed) / 2, 0.0)


def es_bruteforce(z: np.ndarray, members: set) -> float:
    order = np.argsort(-z, kind="stable")
    n, N = len(members), len(z)
    tot = sum(abs(z[i]) for i in members)
    run, best = 0.0, 0.0
    for g in order:
        run += abs(z[g]) / tot if g in members else -1 / (N - n)
        if abs(run) > abs(best):
            best = run
    return best


def selftest() -> None:
    rng = np.random.default_rng(1)
    Z = rng.normal(size=(40, 300)).astype(np.float32)
    Z[:20, :15] += 2  # some enriched rows
    idx = np.arange(0, 30)
    v = es(ranks(Z), Z, idx)
    ref = np.array([es_bruteforce(z, set(idx)) for z in Z])
    assert np.allclose(v, ref, atol=1e-9), (v[:5], ref[:5])
    Z[:20, 280:] -= 2  # rows 0-19 mimic (up set high, down set low); rows 20-39 reverse it
    Z[20:, 280:] += 2
    Z[20:, :15] -= 4
    w = wtcs(ranks(Z), Z, np.arange(0, 15), np.arange(280, 300))
    assert (w[:20] > 0).all() and (w[20:] < 0).all(), "WTCS sign convention broken"
    print("selftest ok: vectorised ES == brute force")


# ---------- summaries ----------
def maxq(df: pd.DataFrame, by: list, cols: list) -> pd.DataFrame:
    g = df.groupby(by, sort=False)[cols]
    q33, q67 = g.quantile(0.33), g.quantile(0.67)
    return q67.where(q67.abs() >= q33.abs(), q33)


def ncs(meta: pd.DataFrame, W: np.ndarray) -> np.ndarray:
    out = np.zeros_like(W, dtype=np.float32)
    for _, ix in meta.groupby(["dataset", "cell_id"]).indices.items():
        x = W[ix]
        pos = np.where(x > 0, x, np.nan)
        neg = np.where(x < 0, x, np.nan)
        with warnings.catch_warnings():  # a column with no positive (negative) values -> divisor 1
            warnings.simplefilter("ignore", RuntimeWarning)
            mp, mn = np.nanmean(pos, 0), np.abs(np.nanmean(neg, 0))
        mp, mn = np.where(np.isfinite(mp) & (mp > 0), mp, 1), np.where(np.isfinite(mn) & (mn > 0), mn, 1)
        out[ix] = np.where(x > 0, x / mp, np.where(x < 0, x / mn, 0))
    return out


def compound_scores(meta: pd.DataFrame, N: np.ndarray) -> pd.DataFrame:
    cols = [f"c{i}" for i in range(N.shape[1])]
    d = pd.DataFrame(N, columns=cols, index=meta.index)
    d["compound"], d["cell_id"] = meta.compound.values, meta.cell_id.values
    per_cell = maxq(d, ["compound", "cell_id"], cols).reset_index()
    return maxq(per_cell, ["compound"], cols)


def residualise(meta: pd.DataFrame, W: np.ndarray, x: np.ndarray) -> np.ndarray:
    out = np.empty_like(W)
    for _, ix in meta.groupby(["dataset", "cell_id"]).indices.items():
        X = np.column_stack([np.ones(len(ix)), x[ix]])
        beta, *_ = np.linalg.lstsq(X, W[ix], rcond=None)
        out[ix] = W[ix] - X @ beta
    return out


def analyse(meta: pd.DataFrame, obs: np.ndarray, null: np.ndarray, label: str) -> pd.DataFrame:
    """obs: n_sig vector; null: n_sig x R. Returns per-compound score, n, p, q for one analysis."""
    Nn = ncs(meta, np.column_stack([obs, null]))
    S = compound_scores(meta, Nn)
    n_cells = meta.groupby("compound").cell_id.nunique().reindex(S.index)
    stratum = pd.cut(n_cells, STRATA, labels=False)
    score, nullS = S.iloc[:, 0], S.iloc[:, 1:].to_numpy()
    p = pd.Series(np.nan, index=S.index)
    for k in np.unique(stratum):
        m = (stratum == k).to_numpy()
        ref = np.sort(nullS[m].ravel())
        p[m] = (np.searchsorted(ref, score[m].to_numpy(), side="right") + 1) / (ref.size + 1)
    q = pd.Series(stats.false_discovery_control(p.to_numpy()), index=S.index)
    return pd.DataFrame({f"{label}_score": score, f"{label}_p": p, f"{label}_q": q,
                         f"{label}_rank": score.rank(method="min")})


# ---------- data ----------
def load_meta() -> tuple[pd.DataFrame, list]:
    gene = pd.read_csv(RAW / "GSE92742_Broad_LINCS_gene_info.txt.gz", sep="\t", dtype={"pr_gene_id": str})
    metas = []
    for ds, (fi, fm) in SIG_INFO.items():
        si = pd.read_csv(RAW / fi, sep="\t", dtype=str, usecols=["sig_id", "pert_id", "pert_iname", "pert_type",
                                                                    "cell_id", "pert_idose", "pert_itime"])
        sm = pd.read_csv(RAW / fm, sep="\t", usecols=["sig_id", "tas", "distil_nsample"])
        m = si.merge(sm, on="sig_id", how="left")
        m["dataset"] = ds
        metas.append(m[m.pert_type == "trt_cp"])
    return pd.concat(metas, ignore_index=True), gene


def hallmark() -> dict:
    if not GS.exists():
        GS.parent.mkdir(parents=True, exist_ok=True)
        req = urllib.request.Request(GS_URL, headers={"User-Agent": "aga-repurposing/1.0"})
        GS.write_bytes(urllib.request.urlopen(req, timeout=120).read())
    out = {}
    for line in GS.read_text().splitlines():
        f = line.split("\t")
        out[f[0]] = {g for g in f[2:] if g}
    return out


def main() -> None:
    selftest()
    PROC.mkdir(parents=True, exist_ok=True)
    meta, gene = load_meta()
    bing = gene[gene.pr_is_bing == 1]
    sym2id = dict(zip(gene.pr_gene_symbol, gene.pr_gene_id))
    det = pd.read_csv(ROOT / "results/top150_details.csv", dtype={"entrez": str})
    stab = pd.read_csv(ROOT / "results/loo/list_stability.csv", dtype={"entrez": str})
    hm = hallmark()
    cc_ids = {sym2id[g] for s in CC_SETS for g in hm[s] if g in sym2id}
    prolif_ids = {sym2id[g] for s in PROLIF_SETS for g in hm[s] if g in sym2id}

    # column order of the matrix (gctx row ids = Entrez IDs); keep BING genes
    first = BIG / GCTX["GSE70138"]
    with h5py.File(first, "r") as h:
        rid = pd.Index(h["0/META/ROW/id"][:].astype(str))
        cid0 = h["0/META/COL/id"][:5].astype(str)
        raw5 = h["0/DATA/0/matrix"][:5]
    # orientation check against cmapPy's reader: h5py row i = signature i (all 12,328 genes)
    g = parse(str(first), cidx=list(range(5))).data_df
    assert list(g.columns.astype(str)) == list(cid0) and np.allclose(g.loc[rid, cid0].to_numpy().T, raw5)
    keep_cols = np.flatnonzero(rid.isin(set(bing.pr_gene_id)))
    genes = rid[keep_cols]
    gpos = {g: i for i, g in enumerate(genes)}

    def ids(entrez):
        return np.array(sorted({gpos[e] for e in entrez if e in gpos}))

    up_e, dn_e = det[det.list == "up"].entrez, det[det.list == "down"].entrez
    kept = set(stab[stab.kept_in_n_of_5 == 5].entrez)
    Q = {"main": (ids(up_e), ids(dn_e)),
         "cc_removed": (ids(set(up_e) - cc_ids), ids(set(dn_e) - cc_ids)),
         "stable": (ids(set(up_e) & kept), ids(set(dn_e) & kept))}
    prolif = ids(prolif_ids)
    rng = np.random.default_rng(SEED)
    R = [(np.sort(p[:150]), np.sort(p[150:300])) for p in (rng.permutation(len(genes)) for _ in range(N_RANDOM))]
    lines = [f"Local WTCS (CMap-style), run {time.strftime('%Y-%m-%d')}",
             f"BING genes in matrix: {len(genes)}; query genes in BING: " +
             "; ".join(f"{k} up {len(u)} / down {len(d)}" for k, (u, d) in Q.items()),
             f"cell-cycle genes removed: up {len(Q['main'][0]) - len(Q['cc_removed'][0])}, "
             f"down {len(Q['main'][1]) - len(Q['cc_removed'][1])} (Hallmark {', '.join(CC_SETS)})",
             f"proliferation score genes (Hallmark E2F + G2-M, BING): {len(prolif)}"]

    # ---------- one pass over each matrix (cached per dataset) ----------
    def score(ds: str) -> tuple[pd.DataFrame, np.ndarray]:
        cache, nullf = PROC / f"signature_scores_{ds}.csv.gz", PROC / f"null_wtcs_{ds}.npy"
        if cache.exists() and nullf.exists():
            return pd.read_csv(cache), np.load(nullf)
        parts, nulls, t0 = [], [], time.time()
        with h5py.File(BIG / GCTX[ds], "r") as h:
            cid = pd.Index(h["0/META/COL/id"][:].astype(str))
            rid_ds = pd.Index(h["0/META/ROW/id"][:].astype(str))  # gene order differs between the two files
            cols = rid_ds.get_indexer(genes)
            assert (cols >= 0).all(), f"{ds}: BING genes missing"
            mat = h["0/DATA/0/matrix"]
            m = meta[meta.dataset == ds].set_index("sig_id")
            want = np.flatnonzero(cid.isin(m.index))
            print(f"{ds}: {len(want)} compound signatures of {len(cid)}; chunks {mat.chunks}", flush=True)
            for b0 in range(0, len(cid), BLOCK):
                rows = want[(want >= b0) & (want < b0 + BLOCK)]
                if not len(rows):
                    continue
                blk = mat[b0:min(b0 + BLOCK, len(cid))]
                Z = blk[rows - b0][:, cols].astype(np.float32)
                pos = ranks(Z)
                rec = pd.DataFrame({"sig_id": cid[rows]})
                for k, (u, d) in Q.items():
                    rec[k] = wtcs(pos, Z, u, d)
                rec["prolif"] = Z[:, prolif].mean(1)
                parts.append(rec)
                nulls.append(np.column_stack([wtcs(pos, Z, u, d) for u, d in R]).astype(np.float32))
                if len(parts) % 10 == 0:
                    print(f"  {ds}: {sum(len(p) for p in parts)} signatures scored, {time.time() - t0:.0f}s", flush=True)
        S, null = pd.concat(parts, ignore_index=True), np.vstack(nulls)
        S.to_csv(cache, index=False)
        np.save(nullf, null)
        return S, null

    if len(sys.argv) > 2 and sys.argv[1] == "--only":  # score one dataset now (e.g. while the other downloads)
        score(sys.argv[2])
        return
    done = [score(ds) for ds in GCTX]
    S = pd.concat([d[0] for d in done], ignore_index=True)
    null = np.vstack([d[1] for d in done])
    S = S.merge(meta, on="sig_id", how="left")
    assert S.pert_id.notna().all()
    S["compound"] = S.pert_iname.str.strip().str.lower()
    lines.append(f"signatures scored: {len(S)} (GSE92742 {sum(S.dataset == 'GSE92742')}, "
                 f"GSE70138 {sum(S.dataset == 'GSE70138')}); compounds (pert_iname) {S.compound.nunique()} "
                 f"from {S.pert_id.nunique()} pert_ids; "
                 f"cell lines {S.cell_id.nunique()}")

    # ---------- proliferation check ----------
    rho = stats.spearmanr(S["main"], S["prolif"])
    per_cell = S.groupby("cell_id").apply(lambda d: pd.Series({
        "n": len(d), "rho_wtcs_prolif": stats.spearmanr(d["main"], d["prolif"])[0] if len(d) > 20 else np.nan}),
        include_groups=False)
    per_cell.sort_values("n", ascending=False).to_csv(OUT / "wtcs_prolif.csv", float_format="%.4g")
    pr = stats.rankdata(S["prolif"].to_numpy())
    nrho = np.array([np.corrcoef(stats.rankdata(null[:, i]), pr)[0, 1] for i in range(null.shape[1])])
    lines.append(f"Spearman rho(WTCS main, proliferation score) over all signatures: {rho[0]:.3f} "
                 f"(positive = signatures that lower proliferation genes tend to score as reversers); "
                 f"random queries: median {np.median(nrho):.3f}, 2.5-97.5% {np.percentile(nrho, 2.5):.3f} to "
                 f"{np.percentile(nrho, 97.5):.3f}; share of random queries >= observed {(nrho >= rho[0]).mean():.2f}")

    # ---------- analyses ----------
    res = [analyse(S, S["main"].to_numpy(), null, "main")]
    res.append(analyse(S, S["cc_removed"].to_numpy(), null, "ccrm"))
    res.append(analyse(S, S["stable"].to_numpy(), null, "stable"))
    allW = residualise(S, np.column_stack([S["main"].to_numpy(), null]), S["prolif"].to_numpy())
    res.append(analyse(S, allW[:, 0], allW[:, 1:], "prolifadj"))
    t = (S.tas >= TAS_MIN).to_numpy()
    res.append(analyse(S[t].reset_index(drop=True), S.loc[t, "main"].to_numpy(), null[t], "tas02"))
    C = pd.concat(res, axis=1)

    pert = pd.concat([pd.read_csv(RAW / f, sep="\t", dtype=str, usecols=["pert_id", "inchi_key"]) for f in
                      ["GSE92742_Broad_LINCS_pert_info.txt.gz", "GSE70138_Broad_LINCS_pert_info_2017-03-06.txt.gz"]])
    pert = pert[pert.inchi_key.str.len() == 27].drop_duplicates("pert_id").set_index("pert_id").inchi_key
    S["inchi_key"] = S.pert_id.map(pert)
    info = S.groupby("compound").agg(name=("pert_iname", "first"), pert_id=("pert_id", "first"),
                                      pert_ids=("pert_id", lambda x: ";".join(sorted(set(x)))),
                                      inchi_key=("inchi_key", "first"), n_signatures=("sig_id", "size"),
                                      n_cells=("cell_id", "nunique"),
                                      datasets=("dataset", lambda x: ";".join(sorted(set(x)))))
    S["ncs_main"] = ncs(S, S[["main"]].to_numpy())[:, 0]
    best = S.loc[S.groupby("compound").ncs_main.idxmin(), ["compound", "sig_id", "cell_id", "pert_idose",
                                                           "pert_itime", "ncs_main", "prolif"]].set_index("compound")
    best.columns = ["best_sig", "best_cell", "best_dose", "best_time", "best_ncs", "best_sig_prolif"]
    best["best_ncs_rank"] = best.best_ncs.rank(method="min")
    allncs = np.sort(S.ncs_main.to_numpy())
    best["best_ncs_sig_percentile"] = np.searchsorted(allncs, best.best_ncs.to_numpy(), side="right") / len(allncs)
    rev = S[S.ncs_main < -1].groupby("compound").prolif.median().rename("median_prolif_reversing_sigs")
    frac = S.groupby("compound").ncs_main.apply(lambda x: (x < -1).mean()).rename("frac_sigs_ncs_below_-1")
    out = info.join(C).join(best).join(rev).join(frac)
    out = out.sort_values("main_score").reset_index()
    out.to_csv(OUT / "wtcs_compounds.csv", index=False, float_format="%.4g")

    p5 = S.prolif.quantile(0.05)
    for lab in ["main", "ccrm", "stable", "prolifadj", "tas02"]:
        sig = out[(out[f"{lab}_q"] < 0.05) & (out[f"{lab}_score"] < 0)]
        lines.append(f"{lab}: compounds with reversal q<0.05: {len(sig)} of {out[f'{lab}_score'].notna().sum()}")
    top = out.head(100)
    lines.append(f"top 100 main reversers: median proliferation score of reversing signatures "
                 f"{top.median_prolif_reversing_sigs.median():.2f} (all compound signatures: median "
                 f"{S.prolif.median():.2f}, 5th percentile {p5:.2f}); "
                 f"{(top.median_prolif_reversing_sigs < p5).sum()} of 100 below the 5th percentile")
    for a, b in [("main", "ccrm"), ("main", "stable"), ("main", "prolifadj"), ("main", "tas02")]:
        m = out[[f"{a}_score", f"{b}_score"]].dropna()
        lines.append(f"Spearman compound scores {a} vs {b}: {stats.spearmanr(m.iloc[:, 0], m.iloc[:, 1])[0]:.3f}; "
                     f"top-100 overlap {len(set(out.nsmallest(100, f'{a}_score').compound) & set(out.nsmallest(100, f'{b}_score').compound))}")
    (OUT / "wtcs_summary.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(out.head(30)[["name", "n_signatures", "n_cells", "main_score", "main_q", "prolifadj_rank", "ccrm_rank",
                        "best_cell", "median_prolif_reversing_sigs"]].to_string())


if __name__ == "__main__":
    sys.exit(main())
