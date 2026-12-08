"""09_gwas_genes.py — turn GWAS hits into loci and genes (nearest gene + GTEx skin eQTL genes).

Input : data/raw/GWAS/associations.json, data/raw/GENCODE/*, data/raw/GTEx/eqtl_cache.jsonl  (from 08)
Output: data/processed/gencode_genes.csv  protein-coding + other genes with Entrez IDs and lengths
        results/gwas/gwas_snps.csv        one row per genome-wide significant SNP
        results/gwas/gwas_loci.csv        SNPs merged into loci (<500 kb apart)
        results/gwas/gwas_genes.csv       one row per GWAS gene with its evidence
"""
import gzip
import json
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
OUT = ROOT / "results" / "gwas"
OUT.mkdir(parents=True, exist_ok=True)
P_GWS = 5e-8
LOCUS_GAP = 500_000
SKIN = {"Skin_Sun_Exposed_Lower_leg", "Skin_Not_Sun_Exposed_Suprapubic"}


def gencode_genes() -> pd.DataFrame:
    attr = re.compile(r'(\w+) "([^"]*)"')
    genes, tx2gene = [], {}
    with gzip.open(RAW / "GENCODE/gencode.v46.basic.annotation.gtf.gz", "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            c = line.split("\t", 8)
            if c[2] not in ("gene", "transcript"):
                continue
            a = dict(attr.findall(c[8]))
            gid = a["gene_id"].split(".")[0]
            if c[2] == "gene":
                genes.append((gid, a["gene_name"], a["gene_type"], c[0].removeprefix("chr"), int(c[3]), int(c[4])))
            else:
                tx2gene[a["transcript_id"].split(".")[0]] = gid
    g = pd.DataFrame(genes, columns=["ensembl", "symbol", "gene_type", "chr", "start", "end"])
    ent = pd.read_csv(RAW / "GENCODE/gencode.v46.metadata.EntrezGene.gz", sep="\t", header=None,
                      names=["tx", "entrez"], dtype=str)
    ent["ensembl"] = ent["tx"].str.split(".").str[0].map(tx2gene)
    e = ent.dropna().groupby("ensembl")["entrez"].agg(lambda s: sorted(set(s)))
    g["entrez"] = g["ensembl"].map(lambda x: e[x][0] if x in e and len(e[x]) == 1 else None)
    g["length"] = g["end"] - g["start"] + 1
    g = g[~g["chr"].isin(["M"])]
    g.to_csv(ROOT / "data/processed/gencode_genes.csv", index=False)
    print(f"GENCODE v46: {len(g)} genes, {(g.gene_type == 'protein_coding').sum()} protein-coding, "
          f"{g.entrez.notna().sum()} with a unique Entrez ID")
    return g


def gwas_snps() -> pd.DataFrame:
    assoc = json.loads((RAW / "GWAS/associations.json").read_text())
    rows, skipped = [], 0
    for a in assoc:
        if a.get("p_value") is None or a["p_value"] >= P_GWS:
            continue
        snps = [s["rs_id"] for s in a.get("snp_allele") or []]
        locs = a.get("locations") or []
        if len(snps) != len(locs) or not snps:
            skipped += 1
            continue
        for rs, loc in zip(snps, locs):
            m = re.fullmatch(r"(\w+):(\d+)", loc or "")
            if not rs.startswith("rs") or not m:
                skipped += 1
                continue
            rows.append({"rsid": rs, "chr": m.group(1), "pos": int(m.group(2)), "p": a["p_value"],
                         "study": a["accession_id"], "pmid": a.get("pubmed_id"),
                         "catalog_mapped_genes": ";".join(a.get("mapped_genes") or [])})
    d = pd.DataFrame(rows)
    print(f"GWAS: {len(d)} significant SNP-association rows; {skipped} skipped (no rsID/position or multi-SNP mismatch)")
    s = d.sort_values("p").groupby("rsid").agg(
        chr=("chr", "first"), pos=("pos", "first"), best_p=("p", "min"),
        studies=("study", lambda x: ";".join(sorted(set(x)))), n_studies=("study", "nunique"),
        catalog_mapped_genes=("catalog_mapped_genes", "first")).reset_index()
    return s


def nearest(snps: pd.DataFrame, genes: pd.DataFrame) -> pd.DataFrame:
    pc = genes[genes["gene_type"] == "protein_coding"]
    by_chr = {c: g for c, g in pc.groupby("chr")}
    res = []
    for r in snps.itertuples():
        g = by_chr.get(r.chr)
        if g is None:
            res.append(("", "", np.nan))
            continue
        dist = np.where((g["start"] <= r.pos) & (r.pos <= g["end"]), 0,
                        np.minimum((g["start"] - r.pos).abs(), (g["end"] - r.pos).abs()))
        best = g[dist == dist.min()]
        res.append((";".join(best["symbol"]), ";".join(best["entrez"].fillna("NA")), int(dist.min())))
    snps["nearest_gene"], snps["nearest_entrez"], snps["nearest_distance_bp"] = zip(*res)
    return snps


def skin_eqtls(snps: pd.DataFrame, genes: pd.DataFrame) -> pd.DataFrame:
    ens2 = genes.set_index("ensembl")[["symbol", "entrez"]]
    cache = {}
    p = RAW / "GTEx/eqtl_cache.jsonl"
    for line in p.read_text().splitlines():
        try:
            rec = json.loads(line)
        except json.JSONDecodeError:  # half-written line from an interrupted download
            continue
        cache[rec["rsid"]] = rec
    sym, ent, in_gtex = [], [], []
    for rs in snps["rsid"]:
        rec = cache.get(rs)
        in_gtex.append(bool(rec and rec["variant_ids"]))
        hits = {} if rec is None else {e["gencodeId"].split(".")[0]: e for e in rec["eqtls"]
                                       if e["tissueSiteDetailId"] in SKIN}
        ids = sorted(hits)
        sym.append(";".join(ens2["symbol"].get(i, hits[i]["geneSymbol"]) for i in ids))
        ent.append(";".join(str(ens2["entrez"].get(i)) for i in ids if pd.notna(ens2["entrez"].get(i))))
    snps["in_gtex"], snps["skin_eqtl_genes"], snps["skin_eqtl_entrez"] = in_gtex, sym, ent
    missing = sum(rs not in cache for rs in snps["rsid"])
    print(f"GTEx: {sum(in_gtex)} of {len(snps)} SNPs found in GTEx; {missing} not yet queried; "
          f"{(snps.skin_eqtl_genes != '').sum()} are skin eQTLs")
    return snps


def loci(snps: pd.DataFrame) -> pd.DataFrame:
    snps = snps.sort_values(["chr", "pos"]).reset_index(drop=True)
    ids, n = [], 0
    prev = (None, -10**12)
    for r in snps.itertuples():
        if r.chr != prev[0] or r.pos - prev[1] > LOCUS_GAP:
            n += 1
        ids.append(f"L{n:04d}")
        prev = (r.chr, r.pos)
    snps["locus"] = ids
    def agg(g):
        lead = g.loc[g["best_p"].idxmin()]
        split = lambda col: ";".join(sorted({x for v in g[col] for x in v.split(";") if x}))
        return pd.Series({"chr": lead["chr"], "start": g["pos"].min(), "end": g["pos"].max(),
                          "n_snps": len(g), "lead_rsid": lead["rsid"], "lead_p": lead["best_p"],
                          "lead_nearest_gene": lead["nearest_gene"],
                          "nearest_genes_all_snps": split("nearest_gene"),
                          "skin_eqtl_genes": split("skin_eqtl_genes")})
    L = snps.groupby("locus").apply(agg, include_groups=False).reset_index()
    return snps, L


def gene_table(snps: pd.DataFrame, genes: pd.DataFrame) -> pd.DataFrame:
    ev = defaultdict(lambda: {"nearest": 0, "skin_eqtl": 0, "best_p": 1.0, "loci": set()})
    for r in snps.itertuples():
        for e in filter(lambda x: x and x != "NA", r.nearest_entrez.split(";")):
            ev[e]["nearest"] += 1
            ev[e]["best_p"] = min(ev[e]["best_p"], r.best_p)
            ev[e]["loci"].add(r.locus)
        for e in filter(None, r.skin_eqtl_entrez.split(";")):
            ev[e]["skin_eqtl"] += 1
            ev[e]["best_p"] = min(ev[e]["best_p"], r.best_p)
            ev[e]["loci"].add(r.locus)
    sym = genes.dropna(subset=["entrez"]).drop_duplicates("entrez").set_index("entrez")["symbol"]
    t = pd.DataFrame([{"entrez": e, "symbol": sym.get(e, ""), "n_snps_nearest": v["nearest"],
                       "n_snps_skin_eqtl": v["skin_eqtl"], "best_snp_p": v["best_p"],
                       "loci": ";".join(sorted(v["loci"]))} for e, v in ev.items()])
    t["evidence"] = np.select([(t.n_snps_nearest > 0) & (t.n_snps_skin_eqtl > 0), t.n_snps_nearest > 0],
                              ["nearest+skin_eqtl", "nearest"], "skin_eqtl")
    return t.sort_values("best_snp_p")


def main() -> None:
    genes = gencode_genes()
    snps = gwas_snps()
    snps = nearest(snps, genes)
    snps = skin_eqtls(snps, genes)
    snps, L = loci(snps)
    snps.to_csv(OUT / "gwas_snps.csv", index=False, float_format="%.3g")
    L.to_csv(OUT / "gwas_loci.csv", index=False, float_format="%.3g")
    G = gene_table(snps, genes)
    G.to_csv(OUT / "gwas_genes.csv", index=False, float_format="%.3g")
    print(f"{len(snps)} SNPs in {len(L)} loci (<{LOCUS_GAP // 1000} kb merge); median distance to nearest gene "
          f"{snps.nearest_distance_bp.median():.0f} bp; {(snps.nearest_distance_bp == 0).mean():.0%} inside a gene")
    print(f"GWAS genes: {len(G)} total; nearest {int((G.n_snps_nearest > 0).sum())}, "
          f"skin eQTL {int((G.n_snps_skin_eqtl > 0).sum())}, both {int((G.evidence == 'nearest+skin_eqtl').sum())}")
    agree = (snps["catalog_mapped_genes"].fillna("").str.split(";").apply(set)
             & snps["nearest_gene"].str.split(";").apply(set)).apply(bool).mean()
    print(f"Our nearest gene is among the Catalog's own mapped genes for {agree:.0%} of SNPs")


if __name__ == "__main__":
    main()
