#!/usr/bin/env python3
import argparse
import gzip
import re
import tarfile
import tempfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy import sparse
from scipy.sparse.linalg import svds, LinearOperator
from scipy.cluster.vq import kmeans2


MARKERS = {
    "Myonuclei": ["MYH1", "MYH2", "MYH4", "TNNT3", "ACTA1"],
    "Satellite_MuSC": ["PAX7", "MYF5", "VCAM1", "ITGA7"],
    "FAP": ["PDGFRA", "COL1A1", "COL3A1", "DCN", "LUM"],
    "Adipocyte": ["ADIPOQ", "PLIN1", "FABP4", "LPL"],
    "Endothelial": ["PECAM1", "VWF", "KDR", "EMCN"],
    "Pericyte": ["RGS5", "CSPG4", "MCAM", "ACTA2"],
    "Macrophage": ["CD68", "LST1", "CSF1R", "AIF1"],
    "Lymphocyte": ["CD3D", "CD3E", "CD79A", "MS4A1"],
}


def open_text(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def read_sample(files, stem):
    matp = next(p for p in files if stem in p.name and "matrix.mtx" in p.name)
    genep = next(p for p in files if stem in p.name and ("genes.tsv" in p.name or "features.tsv" in p.name))
    barp = next(p for p in files if stem in p.name and "barcodes.tsv" in p.name)
    X = mmread(matp).tocsr().T
    with open_text(genep) as f:
        g = pd.read_csv(f, sep="\t", header=None, dtype=str)
    genes = g.iloc[:, 1] if g.shape[1] > 1 else g.iloc[:, 0]
    with open_text(barp) as f:
        bar = pd.read_csv(f, sep="\t", header=None, dtype=str).iloc[:, 0]
    if X.shape != (len(bar), len(genes)):
        raise ValueError(f"Matrix mismatch {stem}: {X.shape}, bars={len(bar)}, genes={len(genes)}")
    return X, genes.astype(str).to_numpy(), bar.astype(str).to_numpy()


def safe_extract(tar, destination):
    """Path-traversal-safe extraction compatible with the server's Python 3.10."""
    base = Path(destination).resolve()
    for member in tar.getmembers():
        target = (base / member.name).resolve()
        try:
            target.relative_to(base)
        except ValueError as exc:
            raise RuntimeError(f"Unsafe TAR member: {member.name}") from exc
    tar.extractall(destination)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tar", required=True)
    ap.add_argument("--candidate-genes", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--clusters", type=int, default=15)
    ap.add_argument("--stem-regex", default="")
    ap.add_argument("--dataset-label", default="GSE279877_muscle")
    args = ap.parse_args()
    out = Path(args.out_dir); out.mkdir(parents=True, exist_ok=True)
    cand = pd.read_csv(args.candidate_genes, sep="\t")
    symbols = sorted(set(cand.gene_name.dropna().astype(str)) - {"", "NA"})
    with tempfile.TemporaryDirectory(prefix="p1_sc_") as td:
        with tarfile.open(args.tar) as tar:
            safe_extract(tar, td)
        files = list(Path(td).rglob("*.gz"))
        stems = sorted({p.name.split("_barcodes.tsv")[0] for p in files if "barcodes.tsv" in p.name})
        if args.stem_regex:
            stems = [x for x in stems if re.search(args.stem_regex, x)]
        if not stems:
            raise RuntimeError(f"No matrix stems matched regex: {args.stem_regex!r}")
        mats, sample_ids, barcodes = [], [], []
        genes0 = None
        for stem in stems:
            X, genes, bar = read_sample(files, stem)
            if genes0 is None: genes0 = genes
            if not np.array_equal(genes0, genes): raise RuntimeError("Feature order differs across samples")
            mats.append(X); sample_ids.extend([stem] * X.shape[0]); barcodes.extend(bar)
        X = sparse.vstack(mats).tocsr().astype(np.float64)

    counts = np.asarray(X.sum(axis=1)).ravel(); detected = np.diff(X.indptr)
    upper_counts = np.quantile(counts, 0.998); upper_genes = np.quantile(detected, 0.998)
    keep = (counts >= 500) & (detected >= 200) & (counts <= upper_counts) & (detected <= upper_genes)
    X = X[keep]; counts = counts[keep]
    sample_ids = np.asarray(sample_ids)[keep]; barcodes = np.asarray(barcodes)[keep]
    X = sparse.diags(1e4 / np.maximum(counts, 1)) @ X
    X.data = np.log1p(X.data)
    mean = np.asarray(X.mean(axis=0)).ravel()
    var = np.asarray(X.multiply(X).mean(axis=0)).ravel() - mean * mean
    disp = var / np.maximum(mean, 1e-8)
    hvg = np.argsort(disp)[-min(3000, X.shape[1]):]
    Xh = X[:, hvg].tocsr()
    mh = np.asarray(Xh.mean(axis=0)).ravel()
    vh = np.asarray(Xh.multiply(Xh).mean(axis=0)).ravel() - mh * mh
    sh = np.sqrt(np.maximum(vh, 1e-6))
    def matvec(v): return (Xh @ (v / sh)) - np.ones(Xh.shape[0]) * np.dot(mh / sh, v)
    def rmatvec(u): return (Xh.T @ u) / sh - (mh / sh) * np.sum(u)
    def matmat(V): return (Xh @ (V / sh[:, None])) - np.ones((Xh.shape[0], 1)) @ ((mh / sh) @ V)[None, :]
    def rmatmat(U): return (Xh.T @ U) / sh[:, None] - (mh / sh)[:, None] @ np.sum(U, axis=0)[None, :]
    op = LinearOperator(Xh.shape, matvec=matvec, rmatvec=rmatvec, matmat=matmat,
                        rmatmat=rmatmat, dtype=np.float64)
    kpc = min(30, X.shape[0]-1, len(hvg)-1)
    u, s, _ = svds(op, k=kpc, which="LM", random_state=20260918)
    order = np.argsort(s)[::-1]
    pcs = u[:, order] * s[order]
    ncl = min(args.clusters, max(2, X.shape[0]//200))
    pcx = pcs[:, :20]
    pcx = (pcx - np.median(pcx, axis=0)) / np.maximum(np.std(pcx, axis=0), 1e-8)
    pcx = np.clip(pcx, -8, 8)
    _, cluster = kmeans2(pcx, ncl, minit="++", iter=100, seed=20260918)

    gene_to_i = {g: i for i, g in enumerate(genes0)}
    labels, label_rows = {}, []
    for c in sorted(set(cluster)):
        ix = cluster == c
        scores = {}
        for label, markers in MARKERS.items():
            gi = [gene_to_i[g] for g in markers if g in gene_to_i]
            scores[label] = float(np.asarray(X[ix][:, gi].mean()).ravel()[0]) if gi else 0.0
        lab = max(scores, key=scores.get)
        ordered = sorted(scores.items(), key=lambda z: z[1], reverse=True)
        margin = ordered[0][1] - ordered[1][1]
        confidence = "low" if margin < 0.10 else ("moderate" if margin < 0.25 else "high")
        labels[c] = "Ambiguous" if confidence == "low" else lab
        label_rows.append({"cluster": c, "cell_type": labels[c], "suggested_cell_type": lab,
                           "annotation_confidence": confidence, "marker_score": ordered[0][1],
                           "second_score": ordered[1][1], "marker_margin": margin,
                           "n_cells": int(ix.sum())})
    cell_type = np.array([labels[c] for c in cluster])
    cell = pd.DataFrame({"barcode": barcodes, "sample": sample_ids, "cluster": cluster,
                         "cell_type": cell_type, "PC1": pcs[:,0], "PC2": pcs[:,1],
                         "n_counts": counts})
    cell.insert(0, "dataset", args.dataset_label)
    cell.to_csv(out / "cell_metadata.tsv.gz", sep="\t", index=False, compression="gzip")
    label_table = pd.DataFrame(label_rows)
    label_table.insert(0, "dataset", args.dataset_label)
    label_table.to_csv(out / "cluster_annotation_audit.tsv", sep="\t", index=False)

    rows = []
    for ct in sorted(set(cell_type)):
        ix = cell_type == ct
        for gene in symbols:
            if gene not in gene_to_i: continue
            z = np.asarray(X[ix, gene_to_i[gene]].todense()).ravel()
            rows.append({"dataset": args.dataset_label, "cell_type": ct, "gene": gene, "n_cells": int(ix.sum()),
                         "mean_log_expression": float(z.mean()), "pct_expressed": float((z > 0).mean())})
    pd.DataFrame(rows).to_csv(out / "candidate_gene_celltype_expression.tsv", sep="\t", index=False)
    print(f"SINGLE_CELL_COMPLETE cells={X.shape[0]} genes={X.shape[1]} candidates={len(symbols)}")


if __name__ == "__main__":
    main()
