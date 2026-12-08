import sys
import anndata as ad
import numpy as np
import scipy.sparse as sp
from sklearn.cluster import MiniBatchKMeans
from sklearn.decomposition import TruncatedSVD
from sklearn.preprocessing import normalize

## VIASH START
par = {
    "input": "resources_test/task_batch_integration/cxg_immune_cell_atlas/dataset.h5ad",
    "output": "output.h5ad",
    "n_pcs": 50,
    "theta": 2.0,
    "k_neighbors": 30,
    "seed": 0,
}
meta = {
    "name": "harmony_eb_graph",
    "resources_dir": "src/utils",
}
## VIASH END

sys.path.append(meta["resources_dir"])
from read_anndata_partial import read_anndata


def _harmony_soft_cluster_align(
    Z: np.ndarray,
    batches: np.ndarray,
    n_clusters: int | None = None,
    theta: float = 2.0,
    sigma: float = 0.1,
    lam: float = 1.0,
    n_iter: int = 10,
    seed: int = 0,
) -> tuple[np.ndarray, np.ndarray]:
    """Iterative cosine soft-cluster mixture-of-experts ridge batch alignment."""
    n = Z.shape[0]
    b_arr = np.asarray(batches, dtype=str)
    uniq_b, b_inv = np.unique(b_arr, return_inverse=True)
    n_b = len(uniq_b)
    if n_b <= 1:
        return Z.astype(np.float32), np.ones((n, 1), dtype=np.float32)

    K = n_clusters if n_clusters is not None else int(np.clip(round(np.sqrt(n) / 1.5), 10, 60))
    K = min(K, max(2, n // 15))

    Phi = np.zeros((n, n_b), dtype=np.float64)
    Phi[np.arange(n), b_inv] = 1.0
    Pr_b = Phi.mean(axis=0)

    Z_orig = Z.astype(np.float64, copy=True)
    Z_corr = Z_orig.copy()
    Z_cos = normalize(Z_corr, norm="l2", axis=1)

    km = MiniBatchKMeans(n_clusters=K, random_state=seed, batch_size=min(2048, n), n_init=5)
    km.fit(Z_cos)
    Y_cent = normalize(km.cluster_centers_.astype(np.float64), norm="l2", axis=1)

    sim = Z_cos @ Y_cent.T
    logits = -2.0 * (1.0 - sim) / max(sigma, 1e-3)
    logits -= logits.max(axis=1, keepdims=True)
    R = np.exp(logits)
    R /= np.maximum(R.sum(axis=1, keepdims=True), 1e-12)

    Phi_aug = np.hstack([np.ones((n, 1), dtype=np.float64), Phi])
    reg_diag = np.diag(np.concatenate([[0.0], np.full(n_b, lam, dtype=np.float64)]))

    for _ in range(n_iter):
        Z_cos = normalize(Z_corr, norm="l2", axis=1)
        Y_cent = normalize(R.T @ Z_cos + 1e-8, norm="l2", axis=1)

        O = Phi.T @ R
        N_k = R.sum(axis=0, keepdims=True)
        E = Pr_b[:, None] * N_k
        omega = ((E + 1.0) / (O + 1.0)) ** theta
        omega_cell = omega[b_inv]

        sim = Z_cos @ Y_cent.T
        log_r = -2.0 * (1.0 - sim) / max(sigma, 1e-3) + np.log(np.maximum(omega_cell, 1e-12))
        log_r -= log_r.max(axis=1, keepdims=True)
        R = np.exp(log_r)
        R /= np.maximum(R.sum(axis=1, keepdims=True), 1e-12)

        Z_next = Z_orig.copy()
        for k in range(K):
            rk = R[:, k]
            if rk.sum() < 5.0:
                continue
            Phi_w = Phi_aug * rk[:, None]
            lhs = Phi_w.T @ Phi_aug + reg_diag
            rhs = Phi_w.T @ Z_orig
            W_k = np.linalg.solve(lhs, rhs)
            Z_next -= (rk[:, None]) * (Phi @ W_k[1:, :])
        Z_corr = Z_next

    return Z_corr.astype(np.float32), R.astype(np.float32)


def _covariate_eb_feature_correction(
    X_norm: np.ndarray | sp.spmatrix,
    batches: np.ndarray,
    R_bio: np.ndarray,
    eb_shrink: float = 0.15,
    max_chunk_bytes: int = 64 * 1024 * 1024,
) -> sp.csr_matrix:
    """Biological-covariate-conditioned Empirical-Bayes gene correction (<=64 MB chunks)."""
    n, g = X_norm.shape
    b_arr = np.asarray(batches, dtype=str)
    uniq_b, b_inv = np.unique(b_arr, return_inverse=True)
    n_b = len(uniq_b)
    if n_b <= 1:
        return X_norm.tocsr().astype(np.float32) if sp.issparse(X_norm) else sp.csr_matrix(X_norm, dtype=np.float32)

    Phi = np.zeros((n, n_b), dtype=np.float64)
    Phi[np.arange(n), b_inv] = 1.0
    K = R_bio.shape[1]
    D_mat = np.hstack([R_bio.astype(np.float64), Phi])
    reg = np.zeros(K + n_b, dtype=np.float64)
    reg[:K] = 1e-2
    reg[K:] = 1.0
    G_inv = np.linalg.inv(D_mat.T @ D_mat + np.diag(reg))
    Proj = G_inv @ D_mat.T

    X_csc = X_norm.tocsc() if sp.issparse(X_norm) else np.asarray(X_norm, dtype=np.float32)
    b_counts = np.array([(b_inv == bi).sum() for bi in range(n_b)], dtype=np.float64)
    b_masks = [b_inv == bi for bi in range(n_b)]
    gene_chunk = max(32, min(2048, int(max_chunk_bytes // max(n * 8, 1))))

    out_blocks = []
    for s in range(0, g, gene_chunk):
        e = min(g, s + gene_chunk)
        X_blk = (
            X_csc[:, s:e].toarray().astype(np.float64)
            if sp.issparse(X_csc)
            else np.asarray(X_csc[:, s:e], dtype=np.float64)
        )

        coefs = Proj @ X_blk
        bio_hat = R_bio.astype(np.float64) @ coefs[:K]
        gamma_b = coefs[K:]
        gamma_mean = (b_counts[:, None] * gamma_b).sum(axis=0, keepdims=True) / float(n)
        gamma_b = gamma_b - gamma_mean
        gamma_star = gamma_b * (1.0 / (1.0 + eb_shrink))

        resid = X_blk - bio_hat - gamma_star[b_inv]
        global_var = np.maximum(np.var(resid, axis=0, keepdims=True), 1e-6)

        X_adj = np.empty_like(X_blk, dtype=np.float32)
        for bi, m in enumerate(b_masks):
            nb = int(m.sum())
            if nb < 5:
                X_adj[m] = np.clip(bio_hat[m] + resid[m], 0.0, None).astype(np.float32)
                continue
            b_var = np.var(resid[m], axis=0, keepdims=True)
            w_b = float(nb) / (float(nb) + 15.0)
            ratio = np.clip(w_b * (b_var / global_var) + (1.0 - w_b) * 1.0, 0.35, 3.0)
            scale_factor = 1.0 / np.sqrt(ratio)
            adj_b = bio_hat[m] + resid[m] * scale_factor
            X_adj[m] = np.clip(adj_b, 0.0, None).astype(np.float32)

        out_blocks.append(sp.csc_matrix(X_adj))

    return sp.hstack(out_blocks, format="csr")


def _chunked_cosine_topk(
    Z_query: np.ndarray,
    Z_ref: np.ndarray,
    k: int,
    q_chunk: int = 2048,
    r_chunk: int = 8192,
) -> tuple[np.ndarray, np.ndarray]:
    """Deterministic, memory-bounded BLAS SGEMM exact cosine top-k neighbor search."""
    n_q = Z_query.shape[0]
    n_r = Z_ref.shape[0]
    k_eff = min(k, n_r)
    out_d = np.empty((n_q, k_eff), dtype=np.float32)
    out_i = np.empty((n_q, k_eff), dtype=np.int32)

    for qs in range(0, n_q, q_chunk):
        qe = min(n_q, qs + q_chunk)
        Zq = Z_query[qs:qe]
        best_d = None
        best_i = None
        for rs in range(0, n_r, r_chunk):
            re = min(n_r, rs + r_chunk)
            Zr = Z_ref[rs:re]
            d_blk = np.clip(1.0 - (Zq @ Zr.T), 0.0, 2.0)
            kb = min(k_eff, re - rs)
            if kb < re - rs:
                part = np.argpartition(d_blk, kb - 1, axis=1)[:, :kb]
                row_idx = np.arange(qe - qs)[:, None]
                d_sub = d_blk[row_idx, part]
                i_sub = (part + rs).astype(np.int32)
            else:
                d_sub = d_blk
                i_sub = np.broadcast_to(np.arange(rs, re, dtype=np.int32)[None, :], d_blk.shape).copy()

            if best_d is None:
                best_d, best_i = d_sub, i_sub
            else:
                cat_d = np.hstack([best_d, d_sub])
                cat_i = np.hstack([best_i, i_sub])
                part2 = np.argpartition(cat_d, k_eff - 1, axis=1)[:, :k_eff]
                row_idx = np.arange(qe - qs)[:, None]
                best_d = cat_d[row_idx, part2]
                best_i = cat_i[row_idx, part2]

        ord_idx = np.lexsort((best_i, best_d))
        row_idx = np.arange(qe - qs)[:, None]
        out_d[qs:qe] = best_d[row_idx, ord_idx]
        out_i[qs:qe] = best_i[row_idx, ord_idx]
    return out_d, out_i


def _distance_gated_fuzzy_batch_graph(
    X_emb: np.ndarray,
    batches: np.ndarray,
    k_per_batch: int = 8,
    total_k: int = 30,
    gate_ratio: float = 1.65,
) -> tuple[sp.csr_matrix, sp.csr_matrix]:
    """Distance-gated fuzzy batch-balanced cosine kNN graph."""
    n = X_emb.shape[0]
    Z = normalize(X_emb.astype(np.float32), norm="l2", axis=1)
    b_arr = np.asarray(batches, dtype=str)
    uniq_b = np.unique(b_arr)
    n_b = len(uniq_b)

    b_idx_map = {b: np.where(b_arr == b)[0].astype(np.int32) for b in uniq_b}
    intra_scale = np.full(n, 0.5, dtype=np.float32)
    valid_batches = []
    for b in uniq_b:
        idx_b = b_idx_map[b]
        nb = len(idx_b)
        if nb <= 1:
            continue
        valid_batches.append(b)
        k_in = min(10, nb)
        d_in, _ = _chunked_cosine_topk(Z[idx_b], Z[idx_b], k=k_in)
        intra_scale[idx_b] = np.maximum(np.median(d_in[:, 1:], axis=1), 0.02).astype(np.float32)

    if not valid_batches:
        empty = sp.csr_matrix((n, n), dtype=np.float64)
        return empty, empty

    k_each = max(3, min(k_per_batch, int(np.ceil(total_k / max(n_b, 1))) + 3))
    cand_nbrs = []
    cand_dists = []
    cand_eff_dists = []
    arange_n = np.arange(n, dtype=np.int32)[:, None]

    for b_tgt in valid_batches:
        idx_t = b_idx_map[b_tgt]
        k_q = min(k_each + 1, len(idx_t))
        d_q, i_q = _chunked_cosine_topk(Z, Z[idx_t], k=k_q)
        g_idx = idx_t[i_q]
        is_self = g_idx == arange_n
        d_q = np.where(is_self, 10.0, d_q).astype(np.float32)

        is_cross = (b_arr != b_tgt)[:, None]
        excess = np.maximum(d_q - gate_ratio * intra_scale[:, None], 0.0)
        eff_d = np.where(is_cross, d_q + 2.5 * excess, d_q)

        cand_nbrs.append(g_idx)
        cand_dists.append(d_q)
        cand_eff_dists.append(eff_d)

    all_nbrs = np.hstack(cand_nbrs)
    all_dists = np.hstack(cand_dists)
    all_eff = np.hstack(cand_eff_dists)

    k_keep = min(total_k, max(1, all_nbrs.shape[1] - 1))
    if k_keep < all_nbrs.shape[1]:
        part = np.argpartition(all_eff, k_keep - 1, axis=1)[:, :k_keep]
        sel_nbrs = all_nbrs[arange_n, part]
        sel_dists = all_dists[arange_n, part]
        sel_eff = all_eff[arange_n, part]
    else:
        sel_nbrs, sel_dists, sel_eff = all_nbrs, all_dists, all_eff

    ord_in = np.lexsort((sel_nbrs, sel_eff))
    sel_nbrs = sel_nbrs[arange_n, ord_in]
    sel_dists = sel_dists[arange_n, ord_in]
    sel_eff = sel_eff[arange_n, ord_in]

    rho = sel_eff[:, 0:1]
    sigma = np.maximum(np.median(sel_eff - rho, axis=1, keepdims=True), 1e-4)
    w = np.exp(-np.maximum(sel_eff - rho, 0.0) / sigma).astype(np.float32)

    valid = (sel_dists < 5.0) & (sel_nbrs != arange_n)
    rows = np.broadcast_to(arange_n, sel_nbrs.shape)[valid]
    cols = sel_nbrs[valid]
    d_vals = np.maximum(sel_dists[valid], 1e-6).astype(np.float64)
    w_vals = np.clip(w[valid], 1e-6, 1.0).astype(np.float64)

    D_mat = sp.csr_matrix((d_vals, (rows, cols)), shape=(n, n), dtype=np.float64)
    W_mat = sp.csr_matrix((w_vals, (rows, cols)), shape=(n, n), dtype=np.float64)
    W_sym = W_mat + W_mat.T - W_mat.multiply(W_mat.T)
    D_sym = D_mat.maximum(D_mat.T)
    W_sym.eliminate_zeros()
    D_sym.eliminate_zeros()
    return W_sym.tocsr(), D_sym.tocsr()


def fit_harmony_eb_graph(
    X_norm: np.ndarray | sp.spmatrix,
    batches: np.ndarray,
    hvg_mask: np.ndarray | None = None,
    n_pcs: int = 50,
    theta: float = 2.0,
    k_neighbors: int = 30,
    seed: int = 0,
) -> dict:
    """Compute tri-output [feature, embedding, graph] batch integration."""
    n, g = X_norm.shape
    use_hvg = hvg_mask is not None and int(np.sum(hvg_mask)) >= 200 and int(np.sum(hvg_mask)) < g
    X_pca_in = X_norm[:, hvg_mask] if use_hvg else X_norm
    g_pca = X_pca_in.shape[1]

    X_l2 = normalize(X_pca_in.astype(np.float32), norm="l2", axis=1, copy=True)
    k_svd = min(n_pcs, n - 2, g_pca - 1)
    Z_raw = TruncatedSVD(n_components=max(2, k_svd), random_state=seed).fit_transform(X_l2).astype(np.float32)

    Z_emb, R_bio = _harmony_soft_cluster_align(Z_raw, batches, theta=theta, n_iter=10, seed=seed)
    X_corr = _covariate_eb_feature_correction(X_norm, batches, R_bio, eb_shrink=0.15)

    X_corr_pca = X_corr[:, hvg_mask] if use_hvg else X_corr
    X_corr_l2 = normalize(X_corr_pca.astype(np.float32), norm="l2", axis=1, copy=True)
    Z_corr_svd = TruncatedSVD(n_components=max(2, k_svd), random_state=seed).fit_transform(X_corr_l2).astype(np.float32)
    Z_emb_2, _ = _harmony_soft_cluster_align(Z_corr_svd, batches, theta=theta, n_iter=8, seed=seed)

    X_emb_final = Z_emb_2.astype(np.float64, copy=True)
    b_arr = np.asarray(batches, dtype=str)
    g_mean = X_emb_final.mean(axis=0, keepdims=True)
    for ub in np.unique(b_arr):
        m = b_arr == ub
        if m.sum() >= 2:
            X_emb_final[m] -= X_emb_final[m].mean(axis=0, keepdims=True) - g_mean
    X_emb_final = X_emb_final.astype(np.float32)

    conn, dist = _distance_gated_fuzzy_batch_graph(X_emb_final, batches, total_k=k_neighbors)

    return {
        "corrected_counts": X_corr,
        "X_emb": X_emb_final,
        "connectivities": conn,
        "distances": dist,
    }


print("Read input", flush=True)
adata = read_anndata(
    par["input"],
    X="layers/normalized",
    obs="obs",
    var="var",
    uns="uns",
)

batches = adata.obs["batch"].astype(str).to_numpy()
hvg_mask = adata.var["hvg"].to_numpy(dtype=bool) if "hvg" in adata.var.columns else None

print(f"Run HarmonyEB-Graph on shape={adata.shape}", flush=True)
res = fit_harmony_eb_graph(
    adata.X,
    batches=batches,
    hvg_mask=hvg_mask,
    n_pcs=int(par["n_pcs"]),
    theta=float(par["theta"]),
    k_neighbors=int(par["k_neighbors"]),
    seed=int(par["seed"]),
)

uns_out = {
    "dataset_id": adata.uns["dataset_id"],
    "normalization_id": adata.uns["normalization_id"],
    "method_id": meta["name"],
    "neighbors": {
        "connectivities_key": "connectivities",
        "distances_key": "distances",
        "params": {
            "n_neighbors": int(par["k_neighbors"]),
            "method": "harmony_eb_graph",
            "metric": "cosine",
        },
    },
}
if "dataset_organism" in adata.uns:
    uns_out["dataset_organism"] = adata.uns["dataset_organism"]

print("Store output", flush=True)
output = ad.AnnData(
    obs=adata.obs[[]],
    var=adata.var[[]],
    layers={
        "corrected_counts": res["corrected_counts"],
    },
    obsm={
        "X_emb": res["X_emb"],
    },
    obsp={
        "connectivities": res["connectivities"],
        "distances": res["distances"],
    },
    uns=uns_out,
)
output.write_h5ad(par["output"], compression="gzip")
