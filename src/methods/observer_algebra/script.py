"""OpenProblems.bio `task_batch_integration` method: Strictly Pure Raw-Counts Observer Algebra (`multiobserver`).

Enforces the Raw-Data Axiom (WE CANNOT CHANGE THE DATA, WE DO NOT KNOW WHAT IS NOISE):
  1. Drops all normalized/PCA/HVG-filtered variants (`layers["normalized"]`, `obsm["X_pca"]`, `batch_hvg`
     column subsetting, count denoising) and reads 100% unmodified raw `layers["counts"]` across ALL
     genes directly (`max_dim=None`, zero `sklearn`).
  2. Partitions ALL raw genes into M = 3 disjoint non-overlapping gene observers (`0::3`, `1::3`, `2::3`)
     wrapped in explicit `Log1p` sensor units from `project.toml` (`--profile best`) or `project.strict.toml`
     (`--profile strict`) via one-time O(nnz) CSR ingest with `max_dim=None`.
  3. Fits Two-Level Laird-Ware `MultiObserverCalculus(max_dim=None, groups=batch)` (strictly unsupervised,
     zero access to `cell_type` labels) and outputs the Fisher + PoE Bures-aligned consensus state
     (`calc.infer_aligned`) as `obsm["X_emb"]` (`method_types: [embedding]`, never altering counts).
"""

from __future__ import annotations

import argparse
import sys
import tomllib
from pathlib import Path

import anndata as ad
import numpy as np
import scipy.sparse as sp
from multiobserver import Linear, Log1p, MultiObserverCalculus, Observer

## VIASH START
par = {
    "input": "resources_test/task_batch_integration/cxg_immune_cell_atlas/dataset.h5ad",
    "output": "output.h5ad",
    "output_model": "",
    "n_panels": 3,
    "k_candidates": None,
    "n_iter": 35,
    "profile": "best",
    "device": "auto",
}
meta = {"name": "observer_algebra", "resources_dir": str(Path(__file__).resolve().parent)}
## VIASH END

RES_DIR = Path(meta.get("resources_dir", Path(__file__).resolve().parent))


def _load_project_toml(profile: str = "best") -> dict:
    fname = "project.strict.toml" if str(profile).strip().lower() == "strict" else "project.toml"
    p = RES_DIR / fname
    if not p.is_file():
        p = RES_DIR / "project.toml"
    return tomllib.loads(p.read_text(encoding="utf-8")) if p.is_file() else {}


def _build_unit_from_spec(ospec: dict, default_label: str = "counts") -> Linear | Log1p:
    u = str(ospec.get("unit", "log1p")).strip().lower()
    sp_pol = str(ospec.get("scale_policy", "per_channel"))
    ep_pol = str(ospec.get("exposure", "row_sum"))
    return Log1p(default_label, scale_policy=sp_pol, exposure=ep_pol) if u == "log1p" else Linear(default_label, scale_policy=sp_pol, exposure=ep_pol)


def _override_par_from_cli(defaults: dict) -> dict:
    if len(sys.argv) <= 1:
        return defaults
    p = argparse.ArgumentParser(description="OpenProblems task_batch_integration: Pure Raw-Counts Observer Algebra")
    p.add_argument("--input", default=defaults["input"])
    p.add_argument("--output", default=defaults["output"])
    p.add_argument("--seed", type=int, default=int(defaults.get("seed") or 0))
    p.add_argument("--output_model", default=str(defaults.get("output_model") or ""))
    p.add_argument("--n_panels", type=int, default=int(defaults["n_panels"]))
    p.add_argument("--k_candidates", type=int, nargs="*", default=list(defaults.get("k_candidates") or []))
    p.add_argument("--n_iter", type=int, default=int(defaults["n_iter"]))
    p.add_argument("--profile", choices=["best", "strict"], default=str(defaults.get("profile", "best")))
    p.add_argument("--device", default=str(defaults.get("device", "auto")))
    args = p.parse_args()
    out = dict(defaults)
    out.update(
        {
            "input": args.input,
            "output": args.output,
            "output_model": args.output_model,
            "n_panels": args.n_panels,
            "k_candidates": args.k_candidates,
            "n_iter": args.n_iter,
            "profile": args.profile,
            "device": args.device,
        }
    )
    return out


def _get_raw_counts(adata: ad.AnnData) -> sp.csr_matrix:
    if "counts" in adata.layers:
        mat = adata.layers["counts"]
    elif adata.raw is not None and adata.raw.X is not None and adata.raw.shape == adata.shape:
        mat = adata.raw.X
    elif adata.X is not None:
        mat = adata.X
    else:
        raise KeyError("Expected raw `layers['counts']` in input AnnData.")
    return mat.tocsr().astype(np.float64) if sp.issparse(mat) else sp.csr_matrix(np.asarray(mat, dtype=np.float64))


def run(cfg: dict, method_name: str) -> None:
    print(
        ">> Reading input dataset.h5ad (strictly unsupervised, dropping normalized/PCA/HVG variants, "
        "100% unmodified raw layers['counts'], max_dim=None)...",
        flush=True,
    )
    adata = ad.read_h5ad(cfg["input"])
    x_csr = _get_raw_counts(adata)
    batches = adata.obs["batch"].astype(str).to_numpy()
    use_groups = len(np.unique(batches)) >= 2
    n_cells, n_genes = int(x_csr.shape[0]), int(x_csr.shape[1])
    n_panels = max(2, min(int(cfg["n_panels"]), n_genes))

    profile = str(cfg.get("profile", "best")).strip().lower()
    proj = _load_project_toml(profile)
    unit_spec = _build_unit_from_spec((proj.get("observer_specs") or {}).get("GenePanel", {}), "counts")
    views = {
        f"GenePanel_{p_idx + 1}": Observer(x_csr[:, p_idx::n_panels], unit_spec)
        for p_idx in range(n_panels)
    }
    sum_d = sum(int(v.data.shape[1]) for v in views.values())
    max_d = max(int(v.data.shape[1]) for v in views.values())
    max_k = min(sum_d - max_d, n_cells - 5)
    raw_cands = cfg.get("k_candidates") or (proj.get("openproblems") or {}).get("k_candidates") or []
    k_cands = ([int(k) for k in raw_cands if 1 <= int(k) <= max_k] or None) if raw_cands else None
    dev_req = str(cfg.get("device", "auto"))

    print(
        f">> Fitting Two-Level Laird-Ware MultiObserverCalculus(profile={profile!r}, unit={unit_spec!r}, max_dim=None, groups={use_groups}, "
        f"N={n_cells}, G_raw={n_genes}, panels={n_panels}, k_candidates={k_cands})...",
        flush=True,
    )
    calc = MultiObserverCalculus(
        k=None,
        k_candidates=k_cands,
        max_dim=None,
        n_iter=int(cfg["n_iter"]),
        device=dev_req,
    ).fit(views, groups=batches if use_groups else None, allow_monotonic=True)
    print(f">> Selected latent k_={calc.k_} (LOO-R^2={calc.k_cv_scores_.get(calc.k_, float('nan')):.4f})", flush=True)

    out_model = str(cfg.get("output_model") or "").strip()
    if out_model:
        mdl_p = Path(out_model)
        mdl_p.parent.mkdir(parents=True, exist_ok=True)
        calc.save_npz(mdl_p)
        print(f">> Saved pure raw-unit MultiObserverCalculus .npz -> {mdl_p}", flush=True)

    s_aligned = np.asarray(calc.infer_aligned(views, groups=batches if use_groups else None).latent, dtype=np.float64)
    z_emb = np.nan_to_num(s_aligned, nan=0.0, posinf=0.0, neginf=0.0).astype(np.float32)

    uns_out = {
        "dataset_id": str(adata.uns.get("dataset_id", "unknown")),
        "normalization_id": str(adata.uns.get("normalization_id", "counts")),
        "method_id": str(method_name),
    }
    if "dataset_organism" in adata.uns:
        uns_out["dataset_organism"] = adata.uns["dataset_organism"]

    output = ad.AnnData(
        obs=adata.obs[[]].copy(),
        var=adata.var[[]].copy(),
        obsm={"X_emb": z_emb},
        uns=uns_out,
    )
    print(f">> Writing integrated AnnData (X_emb={z_emb.shape}, zero count alteration) -> {cfg['output']}", flush=True)
    output.write_h5ad(cfg["output"], compression="gzip")


if __name__ == "__main__":
    run(_override_par_from_cli(par), meta["name"])
