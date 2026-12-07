import sys
import anndata as ad

## VIASH START
par = {
    "input_dataset": "resources_test/task_batch_integration/cxg_immune_cell_atlas/dataset.h5ad",
    "output": "output.h5ad",
}
meta = {
    "name": "no_integration_feature",
    "resources_dir": "src/utils",
}
## VIASH END

sys.path.append(meta["resources_dir"])
from read_anndata_partial import read_anndata

print("Read input_dataset", flush=True)
adata = read_anndata(
    par["input_dataset"], X="layers/normalized", obs="obs", var="var", uns="uns"
)
print(adata, flush=True)

print("Create output", flush=True)
output = ad.AnnData(
    layers={"corrected_counts": adata.X},
    obs=adata.obs[[]],
    var=adata.var[[]],
    uns={
        "dataset_id": adata.uns["dataset_id"],
        "normalization_id": adata.uns["normalization_id"],
        "method_id": meta["name"],
    },
)
print(output, flush=True)

print("Store outputs", flush=True)
output.write_h5ad(par["output"], compression="gzip")
