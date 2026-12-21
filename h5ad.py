import scanpy as sc
import pandas as pd

# 示例
colon1 = sc.read_10x_mtx(
    "data/scRNA_seq/Colon_1/",  # the directory with the `.mtx` file
    var_names="gene_symbols",  # use gene symbols for the variable names (variables-axis index)
    cache=True,  # write a cache file for faster subsequent reading
)
sc.pp.filter_cells(colon1, min_genes=200)  # this does nothing, in this specific case
sc.pp.filter_genes(colon1, min_cells=3)
colon1.obs

for tis in ['Colon','Kidney','Lung','Spleen','Stomach','Testis','Thymus','Fat','Heart','Hippocampus','Liver','Muscle']:
    adata = sc.read_loom('h5ad/'+tis+'.loom')
    sc.pp.filter_cells(adata, min_genes=0)  
    sc.pp.filter_genes(adata, min_cells=0)
    adata.var["mt"] = adata.var_names.str.startswith("mt-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
    meta = pd.read_csv('h5ad/meta_'+tis+'.csv', index_col=0)
    (meta.index == adata.obs.index).all()
    adata.obs[['tissue','orig.ident','group','cluster','abbreviation']] = meta[['tissue','orig.ident','group','cluster','abbreviation']]
    adata.write('h5ad/'+tis+'.h5ad')
adata = sc.read_h5ad('h5ad/'+tis+'.h5ad')