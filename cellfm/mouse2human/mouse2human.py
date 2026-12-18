import scanpy as sc
import pandas as pd
import anndata

for tis in ['Colon','Kidney','Lung','Spleen','Stomach','Testis','Thymus','Fat','Heart','Hippocampus','Liver','Muscle']:
    adata = sc.read_loom('cellfm/mouse2human/loom/'+tis+'.loom')
    sc.pp.filter_cells(adata, min_genes=0)  
    sc.pp.filter_genes(adata, min_cells=0)
    adata.var["MT"] = adata.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["MT"], percent_top=None, log1p=False, inplace=True)
    meta = pd.read_csv('cellfm/mouse2human/meta/'+tis+'_meta.csv', index_col=0)
    (meta.index == adata.obs.index).all()
    adata.obs[['tissue','orig.ident','group','abbreviation']] = meta[['tissue','orig.ident','group','abbreviation']]
    adata.write('cellfm/mouse2human/h5ad/'+tis+'.h5ad')
    
    if tis=='Colon':
        merged_adata = adata
    else:
        merged_adata = anndata.concat(
            [merged_adata, adata], join='outer', # 'outer'=并集, 'inner'=交集
        )
    
merged_adata.write('cellfm/mouse2human/h5ad/merged_data.h5ad')
