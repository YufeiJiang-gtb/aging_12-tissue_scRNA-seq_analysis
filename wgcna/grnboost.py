'''
pyscenic grn "wgcna/sub_harm.loom" "wgcna/DEG.txt" \
  -o wgcna/adj.csv --num_workers 8 \
  --method grnboost2

pyscenic add_cor wgcna/adj.csv wgcna/sub_harm.loom \
    --output wgcna/adjacencies_with_correlations.csv \
    --mask_dropouts
    
pyscenic grn "wgcna/Young.loom" "wgcna/DEG.txt" \
  -o wgcna/Young_adj.csv --num_workers 12 \
  --method grnboost2 --seed 42
pyscenic add_cor wgcna/Young_adj.csv wgcna/Young.loom \
    --output wgcna/Young_adjacencies_with_correlations.csv \
    --mask_dropouts
    
pyscenic grn "wgcna/Aged.loom" "wgcna/DEG.txt" \
  -o wgcna/Aged_adj.csv --num_workers 12 \
  --method grnboost2 --seed 42
pyscenic add_cor wgcna/Aged_adj.csv wgcna/Aged.loom \
    --output wgcna/Aged_adjacencies_with_correlations.csv \
    --mask_dropouts
    
pyscenic grn "wgcna/sEV.loom" "wgcna/DEG.txt" \
  -o wgcna/sEV_adj.csv --num_workers 12 \
  --method grnboost2 --seed 42
pyscenic add_cor wgcna/sEV_adj.csv wgcna/sEV.loom \
    --output wgcna/sEV_adjacencies_with_correlations.csv \
    --mask_dropouts
'''
