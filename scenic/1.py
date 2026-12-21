#wget https://resources.aertslab.org/cistarget/tf_lists/allTFs_mm.txt
#wget https://resources.aertslab.org/cistarget/databases/mus_musculus/mm10/refseq_r80/mc_v10_clust/gene_based/mm10_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather
#wget https://resources.aertslab.org/cistarget/databases/mus_musculus/mm10/refseq_r80/mc_v10_clust/gene_based/mm10_500bp_up_100bp_down_full_tx_v10_crust.genes_vs_motifs.rankings.feather
#wget https://resources.aertslab.org/cistarget/motif2tf/motifs-v10nr_clust-nr.mgi-m0.001-o0.0.tbl
'''
import loompy as lp
import os
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
import matplotlib.pyplot as plt
import matplotlib
matplotlib.use('WebAgg')
'''
#共表达网络推断（GRN）
#pyscenic grn "scenic/loom_files/Thymus.loom" "scenic/allTFs_mm.txt" -o scenic/adj/Thymus_adj.csv --num_workers 12
'''
import subprocess
import os
from glob import glob
import loompy as lp

# 配置参数
loom_files = glob("loom_files/*loom")  # 获取所有loom文件
tf_list = "allTFs_mm.txt"    # TF列表文件
num_workers = 20             # 并行工作数

for loom_file in loom_files:
    # 从loom文件名提取细胞类型（假设格式为"类型名.loom"）
    cell_type = os.path.splitext(loom_file)[0]
    # 设置输出文件名
    output_file = f"{cell_type}_adj.csv"
    # 构建命令
    cmd = [
        "pyscenic", "grn",
        loom_file,
        tf_list,
        "-o", output_file,
        "--num_workers", str(num_workers)
    ]
    # 打印正在进行的命令
    print(f"Processing {loom_file} -> {output_file}")
    with lp.connect(loom_file) as ds:
        print("基因数:",ds.shape[0])
    subprocess.run(cmd, check=True)
'''

# cisTarget
'''
f_motif_path = "motifs-v10nr_clust-nr.mgi-m0.001-o0.0.tbl"
loom_files = glob("loom_files/*loom")
num_workers = 20

for loom_file in loom_files:
    cell_type = os.path.splitext(loom_file)[0]
    adj = f"{cell_type}_adj.csv"
    output_file = f"{cell_type}_reg.csv"
    cmd = [
        "pyscenic", "ctx", adj,
        "mm10_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather",
        "mm10_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather",
        "--annotations_fname", f_motif_path,
        "--expression_mtx_fname", loom_file,
        "--output", output_file,
        "--mask_dropouts",
        "--num_workers", str(num_workers)
    ]
    print(f"Processing {loom_file}")
    subprocess.run(cmd, check=True)
'''
'''
pyscenic ctx scenic/adj/Thymus_adj.csv \
    "scenic/mm10_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather" "scenic/mm10_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather" \
    --annotations_fname "scenic/motifs-v10nr_clust-nr.mgi-m0.001-o0.0.tbl" \
    --expression_mtx_fname scenic/loom_files/Thymus.loom \
    --output scenic/reg/Thymus_reg.csv \
    --mask_dropouts \
    --num_workers 20
'''

# AUCell
'''pyscenic aucell \
    scenic/loom_files/Fat.loom \
    scenic/reg/Fat_reg.csv \
    --output scenic/aucell_loom/Fat_1.loom \
    --num_workers 20'''

loom_files = glob("loom_files/*loom")
num_workers = 20

for loom_file in loom_files:
    cell_type = os.path.splitext(loom_file)[0]
    reg = f"{cell_type}_reg.csv"
    output = f"{cell_type}_pyscenic.loom"
    cmd = ["pyscenic", "aucell", loom_file, reg, "--output", output, "--num_workers", str(num_workers)]
    print(f"Processing{loom_file}")
    subprocess.run(cmd, check=True)

loom = lp.connect("pyscenic_loom.loom", validate = False)
print(loom.ra.keys())
print(loom.ca.keys())
for attr in loom.ca.keys():
    print(loom.ca[attr][:5])
loom.close()