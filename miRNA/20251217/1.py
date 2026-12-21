import pandas as pd
from scipy import stats
import numpy as np
from itertools import product
from tqdm import tqdm  # 进度条

df_scaled = pd.read_csv('20251217/df_scaled.csv')
deg_tissues_AY = pd.read_csv('20251217/deg_tissues_AY.csv')

def scoring(a,b,c):
    df_scaled1 = df_scaled.copy()
    df_scaled1['score'] = df_scaled1['sign'] * (a*df_scaled1['mfe'] + b*df_scaled1['baseMean'] + c*df_scaled1['combined_value'])
    gene_scores = df_scaled1.groupby('gene').agg({'score':'sum'})
    gene_scores.columns = ['score_sum']
    gene_scores = gene_scores.sort_values(by='score_sum', ascending=False)
    return gene_scores

################################ 以RNA表达量为参考 #########################################
def fisher_test(up_targets, up_gene, down_gene):
    up_targets_set = set(up_targets)
    down_gene_set = set(down_gene)
    up_gene_set = set(up_gene)
    a = len(up_targets_set & up_gene_set)
    b = len(up_targets_set & down_gene_set)
    c = len(up_gene_set) - a
    d = len(down_gene_set) - b
    odd_ratio, p_value = stats.fisher_exact([[a, c], [b, d]], alternative='greater')
    return odd_ratio, p_value, a, b

param_grid = {
                'a': np.arange(0.1, 1.0, 0.1).round(2),  # mfe权重
                'b': np.arange(0.1, 1.0, 0.1).round(2),  # baseMean权重
                'c': np.arange(0.1, 1.0, 0.1).round(2)   # combined_value权重
            }
# 生成所有参数组合
param_combinations = list(product(param_grid['a'], param_grid['b'], param_grid['c']))
# 过滤：权重和为1
param_combinations = [(a, b, c) for a, b, c in param_combinations if abs(a + b + c - 1.0) < 0.01]

def gird_search_tissue(tissue, param_combinations):
    print(tissue)
    down_gene = deg_tissues_AY[(deg_tissues_AY['tissue']==tissue) & (deg_tissues_AY['change_AY']=='down')]['gene']
    up_gene = deg_tissues_AY[(deg_tissues_AY['tissue']==tissue) & (deg_tissues_AY['change_AY']=='up')]['gene']
    result = pd.DataFrame()
    for a, b, c in tqdm(param_combinations, desc="grid_search"):
        gene_scores = scoring(a,b,c)
        up_targets = gene_scores[gene_scores['score_sum']>0].index[:2000]
        down_targets = gene_scores[gene_scores['score_sum']<0].index[-2000:]
        OR_up_targets, p_up_targets, up_right, up_wrong = fisher_test(up_targets, up_gene, down_gene)
        OR_down_targets, p_down_targets, down_right, down_wrong = fisher_test(down_targets, down_gene, up_gene)
        res = {'tissue':tissue, 'params':(a,b,c), 'OR_up_targets':OR_up_targets, 'p_up_targets':p_up_targets,
               'OR_down_targets':OR_down_targets, 'p_down_targets':p_down_targets, 'up_right':up_right, 'up_wrong':up_wrong,
                'down_right':down_right, 'down_wrong':down_wrong}
        res_df = pd.DataFrame([res])
        result = pd.concat([result, res_df])
    return result

results_all_tissues = pd.DataFrame()
for tissue in list(set(deg_tissues_AY['tissue'])):
    res = gird_search_tissue(tissue, param_combinations)
    results_all_tissues = pd.concat([results_all_tissues, res])
results_all_tissues.to_csv('20251217/results_all_tissues_byRNA.csv')

pd.set_option('display.max_columns', None)
pd.reset_option('display')


################# 以网络重要性为参考 ####################################################
# conda activate pyscenic
import subprocess
import os
import loompy as lp
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats
import matplotlib
matplotlib.use('WebAgg')

tissues = ['Lung', 'Muscle', 'Spleen', 'Stomach', 'Testis', 'Thymus']
num_workers = 12             # 并行工作数
for tis in tissues:
    loom_files = [f'20251217/loom_files_tissues_downsampled/{tis}/Aged.loom'] # 先算Young和Aged组的
for loom_file in loom_files: # 暂时取消缩进
        # 从loom文件名提取组别
        group = os.path.splitext(loom_file)[0].split('/')[3]
        targets_list = f"20251217/loom_files_tissues_downsampled/{tis}/{group}_targets.txt"
        # 设置输出文件名
        output_file = f"20251217/loom_files_tissues_downsampled/{tis}/{group}_adj.csv"
        # 构建命令
        cmd = [
            "pyscenic", "grn",
            loom_file,
            targets_list,
            "-o", output_file,
            '--method', 'grnboost2',
            "--num_workers", str(num_workers)
        ]
        # 打印正在进行的命令
        print(f"Processing {loom_file} -> {output_file}")
        with lp.connect(loom_file) as ds:
            print("基因数:",ds.shape[0])
            print('细胞数:', ds.shape[1])
        subprocess.run(cmd, check=True)    

tis = 'Hippocampus'
aged_adj = pd.read_csv(f'20251217/loom_files_tissues_downsampled/{tis}/Aged_adj.csv') 
young_adj = pd.read_csv(f'20251217/loom_files_tissues_downsampled/{tis}/Young_adj.csv') 
# 方法1：使用seaborn的kdeplot
plt.figure(figsize=(10, 6))
sns.kdeplot(data=aged_adj, x='importance', linewidth=2.5, fill=True, alpha=0.3)
plt.title('Importance Values Distribution (KDE)', fontsize=14)
plt.xlabel('Importance Score', fontsize=12)
plt.ylabel('Density', fontsize=12)
plt.grid(True, alpha=0.3)
plt.show()
plt.close()

'scp -r /home/MF21300020/single_cell/aging/miRNA/20251217/loom_files_tissues_downsampled/Fat/ s211505022@114.212.162.237:/home/s211505022/single_cell/aging/miRNA/data/SPORTS/20251217/loom_files_tissues_downsampled'

######################### 以Spearman相关系数为参考的重要性 ##############################
import scanpy as sc
import pandas as pd
from scipy.stats import spearmanr
import numpy as np

# targets 列表
df = pd.read_csv('20251217/df_scaled.csv')
targets = list(set(df['gene']))

def get_mat_targets(tis, groups):
    loom1 = sc.read_loom(f'20251217/loom_files_tissues/{tis}/{groups[0]}.loom')
    loom2 = sc.read_loom(f'20251217/loom_files_tissues/{tis}/{groups[1]}.loom')
    expr_mat1 = loom1.X
    expr_mat2 = loom2.X
    targets1 = [tar for tar in loom1.var.index]
    targets2 = [tar for tar in loom2.var.index]
    return expr_mat1, expr_mat2, targets1, targets2

def corrected_spearman_matrix_simple(expr_matrix):
    """
    使用scipy.spearmanr计算所有基因对的校正斯皮尔曼相关性
    注意：这个版本一次性计算所有对，内存使用较高
    """
    n_samples, n_genes = expr_matrix.shape
    # 1. 计算原始斯皮尔曼相关系数矩阵
    # scipy.spearmanr可以一次性计算整个矩阵的相关性
    raw_cor_matrix, _ = spearmanr(expr_matrix, axis=0)
    # 2. 计算都不表达的概率矩阵
    zero_mask = (expr_matrix.todense() == 0)
    prob_neither_matrix = np.dot(zero_mask.T.astype(float), zero_mask.astype(float)) / n_samples
    
    # 3. 校正
    correction_matrix = 1 - prob_neither_matrix
    corrected_cor_matrix = raw_cor_matrix * correction_matrix
    
    # 确保对角线为1
    np.fill_diagonal(corrected_cor_matrix, 1.0)
    
    return corrected_cor_matrix
    raw_cor_matrix, _ = spearmanr(expr_mat1.todense(), axis=0)
    
