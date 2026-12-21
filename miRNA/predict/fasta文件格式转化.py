####### get_seq 获取miRNA序列在本地 #############

################ 将fasta转化为targetscan要的txt（并去除了序列为空的） ######################
from Bio import SeqIO
import re

input_fa = '3utr_mouse.fa'
current_id = None
current_seq = []
output_lines = []
for record in SeqIO.parse(input_fa, 'fasta'):
    header = record.description
    gene_id = header[1:].split('"')[0]  # 取第一个字段作为基因ID
    if current_id is None:
        # 第一个记录
        current_id = gene_id
        current_seq.append(str(record.seq))
    elif current_id == gene_id:
        # 同一个基因的另一个转录本
        current_seq.append(str(record.seq))
    else:
        # 新的基因，处理前一个基因
        if current_seq:
            seq_all = 'NNNNNNNNNN'.join(current_seq).upper()
            seq_all = re.sub('[^ATCGU]', 'N', seq_all)
            output_lines.append(f'{current_id}\t10090\t{seq_all}\n')
        
        # 开始新基因
        current_id = gene_id
        current_seq = [str(record.seq)]

# 处理最后一个基因
if current_id is not None and current_seq:
    seq_all = 'NNNNNNNNNN'.join(current_seq).upper()
    seq_all = re.sub('[^ATCGU]', 'N', seq_all)
    output_lines.append(f'{current_id}\t10090\t{seq_all}\n')

output_txt = '3utr_mouse.txt'
with open(output_txt, 'w') as file:
    file.writelines(output_lines)


######################### 将fasta的ID的引号去掉，并去除了序列为空的 ###############################
import re
 
# 读取FASTA文件
fasta_path = '3utr_mouse.fa'
with open(fasta_path, 'r') as file:
    fasta_content = file.read()
 
# 初始化变量
current_id = None
current_seq = []
output_lines = []
 
# 处理FASTA内容
for line in fasta_content.split('\n'):
    line = line.strip()
    if not line:  # 跳过空行
        continue
    if line.startswith('>'):
        # 保存前一个序列（如果有）
        if current_id is not None and current_seq:
            sequence = ''.join(current_seq).replace(' ', '').upper()
            sequence = re.sub('[^ATCGU]', 'N', sequence)
            output_line = f">{current_id}\n{sequence}\n"
            output_lines.append(output_line)
        
        # 开始新序列
        current_id = line[2:].split('"')[0] 
        current_seq = []
    else:
        # 添加序列数据
        current_seq.append(line)
 
# 处理最后一个序列
if current_id is not None and current_seq:
    sequence = ''.join(current_seq).replace(' ', '').upper()
    sequence = re.sub('[^ATCGU]', 'N', sequence)
    output_line = f">{current_id}\n{sequence}\n"  # 替换10090为实际物种ID
    output_lines.append(output_line)
 
# 写入输出文件
output_path = '3utr_mouse_clean.fa'
with open(output_path, 'w') as file:
    file.writelines(output_lines)

###############################去除序列为空的ID###################################
import re
 
def remove_empty_fasta_sequences(input_fasta, output_fasta):
    """
    从FASTA文件中删除序列为空的记录。
    
    参数:
    input_fasta (str): 输入的FASTA文件路径。
    output_fasta (str): 输出的FASTA文件路径（清理后的文件）。
    """
    with open(input_fasta, 'r') as file:
        lines = file.readlines()
    
    cleaned_lines = []
    current_header = None
    current_sequence = []
    for line in lines:
        line = line.strip()
        if not line:  # 跳过空行
            continue
        if line.startswith('>'):
            # 如果之前有序列记录，检查其是否为空
            if current_header is not None:
                sequence = ''.join(current_sequence)
                if len(sequence) > 0:
                    # 如果序列不为空，则保留该记录
                    cleaned_lines.append(current_header)
                    cleaned_lines.extend([seq_line + "\n" for seq_line in current_sequence])
            # 开始新的序列记录
            current_header = line + "\n"
            current_sequence = []
        else:
            # 添加序列行
            current_sequence.append(line)
    # 处理文件末尾的最后一个序列记录
    if current_header is not None:
        sequence = ''.join(current_sequence)
        if len(sequence) > 0:
            cleaned_lines.append(current_header)
            cleaned_lines.extend([seq_line + "\n" for seq_line in current_sequence])
    
    # 将清理后的内容写入输出文件
    with open(output_fasta, 'w') as file:
        file.writelines(cleaned_lines)
 
# 示例用法
# 请将'your_input.fa'和'your_output.fa'替换为实际的文件路径
input_fasta = '3utr_mouse_new.fa'  # 输入的FASTA文件路径
output_fasta = '3utr_mouse_clean.fa' # 输出的FASTA文件路径（清理后的文件）
remove_empty_fasta_sequences(input_fasta, output_fasta)
print(f"清理完成，结果已保存到 {output_fasta}")

##################################将每个3utr序列拆成最长1600##############################
import re

input_fasta = '3utr_mouse_clean.fa'
with open(input_fasta, 'r') as file:
    lines = file.readlines()

current_header = None
current_sequence = []
output_lines = []

for line in lines:
    line = line.strip()
    if not line:  # 跳过空行
        continue
    if line.startswith('>'):
        if current_header is not None:
            sequence = ''.join(current_sequence)
            for i in range(0, len(sequence), 1600):
                if i==0:
                    output_lines.extend([current_header, sequence[i:i+1600]+'\n'])
                else:
                    output_lines.extend([current_header, sequence[i-40:i+1600]+'\n'])
                
        # 开始新的序列记录
        current_header = line + "\n"
        current_sequence = []
    else:
        # 添加序列行
        current_sequence.append(line)

if current_header is not None:
    # 处理文件末尾的最后一个序列记录
    sequence = ''.join(current_sequence)
    for i in  range(0,len(sequence),1600):
        if i==0:
            output_lines.extend([current_header, sequence[i:i+1600]+'\n'])
        else:
            output_lines.extend([current_header, sequence[i-40:i+1600]+'\n'])

output_fasta = '3utr_mouse_short.fa'
with open(output_fasta, 'w') as file:
    file.writelines(output_lines)
        
#################################### 提取targetscan靶基因 ##########################################
targetscan_set = set()

input_path = 'targetscan_output_mouse.txt'
with open(input_path, 'r') as file:
    lines = file.readlines()
    
for line in lines:
    line = line.strip()
    ensembl_id = line.split()[0]
    targetscan_set.add(ensembl_id)

targetscan_set.discard('a_Gene_ID')

##################################### 提取miranda靶基因 ######################################
miranda_set = set()

input_path = 'miranda_output_mouse.txt'
with open(input_path, 'r') as file:
    lines = file.readlines()
    
for line in lines:
    line = line.strip()
    if line.startswith('>>'):
        ensembl_id = line.split()[1]
        miranda_set.add(ensembl_id)
        
################################### 提取RNAhybrid靶基因 ################################
rnahybrid_set = set()

input_path = 'rnahybrid_output_mouse.txt'
with open(input_path, 'r') as file:
    lines = file.readlines()

for line in lines:
     line = line.strip()
     ensembl_id = line.split(':')[0]
     rnahybrid_set.add(ensembl_id) 

#取交集
target_set = targetscan_set.intersection(miranda_set, rnahybrid_set)
target = list(target_set)

################################## 保存 #############################################
import pickle
with open('targetscan_set.pkl', 'wb') as f:
    pickle.dump(targetscan_set, f)
# 若要重新加载此状态
with open('targetscan_set.pkl', 'rb') as f:
    targetscan_set = pickle.load(f)
with open('miranda_set.pkl', 'rb') as f:
    miranda_set = pickle.load(f)
with open('rnahybrid_set.pkl', 'rb') as f:
    rnahybrid_set = pickle.load(f)
    
#python与R互通
import json
# 将列表写入JSON文件
with open('target.json', 'w') as f:
    json.dump(target, f)