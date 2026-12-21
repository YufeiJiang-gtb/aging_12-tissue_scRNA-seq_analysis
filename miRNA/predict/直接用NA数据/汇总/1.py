# targetscan直接改tsv，删除header

##### 处理miranda结果 #####
# 挑出匹配的条目
def find_match_miranda(file_in, file_out):
    with open(file_in, 'r') as f_in, open(file_out, 'w') as f_out:
        current_block = []
        has_hit = False
        for line in f_in:
            current_block.append(line)
            if line.startswith('>'):
                has_hit = True
            if 'Complete' in line:
                if has_hit:
                    f_out.writelines(current_block)
                current_block = []
                has_hit = False
file_in = 'miranda_output_mouse.txt'
file_out = '汇总/miranda_output_small.txt'
find_match_miranda(file_in, file_out)

# 压缩结果
output_lines = []
miranda_result = '汇总/miranda_output_small.txt'
with open(miranda_result, 'r') as file:
    lines = file.readlines()
    for line in lines:
        line = line.strip()
        if line.startswith('>') and not line.startswith('>>'):
            output_lines.append(line[1:]+'\n')
output = '汇总/miranda_output_sort.txt'
with open(output, 'w') as file:
    file.writelines(output_lines)

# rnahybrid
output_lines = []
rnahybrid_result = 'rnahybrid_output_mouse.txt'
with open(rnahybrid_result, 'r') as file:
    lines = file.readlines()
    for line in lines:
        line = line.strip()
        if line.startswith('target:'):
            target = line.split(' ')[1]
        if line.startswith('miRNA :'):
            mirna = line.split(' ')[2]
            output_lines.append(f'{target}\t{mirna}\n')
output = '汇总/rnahybrid_output_sort.txt'
with open(output, 'w') as file:
    file.writelines(output_lines)
