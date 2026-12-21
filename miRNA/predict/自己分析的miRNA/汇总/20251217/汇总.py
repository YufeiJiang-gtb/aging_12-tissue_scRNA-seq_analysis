###### 汇总所有miRNA-target对的自由能
# 重新写rnahybrid_sorted的代码
# rnahybrid 
output_lines = []
rnahybrid_result = '/home/MF21300020/single_cell/aging/miRNA/predict/自己分析的miRNA/rnahybrid_output_mouse.txt'
with open(rnahybrid_result, 'r') as file:
    lines = file.readlines()
    for line in lines:
        line = line.strip()
        if line.startswith('target:'):
            target = line.split(' ')[1]
        if line.startswith('miRNA :'):
            mirna = line.split(' ')[2]
        if line.startswith('mfe:'):
            mfe = line.split(' ')[1]
            output_lines.append(f'{target}\t{mirna}\t{mfe}\n')
output = '/home/MF21300020/single_cell/aging/miRNA/predict/自己分析的miRNA/汇总/rnahybrid_output_sort.txt'
with open(output, 'w') as file:
    file.writelines(output_lines)