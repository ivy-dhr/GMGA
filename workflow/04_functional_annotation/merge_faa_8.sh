set -euo pipefail

INPUT_DIR="/public/home/zxy/blacksoil_work/fastp/bylw/MAGs/KEGG/faa"
OUTPUT_DIR="/public/home/zxy/blacksoil_work/fastp/bylw/MAGs/KEGG"

GROUP_NUM=8

# 读取并排序所有 faa 文件
mapfile -t faa_files < <(
    find "$INPUT_DIR" -maxdepth 1 -type f -name "*.faa" | sort
)

total=${#faa_files[@]}

if [ "$total" -eq 0 ]; then
    echo "错误：$INPUT_DIR 中没有找到 .faa 文件"
    exit 1
fi

echo "检测到 FAA 文件数量：$total"

# 删除旧的合并结果，防止重复追加
for i in $(seq 1 "$GROUP_NUM"); do
    rm -f "${OUTPUT_DIR}/merge_${i}.faa"
done

# 按轮流分配方式合并到8个文件
for index in "${!faa_files[@]}"; do

    faa_file="${faa_files[$index]}"
    group=$((index % GROUP_NUM + 1))

    cat "$faa_file" >> "${OUTPUT_DIR}/merge_${group}.faa"

done

echo
echo "=============================="
echo "合并完成"
echo "=============================="

sum=0

for i in $(seq 1 "$GROUP_NUM"); do

    # 计算该组包含多少个原始 faa 文件
    count=0

    for index in "${!faa_files[@]}"; do
        group=$((index % GROUP_NUM + 1))

        if [ "$group" -eq "$i" ]; then
            count=$((count + 1))
        fi
    done

    sum=$((sum + count))

    echo "merge_${i}.faa：${count} 个 MAG，文件大小 $(du -h "${OUTPUT_DIR}/merge_${i}.faa" | cut -f1)"
done

echo "------------------------------"
echo "原始 FAA 总数：$total"
echo "八组累计 MAG 数：$sum"
echo "输出目录：$OUTPUT_DIR"
