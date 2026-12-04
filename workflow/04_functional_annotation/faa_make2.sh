INPUT_DIR="/public/home/zxy/blacksoil_work/fastp/Refinement/drep95_1218_all/dereplicated_genomes"
OUTPUT_DIR="/public/home/zxy/blacksoil_work/fastp/bylw/MAGs/KEGG/faa"

mkdir -p "$OUTPUT_DIR"

for fa_file in "$INPUT_DIR"/*.fa; do

    base=$(basename "$fa_file" .fa)
    output_faa="${OUTPUT_DIR}/${base}.faa"
    temp_faa="${OUTPUT_DIR}/${base}.faa.tmp"

    if [[ -s "$output_faa" ]]; then
        echo "${base}.faa 已存在，跳过。"
        continue
    fi

    echo "正在运行 Prodigal：${base}"

    rm -f "$temp_faa"

    if /public/home/lcy/miniconda3/bin/prodigal \
        -i "$fa_file" \
        -a "$temp_faa" \
        -o /dev/null \
        -p meta
    then
        mv "$temp_faa" "$output_faa"
        echo "完成：${base}.faa"
    else
        echo "运行失败：${base}" >&2
        rm -f "$temp_faa"
        exit 1
    fi

done
