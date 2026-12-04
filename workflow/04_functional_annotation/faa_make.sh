#!/bin/bash

INPUT_DIR="//public/home/zxy/blacksoil_work/fastp/Refinement/drep95_1218_all/dereplicated_genomes"
OUTPUT_DIR="/public/home/zxy/blacksoil_work/fastp/bylw/MAGs/KEGG/faa"

mkdir -p "$OUTPUT_DIR"

for fa_file in "$INPUT_DIR"/*.fa; do

    base=$(basename "$fa_file" .fa)
    output_faa="${OUTPUT_DIR}/${base}.faa"

    if [[ -s "$output_faa" ]]; then
        echo "${base}.faa 已存在，跳过。"
    else
        echo "正在运行 Prodigal：${base}"

        prodigal \
            -i "$fa_file" \
            -a "$output_faa" \
            -o /dev/null \
            -p meta
    fi

done