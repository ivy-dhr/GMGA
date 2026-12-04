BASE_DIR="/public/home/zxy/blacksoil_work/fastp/bylw/MAGs/KEGG"
PBS_DIR="${BASE_DIR}/eggnog_pbs"
RESULT_DIR="${BASE_DIR}/eggnog_results"
LOG_DIR="${BASE_DIR}/eggnog_logs"

EGGNOG_DATA_DIR="/public/home/zyz/database/egg_mapper"

mkdir -p "$PBS_DIR"
mkdir -p "$RESULT_DIR"
mkdir -p "$LOG_DIR"

for i in $(seq 1 8); do

cat > "${PBS_DIR}/eggnog_${i}.pbs" <<EOF
#!/bin/bash
#PBS -N eggnog_${i}
#PBS -q P512
#PBS -l nodes=1:ppn=32,mem=128gb
#PBS -l walltime=2400:00:00
#PBS -j oe
#PBS -o ${LOG_DIR}/eggnog_${i}.log
#PBS -V

set -euo pipefail

source /public/home/zyz/miniconda3/etc/profile.d/conda.sh
conda activate eggnog-mapper

INPUT_FILE="${BASE_DIR}/merge_${i}.faa"
OUTPUT_DIR="${RESULT_DIR}/part_${i}"
OUTPUT_PREFIX="egg_result_${i}"
EGGNOG_DATA_DIR="${EGGNOG_DATA_DIR}"

mkdir -p "\$OUTPUT_DIR"

echo "========================================"
echo "任务编号：${i}"
echo "运行节点：\$(hostname)"
echo "开始时间：\$(date)"
echo "输入文件：\$INPUT_FILE"
echo "输出目录：\$OUTPUT_DIR"
echo "========================================"

if [[ ! -s "\$INPUT_FILE" ]]; then
    echo "错误：输入文件不存在或为空：\$INPUT_FILE"
    exit 1
fi

if [[ ! -d "\$EGGNOG_DATA_DIR" ]]; then
    echo "错误：eggNOG数据库目录不存在：\$EGGNOG_DATA_DIR"
    exit 1
fi

if ! command -v emapper.py >/dev/null 2>&1; then
    echo "错误：当前环境中找不到 emapper.py"
    echo "请确认提交任务前已经激活 eggNOG-mapper 环境。"
    exit 1
fi

export EGGNOG_DATA_DIR="\$EGGNOG_DATA_DIR"

echo "emapper.py路径：\$(command -v emapper.py)"
echo "检查eggNOG数据库："
ls -lh "\$EGGNOG_DATA_DIR" | head

cd "\$OUTPUT_DIR"

emapper.py \
    -i "\$INPUT_FILE" \
    -o "\$OUTPUT_PREFIX" \
    --cpu 32 \
    --data_dir "\$EGGNOG_DATA_DIR" \
    --dbtype seqdb \
    -m diamond \
    --itype proteins

echo "========================================"
echo "任务 ${i} 分析完成"
echo "结束时间：\$(date)"
echo "输出目录：\$OUTPUT_DIR"
echo "========================================"
EOF

done

echo "已生成8个PBS文件："
ls -lh "${PBS_DIR}"/*.pbs
