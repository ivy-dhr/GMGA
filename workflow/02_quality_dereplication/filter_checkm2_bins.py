#!/usr/bin/env python3
import pandas as pd
import os
import shutil
from concurrent.futures import ProcessPoolExecutor, as_completed

# ---------- 全局路径设置 ----------
BASE_DIR = "/public/home/zxy/blacksoil_work/fastp/Refinement"
ID_FILE = os.path.join(BASE_DIR, "checkm_ID.txt")

# ---------- 筛选条件 ----------
COMPLETE_CUTOFF = 50
CONTAM_CUTOFF = 10
MAX_WORKERS = 8  # 并行进程数，可根据CPU调整

# ---------- 功能函数 ----------
def process_sample(sample_id):
    try:
        checkm2_dir = os.path.join(BASE_DIR, sample_id, "checkm2")
        metawrap_dir = os.path.join(BASE_DIR, sample_id, "metawrap_50_10_bins")
        out_dir = os.path.join(BASE_DIR, sample_id, "after_checkm2")

        quality_file = os.path.join(checkm2_dir, "quality_report.tsv")
        if not os.path.exists(quality_file):
            return f"⚠️ {sample_id}: 未找到 {quality_file}"

        # 读取 TSV
        df = pd.read_csv(quality_file, sep="\t")

        # 筛选符合条件的 bin
        df_filtered = df[
            (df["Completeness"] >= COMPLETE_CUTOFF) &
            (df["Contamination"] <= CONTAM_CUTOFF)
        ]

        if df_filtered.empty:
            return f"⚠️ {sample_id}: 无符合条件的bin"

        # 输出目录
        os.makedirs(out_dir, exist_ok=True)

        copied = 0
        for bin_name in df_filtered["Name"]:
            src = os.path.join(metawrap_dir, f"{bin_name}.fa")
            dst = os.path.join(out_dir, f"{bin_name}.fa")
            if os.path.exists(src):
                shutil.copy2(src, dst)
                copied += 1
            else:
                print(f"⚠️ {sample_id}: 未找到 {src}")

        return f"✅ {sample_id}: 已复制 {copied} 个 bin"

    except Exception as e:
        return f"❌ {sample_id}: 发生错误 -> {str(e)}"


# ---------- 主执行 ----------
if __name__ == "__main__":
    # 读取样本ID
    with open(ID_FILE) as f:
        sample_ids = [line.strip() for line in f if line.strip()]

    print(f"🧬 共检测到 {len(sample_ids)} 个样本，将并行处理...")

    results = []
    with ProcessPoolExecutor(max_workers=MAX_WORKERS) as executor:
        future_to_sample = {executor.submit(process_sample, sid): sid for sid in sample_ids}
        for future in as_completed(future_to_sample):
            print(future.result())

    print("✅ 全部样本处理完成！")
