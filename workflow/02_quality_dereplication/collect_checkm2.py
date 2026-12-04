# -*- coding: utf-8 -*-
import os
import pandas as pd

# 基础目录
base_dir = "/public/home/zxy/blacksoil_work/fastp"
refine_dir = os.path.join(base_dir, "Refinement")
done_file = os.path.join(base_dir, "refinement_done_1219.txt")

# 输出文件
out_file = os.path.join(base_dir, "checkm2_summary_all.tsv")

# 读取已完成样本列表
samples = []
with open(done_file) as f:
    samples = [line.strip() for line in f if line.strip()]

all_results = []

for sample in samples:
    checkm2_file = os.path.join(refine_dir, sample, "checkm2", "quality_report.tsv")
    if os.path.exists(checkm2_file):
        try:
            df = pd.read_csv(checkm2_file, sep="\t")
            df.insert(0, "Sample", sample)  # 在第一列加上样本名
            all_results.append(df)
            print(f"✅ 已读取 {checkm2_file}")
        except Exception as e:
            print(f"⚠️ 读取 {checkm2_file} 出错: {e}")
    else:
        print(f"❌ 未找到 {checkm2_file}")

# 合并所有结果
if all_results:
    summary_df = pd.concat(all_results, ignore_index=True)
    summary_df.to_csv(out_file, sep="\t", index=False)
    print(f"\n✅ 已保存汇总结果到 {out_file}")
else:
    print("⚠️ 没有找到任何 CheckM2 结果文件")
