# -*- coding: utf-8 -*-
# mengyb #
# 宏基因binning分析流程

# 2025.07更新
# 组装结果直接适配metawarp格式
# metawarp 新增 maxbin2 metabat2 concoct 算法并行计算
# 对封箱结果缺失样本进行自动处理
# checkm2软件修复 ##额外拟写手动修复教程
# 适配gtdb226数据库
# 物种进化算法更新

import argparse
import json
import os
from datetime import datetime
import time
import sys
from command import Command

#----------通用

# 读取文件夹
def check_dir():
    with open(sample_file, "r") as f:
        sample_dict = {}
        for line in f:
            sample = line.strip().split("\t")[0]
            info = line.strip().split("\t")[1]
            sample_dict[sample] = info
    return sample_dict


def make_dir(dir_path):
    if os.path.exists(dir_path):
        pass
    else:
        os.mkdir(dir_path)
    return dir_path


#----------分析

# fastp质控
def set_fastp():
    mission_list = []
    for sample in samples:
        path = samples[sample]
        fq1 = path.strip().split(";")[0]
        fq2 = path.strip().split(";")[1]
        sample_dir = make_dir(fastp_result_dir + "/" + sample)
        cmd = "python {}/fastp.py -i {} -I {} -s {} -o {}".format(script_dir, fq1, fq2, sample, sample_dir)
        mission_list.append((cmd, sample, sample_dir))
    return mission_list

# megahit组装
def set_megahit():
    mission_list = []
    for sample in samples:
        fq1 = os.path.join(fastp_result_dir, sample, "{}_1.fastq".format(sample))
        fq2 = os.path.join(fastp_result_dir, sample, "{}_2.fastq".format(sample))
        sample_dir = make_dir(assem_result_dir + "/" + sample)
        cmd = "python {}/megahit.py -i {} -I {} -s {} -o {}".format(script_dir, fq1, fq2, sample, sample_dir)
        mission_list.append((cmd, sample, sample_dir))
    return mission_list

# metawarp封箱
def set_metawarp():
    mission_list = []
    for sample in samples:
        #f1 = os.path.join(fastp_result_dir, sample, "{}.clean.1.fastq".format(sample))
        #f2 = os.path.join(fastp_result_dir, sample, "{}.clean.2.fastq".format(sample))
        fq1 = os.path.join(fastp_result_dir, sample, "{}_1.fastq".format(sample))
        fq2 = os.path.join(fastp_result_dir, sample, "{}_2.fastq".format(sample))
        contig = os.path.join(assem_result_dir,sample,"{}.contig.fa".format(sample))
        sample_dir = make_dir(binning_result_dir + "/" + sample)
        #cmd = "cp {} {} && cp {} {} && /public/home/zyz/miniconda3/envs/python3/bin/python {}/metawarp.py -i {} -I {} -c {} -s {} -o {} --tools {}".format(f1,fq1,f2,fq2,script_dir, fq1, fq2, contig,sample, sample_dir,metawarp_tool)
        cmd = "/public/home/zyz/miniconda3/envs/python3/bin/python {}/metawarp.py -i {} -I {} -c {} -s {} -o {} --tools {}".format(script_dir, fq1, fq2, contig,sample, sample_dir,metawarp_tool)
        mission_list.append((cmd, sample, sample_dir))
    return mission_list

def set_refinement():
    mission_list = []
    for sample in samples:
        sample_dir = make_dir(refine_result_dir + "/" + sample)
        cmd = "/public/home/zyz/miniconda3/envs/python3/bin/python {}/refinement.py -b {} -o {} -s {} --tools {}".format(script_dir,binning_result_dir,sample_dir,sample,metawarp_tool)
        mission_list.append((cmd, sample, sample_dir))
    return mission_list

def set_checkm2():
    mission_list = []
    for sample in samples:
        sample_dir1 = make_dir(refine_result_dir + "/" + sample)
        sample_dir = make_dir(refine_result_dir + "/" + sample  + "/checkm2")
        sample_dir2 = make_dir(refine_result_dir + "/" + sample  + "/checkm2tmp")
        cmd = 'export CHECKM2DB="/public/home/zyz/database/checkm2/CheckM2_database/uniref100.KO.1.dmnd" && conda run -n checkm2 /public/home/zyz/app/checkm2/checkm2/bin/checkm2 predict --threads 16 --input {}/metawrap_50_10_bins -x fa --output-directory {}'.format(sample_dir1,sample_dir)
        mission_list.append((cmd, sample, sample_dir2))
    return mission_list

def set_fliter():
    mission_list = []
    sample_dir = make_dir(os.path.join(output_dir, "Highbins"))
    cmd = "sh {}/filter.sh {} {}".format(script_dir,refine_result_dir,sample_dir)
    mission_list.append((cmd, "Fliter", sample_dir))
    return mission_list
#----------主控----------

if __name__ == '__main__':
    print('开始宏基因组分析工作流程')
    parse = argparse.ArgumentParser(description="参数设置")
    parse.add_argument('-a', '--argument_file', type=str, required=True, help='输入配置文件')
    args = parse.parse_args()
    argument_file = args.argument_file
    script_dir = sys.path[0]

    #整合自选分析向参数
    with open(argument_file, 'r') as f:
        argument = json.load(f)
    sample_file = argument["Sampleinfo"]
    output_dir = argument["Output"]
    metawarp_tool = argument["Metawarp_Tools"]

    samples = check_dir()

    fastp_result_dir = make_dir(os.path.join(output_dir, "Fastp"))
    assem_result_dir = make_dir(os.path.join(output_dir, "Assemb"))
    binning_result_dir = make_dir(os.path.join(output_dir,"Binning"))
    refine_result_dir = make_dir(os.path.join(output_dir,"Refinement"))



    
    # 设置绑定任务
    all_tasks = {}
    
    # 原始数据过滤
    if "Fastp" in argument["Analyze"]:
        fastp_mission_list = set_fastp()
        all_tasks["Fastp"] = (fastp_mission_list, "10gb", "16")

    # 序列组装
    if "Assemb" in argument["Analyze"]:
        megahit_mission_list = set_megahit()
        all_tasks["Assemb"] = (megahit_mission_list, "35gb", "32")

    # 序列分箱
    if "Binning" in argument["Analyze"]:
        metawarp_mission_list = set_metawarp()
        all_tasks["Binning"] = (metawarp_mission_list, "50gb", "32")

    if "Refinement" in argument["Analyze"]:
        refinement_mission_list = set_refinement()
        all_tasks["Refinement"] = (refinement_mission_list, "50gb", "32")

    if "Checkm2" in argument["Analyze"]:
        checkm2_mission_list = set_checkm2()
        all_tasks["Checkm2"] = (checkm2_mission_list, "50gb", "32")

    if "Fliter" in argument["Analyze"]:
        fliter_mission_list = set_fliter()
        all_tasks["Fliter"] = (fliter_mission_list, "50gb", "32")

    filtered_tasks = all_tasks
    print("已选取 {} 进行分析".format(filtered_tasks.keys()))



    # 投递主逻辑

    # for task_name in filtered_tasks:
    #     batch_tasks = filtered_tasks[task_name][0]
    #     mem = filtered_tasks[task_name][1]
    #     ppn = filtered_tasks[task_name][2]
    #     id_list, node_list = Command().submit_tasks_to_pbs(batch_tasks, mem, ppn)
    #     print(" {} 正在运行".format(task_name))
    #     while not Command().check_tasks_completed(id_list):
    #         #print(datetime.now())
    #         print(f"{datetime.now()} 任务仍在运行，ID 列表: {id_list}")
    #         time.sleep(100)
    # print("任务完成")

    for task_name in filtered_tasks:
        batch_tasks = filtered_tasks[task_name][0]
        mem = filtered_tasks[task_name][1]
        ppn = filtered_tasks[task_name][2]
        id_list, node_list = Command().submit_tasks_to_pbs(batch_tasks, mem, ppn)
        while True:
            try:
                if Command().check_tasks_completed(id_list):
                    print(f"{task_name} 任务完成")
                    break
                else:
                    print(f"{datetime.now()} 任务仍在运行，ID 列表: {id_list}")
            except Exception as e:
                print(f"{datetime.now()} 查询任务状态时出错: {e}")
            time.sleep(100)

    # for task_name in filtered_tasks:
    #    batch_tasks = filtered_tasks[task_name][0]
    #    mem = filtered_tasks[task_name][1]
    #    ppn = filtered_tasks[task_name][2]
    #    id_list, node_list = Command().submit_tasks_to_pbs(batch_tasks, mem, ppn)
    #    print(f"{task_name} 正在运行")
    #    while not check_tasks_completed_by_qstat(id_list):
    #        print(f"{datetime.now()} 任务仍在运行，ID 列表: {id_list}")
    #        time.sleep(100)
    #    print(f"{task_name} 任务完成")
