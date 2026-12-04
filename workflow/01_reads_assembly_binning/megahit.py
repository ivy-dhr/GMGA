# -*- coding: utf-8 -*-
import argparse
import datetime
import os
import glob
import shutil
import subprocess
import shlex
import time
from command import Command
from multiprocessing import Process, Pool


def run_megahit():

    memory = 150 * 1000000000
    cmd = "{} -1 {} -2 {} -o {} -t {} -m {} --min-contig-len 300 --k-min 21 --k-step 10".format(megahit_path,
                                                                                                   fq1_path, fq2_path,
                                                                                                   output_dir + "/result", thread, memory)
    return_code = Command().run_command(cmd, "{}_megahit".format(sample_name), output_dir)
    if return_code == 0:
        print(sample_name + "megahit运行完成")
        # change_contig_name()
        finish = open(output_dir + "/tool.finish", "w")
        finish.close()
        change_contig_name()
    else:
        Command().set_error(sample_name + "_megahit运行失败，请检查日志")


def change_contig_name():
    with open(output_dir + "/result/final.contigs.fa", "r") as input, open(final_contig, "w") as output:
        num = 0
        for line in input:
            if line.startswith(">"):
                num += 1
                contig_id = ">{}_{}\n".format(sample_name, str(num))
                output.write(contig_id)
            else:
                output.write(line)


if __name__ == '__main__':
    print('megahit.py')
    parse = argparse.ArgumentParser(description="参数设置")
    parse.add_argument('-i', '--fq1_path', type=str, required=True, help='fastq1文件')
    parse.add_argument('-I', '--fq2_path', type=str, required=True, help='fastq2文件')
    parse.add_argument('-s', '--sample_name', type=str, required=True, help='输入文件')
    parse.add_argument('-t', '--thread', default="32", type=str, help="线程数")
    parse.add_argument('-o', '--output_dir', type=str, required=True, help='输出结果文件夹')
    args = parse.parse_args()
    fq1_path = args.fq1_path
    fq2_path = args.fq2_path
    sample_name = args.sample_name
    thread = args.thread
    output_dir = args.output_dir
    megahit_path = "/public/home/zyz/app/megahit/megahit"
    final_contig = output_dir + "/{}.contig.fa".format(sample_name)
    if os.path.exists(output_dir + "/tool.finish"):
        print("{}样本的megahit组装已经运行完成, 跳过该模块".format(sample_name))
        # change_contig_name()
    else:
        if os.path.exists(output_dir + "/result"):
            shutil.rmtree(output_dir + "/result")
        run_megahit()
        # change_contig_name()


