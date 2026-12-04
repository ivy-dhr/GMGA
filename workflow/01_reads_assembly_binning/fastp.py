# -*- coding: utf-8 -*-
import argparse
import os
from command import Command



def run_fastp():
    cmd = "/public/home/zyz/app/fastp -i %s -I %s -o %s -O %s -q %s -l %s -M %s -n %s " \
          "-j %s -h %s -w %s --detect_adapter_for_pe " % (fq1_path, fq2_path, clean_1_fq, clean_2_fq,
                                                          qualified_quality_phred,  # 碱基质量合格值, 默认15表示phred质量> = Q15是合格的。
                                                          length_required,  # 长度过滤参数，比此值短的读取将被丢弃
                                                          cut_mean_quality,  # 在滑动窗口的基础上的平均质量低于切割质量将被切割，默认是20表示Q20
                                                          n_base_limit,  # 如果reads的n碱基数大于该值，那么这个reads就被丢弃了
                                                          json_file,  # json报告
                                                          html_file,  # 网页版报告
                                                          thread)  # 线程
    # sample_name + ".unpaired.fastq")  # 双端unpair序列
    return_code = Command().run_command(cmd, "{}_fastp".format(sample_name), output_dir)
    print(return_code)
    if return_code == 0:
        print(sample_name + "_fastp运行完成")
        finish = open(output_dir + "/tool.finish", "w")
        finish.close()
    else:
        Command().set_error(sample_name + "_fastp运行失败，请检查日志")


if __name__ == '__main__':
    print('fastp.py')

    parse = argparse.ArgumentParser(description="参数设置")
    parse.add_argument('-i', '--fq1_path', type=str, required=True, help='fastq1文件')
    parse.add_argument('-I', '--fq2_path', type=str, required=True, help='fastq2文件')
    parse.add_argument('-s', '--sample_name', type=str, required=True, help='输入文件')
    parse.add_argument('-q', '--qualified_quality_phred', default="15", type=str, help='输出结果文件夹')
    parse.add_argument('-l', '--length_required', default="50", type=str, help='输入文件')
    parse.add_argument('-M', '--cut_mean_quality', default="20", type=str, help='输出结果文件夹')
    parse.add_argument('-n', '--n_base_limit', default="5", type=str, help='最小N碱基数')
    parse.add_argument('-w', '--thread', default="16", type=str, help="线程数")
    parse.add_argument('-o', '--output_dir', type=str, required=True, help='输出结果文件夹')
    args = parse.parse_args()
    fq1_path = args.fq1_path
    fq2_path = args.fq2_path
    sample_name = args.sample_name
    qualified_quality_phred = args.qualified_quality_phred
    length_required = args.length_required
    cut_mean_quality = args.cut_mean_quality
    n_base_limit = args.n_base_limit
    thread = args.thread
    output_dir = args.output_dir
    #输出格式适配binning流程
    clean_1_fq = os.path.join(output_dir, sample_name + "_1.fastq")
    clean_2_fq = os.path.join(output_dir, sample_name + "_2.fastq")
    json_file = os.path.join(output_dir, sample_name + ".json")
    html_file = os.path.join(output_dir, sample_name + ".html")
    if os.path.exists(output_dir + "/tool.finish"):
        print("{}样本fastp分析已经运行完成, 跳过该模块".format(sample_name))
        pass
    else:
        run_fastp()
