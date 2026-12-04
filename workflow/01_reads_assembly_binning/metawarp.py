# -*- coding: utf-8 -*-
import argparse
import os

from command import Command


def run_metawarp():
    # 生成软件列表
    binning_flags = " ".join([f"--{tool}" for tool in selected_tools])
    cmd = (
        "/public/home/zyz/miniconda3/bin/conda run -n metawrap-env "
        f"metawrap binning -o {output_dir} -t {thread} -m 50 "
        f"{binning_flags} -a {contig_path} {fq1_path} {fq2_path}"
    )
    print(cmd)
    return_code = Command().run_command(cmd, "{}_metawarp".format(sample_name), output_dir)
    if return_code == 0:
        print(sample_name + "metawarp运行完成")
        finish = open(output_dir + "/tool.finish", "w")
        finish.close()
    else:
        Command().set_error(sample_name + "_metawarp运行失败，请检查日志")



if __name__ == '__main__':
    print('metawarp.py')
    print('使用conda环境/public/home/zyz/miniconda3/bin/conda')
    parse = argparse.ArgumentParser(description="参数设置")
    parse.add_argument('-i', '--fq1_path', type=str, required=True, help='fastq1文件')
    parse.add_argument('-I', '--fq2_path', type=str, required=True, help='fastq2文件')
    parse.add_argument('-c', '--contig_path', type=str, required=True, help='contig文件')
    parse.add_argument('-s', '--sample_name', type=str, required=True, help='样本名称')
    parse.add_argument('-t', '--thread', default="32", type=str, help="线程数")
    parse.add_argument('-o', '--output_dir', type=str, required=True, help='输出结果文件夹')
    parse.add_argument('--tools',nargs='+',choices=['maxbin2', 'metabat2', 'concoct'],
                        default=['maxbin2', 'metabat2', 'concoct'],
                        help='选择binning工具 (可多选: maxbin2, metabat2, concoct)'
                      )
    args = parse.parse_args()
    fq1_path = args.fq1_path
    fq2_path = args.fq2_path
    contig_path = args.contig_path
    sample_name = args.sample_name
    thread = args.thread
    output_dir = args.output_dir
    selected_tools = args.tools

    refinement_dir = os.path.join(output_dir)

    if os.path.exists(output_dir + "/tool.finish"):
        print("{}样本的metawarp组装已经运行完成, 跳过该模块".format(sample_name))
    else:
        run_metawarp()


