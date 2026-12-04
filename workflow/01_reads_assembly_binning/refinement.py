# -*- coding: utf-8 -*-
import argparse
import os

from command import Command


def run_refinement():
    param_letters = ['-A', '-B', '-C']
    tool_params = []
    for i, tool in enumerate(selected_tools):
        if tool == 'metabat2':
            dir_path = metabat2_dir
        elif tool == 'concoct':
            dir_path = concoct_dir
        elif tool == 'maxbin2':
            dir_path = maxbin2_dir

        if i < len(param_letters):  # 确保不超过参数字母数量
            tool_params.append(f"{param_letters[i]} {dir_path}")
        else:
            print(f"参数输入错误")

    # 构建完整命令
    cmd = (
        "/public/home/zyz/miniconda3/bin/conda run -n metawrap-env "
        f"metawrap bin_refinement -o {output_dir} -t {thread} -c 50 "
        f"{' '.join(tool_params)}"
    )
    # 生成软件列表
    #cmd = (
    #    "/public/home/zyz/miniconda3/bin/conda run -n metawarp-env "
    #    f"metawrap bin_refinement -o {output_dir} -t {thread} -c 50 "
    #)
    print(cmd)
    return_code = Command().run_command(cmd, "{}_refinement".format(sample_name), output_dir)
    if return_code == 0:
        print(sample_name + "refinement运行完成")
        finish = open(output_dir + "/tool.finish", "w")
        finish.close()
    else:
        Command().set_error(sample_name + "_refinement运行失败，请检查日志")



if __name__ == '__main__':
    print('refinement.py')
    print('使用conda环境/public/home/zyz/miniconda3/bin/conda')
    parse = argparse.ArgumentParser(description="参数设置")
    parse.add_argument('-b', '--binning_dir', type=str, required=True, help='binning结果文件夹')
    parse.add_argument('-o', '--output_dir', type=str, required=True, help='输出文件夹')
    parse.add_argument('-t', '--thread', default="16", type=str, help="线程数")
    parse.add_argument('-s', '--sample_name', type=str, required=True, help='样本名称')
    parse.add_argument('--tools',nargs='+',choices=[ 'metabat2', 'concoct','maxbin2'],
                        default=['metabat2', 'concoct','maxbin2'],
                        help='选择binning工具 (可多选:  metabat2, concoct,maxbin2)'
                      )
    args = parse.parse_args()

    binning_dir = args.binning_dir
    sample_name = args.sample_name
    thread = args.thread
    output_dir = args.output_dir
    selected_tools = args.tools

    metabat2_dir = os.path.join(binning_dir,sample_name,"metabat2_bins")
    concoct_dir = os.path.join(binning_dir,sample_name,"concoct_bins")
    maxbin2_dir = os.path.join(binning_dir, sample_name,"maxbin2_bins")


    if os.path.exists(output_dir + "/tool.finish"):
        print("{}样本的refinement已经运行完成, 跳过该模块".format(sample_name))
    else:
        run_refinement()


