# -*- coding: utf-8 -*-
import shlex
import subprocess
import os
import datetime
import time
import sys


class Command(object):
    def __init__(self):
        super(Command, self).__init__()

    def run_command(self, cmd, name, output_dir):
        print(cmd)
        start_run_time = int(time.time())
        args = shlex.split(cmd)
        process = subprocess.run(args, capture_output=True, text=True)
        # print(process)
        # count = 0
        tmp_file = os.path.join(output_dir, "{}.o".format(name))
        # if os.path.exists(tmp_file):
        #    self.set_error("已经存在相同的任务")
        with open(tmp_file, "w") as f:
            f.write(process.stdout)
            # f.write("%s\t运行开始\n" % datetime.datetime.now())
            # f.flush()
            # last_output = []
            # while True:
            #     line = process.stdout.readline()
            #     if line == b'' and process.poll() is not None:
            #         break
            #     if line:
            #         count += 1
            #         if count < 5000:
            #             f.write(line)
            #         elif count == 5000:
            #             f.write("输出过大，后续省略...\n")
            #             f.flush()
            #             last_output.append(line)
            #         else:
            #             last_output.append(line)
            #             if len(last_output) > 100:
            #                 last_output.pop(0)
            # if len(last_output) > 0:
            #     f.writelines(last_output)
            #     f.flush()
            # end_run_time = int(time.time())
            # use_time = end_run_time - start_run_time
            # process.poll()
            return_code = process.returncode
            # f.write("{}\t运行结束，运行时长:{}s,exitcode:{}\n".format(datetime.datetime.now(), use_time, return_code))
            f.write("{}\t运行结束，exitcode:{}\n".format(datetime.datetime.now(), return_code))
        return return_code

    def set_error(self, info):

        sys.exit(1)


    # 提交任务到PBS集群的函数
    def submit_tasks_to_pbs(self, tasks_batch, mem, ppn):
        #print("run here")
        mission_list = []
        node_list = []
        for task in tasks_batch:
            command = task[0]
            name = task[1]
            work_dir = task[2]
            if os.path.exists(work_dir + "/tool.finish"):
                print("该{}路径下的任务已完成".format(work_dir))
                pass
            else:
                script_name = '{}.pbs'.format(name)
                script_path = os.path.join(work_dir, script_name)
                # print(script_path)
                info_dict = {"name": name,
                             "ppn": ppn,
                             "mem": mem,
                             "command": command}
                with open("/public/home/zyz/script/metag/tmp.pbs", "r") as tmp_pbs, open(script_path, 'w') as file:
                    r_info = tmp_pbs.read().format(**info_dict)
                    file.write(r_info)

                # 提交任务到PBS
                # subprocess.run(['chmod', '+x', script_name])
                mission = subprocess.run(['qsub', script_path], capture_output=True, text=True)
                print(mission)
                info = mission.stdout

                mission_id = info.split(".")[0]
                print(mission_id)
                node = 1
                mission_list.append(mission_id)
                node_list.append(node)
                print("Submitted {} to PBS.".format(name))
        return mission_list, node_list
        # os.remove(script_name)  # 删除临时脚本文件

    def del_all_mission(self, task_id_list):
        for i in task_id_list:
            os.system("qdel {}".format(i))
        sys.exit(1)

    # 检查任务是否完成的函数
    def check_tasks_completed(self, task_id_list):
        completed = True
        for task_id in task_id_list:
            status = subprocess.run(['qstat', '-f', task_id], capture_output=True, text=True)
            if ('exit_status = 0' not in status.stdout) or ("Unknown Job Id" not in status.stdout):  # 如果在检查时间内
            # if 'exit_status = 0' not in status.stdout:
                #print("here")
                #print(type(status.stdout))
                completed = False
            if "exit_status" in status.stdout and 'exit_status = 0' not in status.stdout:  # 代表流程出现非0结束
                self.del_all_mission(task_id_list)
        print(completed)
        return completed
