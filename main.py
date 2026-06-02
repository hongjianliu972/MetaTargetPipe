#一键启动全自动化管线
import subprocess

print("=== 启动全管线：批量对接数据适配与分子对接模型批次推理模块 ===")
subprocess.run(["python", "diffdock_auto_inference.py"], check=True)

print("=== 分子对接模型推理结果统计分析与靶点筛选模块 ===")
subprocess.run(["python", "script2_stats.py"], check=True)

print("=== 亲和力预测模型推理与肠道微生物关联富集分析模块 ===")
subprocess.run(["python", "script3_modelB.py"], check=True)

print("=== 可视化渲染与结果输出模块 ===")
subprocess.run(["python", "script4_visual.py"], check=True)

print("✅ 全管线运行完成！")