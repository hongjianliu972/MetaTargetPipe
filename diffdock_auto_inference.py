import os
import pandas as pd
import subprocess

# 本地文件夹路径
PROTEIN_DIR = "./disease_targets"          # 疾病蛋白受靶点文件存放文件夹
LIGAND_DIR = "./gut_microbial_metabolites"            # 人体肠道微生物代谢产物小分子配体文件存放文件夹
CSV_OUTPUT_DIR = "./diffdock_batch_docking_csv_input"   # 生成的单批次CSV文件保存路径
RESULT_BASE_DIR = "./docking_results"# 分子对接模型DiffDock推理结果根目录
# 模型参数
MODEL_CONFIG = "default_inference_args.yaml"  # 模型配置文件
LIGANDS_PER_CSV = 100  # 每个CSV文件包含的人体肠道微生物代谢产物小分子配体数量（可自定义）

# 自动创建输出目录
os.makedirs(CSV_OUTPUT_DIR, exist_ok=True)
os.makedirs(RESULT_BASE_DIR, exist_ok=True)

def get_all_files(dir_path):
    """获取文件夹下所有文件的绝对路径"""
    return [os.path.abspath(os.path.join(dir_path, f)) 
            for f in os.listdir(dir_path) 
            if os.path.isfile(os.path.join(dir_path, f))]

def run_DiffDock_inference(csv_path, out_dir):
    """
    调用分子对接模型DiffDock执行推理
    :param csv_path: 生成的单批次CSV文件路径
    :param out_dir: 推理结果输出路径
    """
    # 拼接分子对接模型DiffDock推理指令
    cmd = [
        "python", "-m", "inference",
        "--config", MODEL_CONFIG,
        "--protein_ligand_csv", csv_path,
        "--out_dir", out_dir
    ]
    print(f"\n启动分子对接模型DiffDock推理：{' '.join(cmd)}")
    # 执行命令（实时输出日志）
    subprocess.run(cmd, check=True)
    print(f"推理完成，结果保存至：{out_dir}")

def main():
    # 获取所有疾病靶点蛋白、人体肠道微生物代谢产物小分子配体文件路径
    protein_files = get_all_files(PROTEIN_DIR)
    ligand_files = get_all_files(LIGAND_DIR)
    
    if not protein_files:
        print("蛋白文件夹为空，请检查路径！")
        return
    if not ligand_files:
        print("配体文件夹为空，请检查路径！")
        return

    print(f"加载完成：{len(protein_files)}个蛋白，{len(ligand_files)}个配体")

    # 遍历每个疾病靶点蛋白，批量生成CSV并执行推理
    for protein_idx, protein_path in enumerate(protein_files):
        # 提取蛋白名称（用于命名复合物）
        protein_name = os.path.splitext(os.path.basename(protein_path))[0]
        
        # 将配体分组（每N个配体生成一个CSV）
        for i in range(0, len(ligand_files), LIGANDS_PER_CSV):
            batch_ligands = ligand_files[i:i+LIGANDS_PER_CSV]
            batch_num = i // LIGANDS_PER_CSV + 1
            
            # 复合物名称 = 蛋白名_批次号
            complex_name = f"{protein_name}_batch{batch_num}"
            # CSV文件路径
            csv_filename = f"{complex_name}.csv"
            csv_save_path = os.path.join(CSV_OUTPUT_DIR, csv_filename)
            # 模型输出路径
            result_out_dir = os.path.join(RESULT_BASE_DIR, complex_name)

            # 构建CSV数据（四列：complex_name, protein_path, ligand_path, protein_sequence）
            csv_data = []
            for ligand_path in batch_ligands:
                csv_data.append([
                    complex_name,
                    protein_path,
                    ligand_path,
                    ""  # protein_sequence 默认为空
                ])

            # 生成CSV文件（带表头）
            df = pd.DataFrame(csv_data, columns=[
                "complex_name", "protein_path", "ligand_path", "protein_sequence"
            ])
            df.to_csv(csv_save_path, index=False, encoding="utf-8")
            print(f"\n生成CSV文件：{csv_save_path}")

            # 自动启动分子对接模型DiffDock推理
            run_DiffDock_inference(csv_save_path, result_out_dir)

    print("\n所有蛋白批量推理任务执行完毕！")

if __name__ == "__main__":
    main()