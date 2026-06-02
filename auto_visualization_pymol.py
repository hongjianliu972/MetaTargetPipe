import os
import pandas as pd
import subprocess

# 上游文件路径
BEST_PROTEIN_FILE = "./best_target_protein.txt"          # 最优蛋白
MODEL_B_RESULT_CSV = "./modelB_final_results.csv"       # 模型B最终结果
PROTEIN_FILE_DIR = "./proteins"                         # 蛋白文件目录
MODEL_A_RESULT_ROOT = "./modelA_results"                # 模型A构象目录
# 可视化配置
TOP_N_VISUAL = 5                                        # 可视化Top5高活性分子
VISUAL_OUTPUT_DIR = "./pymol_visual_results"            # 渲染图保存目录
PYMOL_SCRIPT_TEMP = "./render_temp.pml"                  # PyMOL临时脚本

def load_top_molecules():
    """读取模型B结果，筛选TopN高预测值分子"""
    df = pd.read_csv(MODEL_B_RESULT_CSV, encoding="utf-8-sig")
    # 按预测值2降序排序，筛选TopN
    df = df.sort_values(by="模型B预测值2", ascending=False, na_position="last")
    top_df = df.head(TOP_N_VISUAL)
    print(f"✅ 筛选Top{TOP_N_VISUAL}高活性分子，开始可视化渲染")
    return top_df.to_dict("records")

def get_best_protein_info():
    """获取最优蛋白名称+文件路径"""
    with open(BEST_PROTEIN_FILE, "r", encoding="utf-8") as f:
        protein_name = f.read().strip()
    # 匹配蛋白文件
    for file in os.listdir(PROTEIN_FILE_DIR):
        if protein_name in file:
            protein_path = os.path.abspath(os.path.join(PROTEIN_FILE_DIR, file))
            return protein_name, protein_path
    return None, None

def find_molecule_sdf(mol_name, protein_name):
    """根据分子名，自动匹配对应的rank1 SDF文件"""
    target_folders = [f for f in os.listdir(MODEL_A_RESULT_ROOT) if protein_name in f]
    for folder in target_folders:
        if mol_name in folder:
            folder_path = os.path.join(MODEL_A_RESULT_ROOT, folder)
            for file in os.listdir(folder_path):
                if file.startswith("rank1_") and file.endswith(".sdf"):
                    return os.path.abspath(os.path.join(folder_path, file))
    return None

def generate_pymol_script(protein_path, mol_sdf_path, save_path, mol_name, pred2):
    """生成PyMOL自动化渲染脚本（无GUI，学术级预设）"""
    pml_commands = f"""
# 自动化渲染脚本 - 论文专用
load {protein_path}, protein
load {mol_sdf_path}, ligand

# 1. 蛋白渲染：卡通天蓝色
hide all
show cartoon, protein
color cyan, protein
cartoon loop, 0.5

# 2. 结合口袋渲染：半透明凸出显示
select pocket, ligand around 5
show surface, pocket
color grey, pocket
set transparency, 0.6, pocket

# 3. 配体渲染：棒状+球体高亮
show sticks, ligand
show spheres, ligand
color magenta, ligand
set stick_radius, 0.15
set sphere_scale, 0.25

# 4. 视图优化
set bg_color, white
set ray_trace_mode, 1
set ray_shadows, 0

# 5. 文本标注
label ligand, "{mol_name}\\npred2:{pred2}"
set label_size, 20
set label_color, black

# 6. 保存高清PNG
png {save_path}, width=1600, height=1200, dpi=300
quit
"""
    with open(PYMOL_SCRIPT_TEMP, "w", encoding="utf-8") as f:
        f.write(pml_commands)

def run_pymol_render():
    """执行PyMOL无GUI渲染"""
    os.makedirs(VISUAL_OUTPUT_DIR, exist_ok=True)
    protein_name, protein_path = get_best_protein_info()
    top_molecules = load_top_molecules()

    if not protein_path:
        print("未找到最优蛋白文件！")
        return

    print(f"开始渲染蛋白：{protein_name}")
    for idx, mol in enumerate(top_molecules, 1):
        mol_name = mol["分子名称"]
        pred2 = mol["模型B预测值2"]
        mol_sdf = find_molecule_sdf(mol_name, protein_name)

        if not mol_sdf:
            print(f"未找到分子{mol_name}的SDF构象")
            continue

        # 渲染图保存路径
        png_name = f"Top{idx}_{protein_name}_{mol_name}_pred{pred2}.png"
        png_path = os.path.join(VISUAL_OUTPUT_DIR, png_name)

        # 生成并执行PyMOL脚本
        generate_pymol_script(protein_path, mol_sdf, png_path, mol_name, pred2)
        cmd = ["pymol", "-c", PYMOL_SCRIPT_TEMP]  # -c：无GUI命令行模式
        subprocess.run(cmd, capture_output=True)
        print(f"渲染完成：{png_name}")

    # 删除临时文件
    if os.path.exists(PYMOL_SCRIPT_TEMP):
        os.remove(PYMOL_SCRIPT_TEMP)
    print(f"\n 全管线完成！所有可视化成果保存至：{VISUAL_OUTPUT_DIR}")

if __name__ == "__main__":
    run_pymol_render()