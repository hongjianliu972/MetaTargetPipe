import os
import re
import csv
import subprocess
import pandas as pd

# 1. 上游管线文件路径
BEST_PROTEIN_FILE = "./best_target_protein.txt"          # 脚本2输出：最优蛋白名称
MODEL_A_RESULT_ROOT = "./docking_results"                # 模型A结果根目录
PROTEIN_FILE_DIR = "./disease_targets"                         # 原始蛋白文件文件夹
MOLECULE_SOURCE_CSV = "./molecule_source.csv"           # 分子来源注释CSV（第二列为来源）

# 2. 亲和力预测模型配置
RESULT_CSV = "./NMDN_final_results.csv"               # 模型B最终统计结果
PROCESSED_LOG = "./NMDN_processed.log"                # 断点续跑日志
ENRICH_REPORT = "./molecule_source_enrich_report.txt"   # 分子来源富集报告

# 3. 分析参数
TOP_N_ENRICH = 50                                       # 富集分析：取Top50高活性分子

def load_best_protein():
    """读取中游输出的最优蛋白靶点（自动化衔接）"""
    with open(BEST_PROTEIN_FILE, "r", encoding="utf-8") as f:
        return f.read().strip()

def load_processed_files():
    """加载已处理文件，实现断点续跑"""
    if os.path.exists(PROCESSED_LOG):
        with open(PROCESSED_LOG, "r", encoding="utf-8") as f:
            return set(f.read().splitlines())
    return set()

def mark_file_processed(file_path):
    """标记文件为已处理"""
    with open(PROCESSED_LOG, "a", encoding="utf-8") as f:
        f.write(file_path + "\n")

def load_molecule_source():
    """读取分子来源CSV，返回{分子名:来源}字典"""
    source_dict = {}
    df = pd.read_csv(MOLECULE_SOURCE_CSV, encoding="utf-8-sig")
    for idx, row in df.iterrows():
        mol_name = str(row.iloc[0]).strip()  # 第一列：分子名
        source = str(row.iloc[1]).strip()    # 第二列：分子来源
        source_dict[mol_name] = source
    return source_dict

def get_protein_file_path(protein_name):
    """根据蛋白名，自动匹配原始蛋白文件路径"""
    for file in os.listdir(PROTEIN_FILE_DIR):
        if protein_name in file:
            return os.path.abspath(os.path.join(PROTEIN_FILE_DIR, file))
    return None

def extract_info_from_sdf(sdf_path, best_protein):
    """从SDF路径提取：分子名称、rank1置信度分数"""
    # 提取分子名称
    folder_name = os.path.basename(os.path.dirname(sdf_path))
    mol_name = folder_name.replace(f"{best_protein}_batch", "").split("_")[0]
    # 提取置信度分数
    score_match = re.search(r"confidence([-+]?\d+\.?\d*)", os.path.basename(sdf_path))
    confidence = score_match.group(1) if score_match else "unknown"
    return mol_name, confidence

def run_modelB_prediction(lig_path, prot_path):
    """执行模型B推理，抓取两个预测值（实时输出日志）"""
    cmd = [
        "python", "predict.py",
        "--prot", prot_path,
        "--ligs", lig_path
    ]
    pred1 = "预测失败"
    pred2 = "预测失败"

    try:
        process = subprocess.Popen(
            cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            text=True, encoding='utf-8'
        )
        # 实时打印模型输出并抓取结果
        for line in iter(process.stdout.readline, ''):
            print(line, end='')
            line = line.strip()
            # 适配模型B结果行（以数字开头的结果行）
            if line and line[0].isdigit():
                parts = line.split()
                if len(parts) >= 2:
                    pred1 = parts[-2]
                    pred2 = parts[-1]
        process.wait()
    except Exception as e:
        print(f"❌ 预测失败：{lig_path}，错误：{str(e)}")
    return pred1, pred2

def scan_rank1_sdf(best_protein):
    """扫描最优蛋白对应的所有rank1.sdf文件（仅处理最优靶点）"""
    processed = load_processed_files()
    target_folders = [f for f in os.listdir(MODEL_A_RESULT_ROOT) if best_protein in f]
    sdf_list = []

    for folder in target_folders:
        folder_path = os.path.join(MODEL_A_RESULT_ROOT, folder)
        for file in os.listdir(folder_path):
            if file.startswith("rank1_") and file.endswith(".sdf"):
                sdf_path = os.path.abspath(os.path.join(folder_path, file))
                if sdf_path not in processed:
                    sdf_list.append(sdf_path)
    print(f"✅ 扫描完成：最优蛋白{best_protein} 待处理rank1构象：{len(sdf_list)}个")
    return sdf_list

def analyze_molecule_source():
    """分子来源富集分析：按预测值2排序，挖掘Top分子共性来源"""
    df = pd.read_csv(RESULT_CSV, encoding="utf-8-sig")
    # 按模型B预测值2降序排序（核心指标）
    df = df.sort_values(by="模型B预测值2", ascending=False, na_position="last")
    df.to_csv(RESULT_CSV, index=False, encoding="utf-8-sig")

    # 富集分析：取TopN高活性分子
    top_df = df.head(TOP_N_ENRICH)
    source_count = top_df["分子来源"].value_counts().to_dict()

    # 生成富集报告
    with open(ENRICH_REPORT, "w", encoding="utf-8") as f:
        f.write(f"=== 分子来源富集分析报告（Top{TOP_N_ENRICH}高活性分子）===\n")
        f.write(f"最优蛋白靶点：{load_best_protein()}\n\n")
        f.write("优势来源统计（按分子数量排序）：\n")
        for source, count in source_count.items():
            f.write(f"✅ {source}：{count}个分子\n")
        f.write("\n结论：与最优蛋白靶点适配性最强的分子来源为：" + max(source_count, key=source_count.get))
        
    print(f"\n🏆 富集分析完成，优势来源已保存：{ENRICH_REPORT}")
    return source_count

# ===================== 主程序 =====================
def main():
    print("自动化衔接上游管线，读取最优蛋白靶点...")
    # 1. 读取最优蛋白
    best_protein = load_best_protein()
    prot_path = get_protein_file_path(best_protein)
    source_dict = load_molecule_source()

    if not prot_path:
        print("❌ 未找到最优蛋白文件！")
        return
    print(f"🎯 最优蛋白靶点：{best_protein}")

    # 2. 扫描所有rank1构象
    sdf_files = scan_rank1_sdf(best_protein)
    if not sdf_files:
        print("✅ 所有rank1构象已处理完成！")
        analyze_molecule_source()
        return

    # 3. 初始化结果CSV
    file_exists = os.path.exists(RESULT_CSV)
    with open(RESULT_CSV, "a", newline="", encoding="utf-8-sig") as f:
        writer = csv.writer(f)
        # 写入表头（完全匹配你的需求）
        if not file_exists:
            writer.writerow([
                "蛋白名称", "分子名称", "分子来源",
                "rank1置信度分数", "模型B预测值1", "模型B预测值2"
            ])

        # 4. 批量推理
        total = len(sdf_files)
        for idx, sdf_path in enumerate(sdf_files, 1):
            mol_name, confidence = extract_info_from_sdf(sdf_path, best_protein)
            mol_source = source_dict.get(mol_name, "未知来源")

            print(f"\n{'='*100}")
            print(f"🚀 进度：{idx}/{total} | 蛋白：{best_protein} | 分子：{mol_name}")
            print(f"{'='*100}\n")

            # 执行预测
            pred1, pred2 = run_modelB_prediction(sdf_path, prot_path)

            # 写入结果
            writer.writerow([
                best_protein, mol_name, mol_source,
                confidence, pred1, pred2
            ])
            f.flush()
            mark_file_processed(sdf_path)

    print("\n🎉 模型B批量推理完成！")
    # 5. 执行分子来源富集分析（管线核心结论）
    analyze_molecule_source()
    print("\n🏁 整条深度学习自动化管线全流程执行完毕！")

if __name__ == "__main__":
    main()