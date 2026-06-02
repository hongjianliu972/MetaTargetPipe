import os
import re
import pandas as pd
import scipy.stats as stats
from pathlib import Path

# 上游diffdock对接模型结果根目录（与脚本diffdock_auto_inference.py的RESULT_BASE_DIR一致）
DIFFDOCK_RESULT_ROOT = "./docking_results"
# 输出文件路径
CONTINGENCY_TABLE_CSV = "./protein_confidence_contingency_table.csv"  # RC列联表
STAT_TEST_REPORT = "./statistical_test_report.txt"                   # 卡方检验报告
BEST_PROTEIN_OUTPUT = "./best_target_protein.txt"                    # 最优蛋白（下游输入）
# 置信度分级阈值
HIGH_THRESHOLD = 0.0        # 高置信度 ≥ 0
MID_LOW_THRESHOLD = -1.5    # 中：-1.5~0；低：< -1.5

def extract_confidence_from_filename(filename):
    """
    从SDF文件名中提取置信度分数
    示例：rank1_confidence0.51.sdf → 0.51；rank9_confidence-0.29.sdf → -0.29
    """
    pattern = r"confidence([-+]?\d+\.?\d*)\.sdf"
    match = re.search(pattern, filename)
    if match:
        return float(match.group(1))
    return None

def classify_confidence(score):
    """置信度三级分类"""
    if score >= HIGH_THRESHOLD:
        return "高置信度"
    elif score >= MID_LOW_THRESHOLD:
        return "中等置信度"
    else:
        return "低置信度"

def extract_protein_name_from_path(folder_path):
    """从结果路径中提取蛋白名称（适配脚本1的命名规则：蛋白名_batchX）"""
    folder_name = os.path.basename(folder_path)
    protein_name = folder_name.split("_batch")[0]
    return protein_name

def scan_all_sdf_files(root_dir):
    """递归扫描所有rank*.sdf文件，提取蛋白+置信度数据"""
    data = []
    # 遍历所有复合物文件夹
    for complex_folder in Path(root_dir).rglob("*"):
        if not complex_folder.is_dir():
            continue
        # 提取当前蛋白名
        protein_name = extract_protein_name_from_path(complex_folder)
        # 遍历文件夹内所有SDF文件
        for sdf_file in complex_folder.glob("rank*.sdf"):
            score = extract_confidence_from_filename(sdf_file.name)
            if score is not None:
                data.append({
                    "protein": protein_name,
                    "confidence_score": score,
                    "level": classify_confidence(score)
                })
    return pd.DataFrame(data)

def build_contingency_table(df):
    """构建RC列联表（蛋白 × 置信度等级），添加行列合计"""
    # 核心统计：蛋白分组，各等级数量
    contingency = pd.crosstab(df["protein"], df["level"], margins=False)
    # 保证列顺序：高、中、低
    contingency = contingency.reindex(columns=["高置信度", "中等置信度", "低置信度"], fill_value=0)
    
    # 添加行合计（每行总和）
    contingency["行统计(总构象数)"] = contingency.sum(axis=1)
    # 添加列合计（最后一行总和）
    contingency.loc["列统计(总数量)"] = contingency.sum(axis=0)
    
    return contingency

def chi_square_test(contingency_df):
    """执行R×C列联表卡方独立性检验（剔除合计行/列）"""
    # 纯数据部分（去掉行列合计）
    data = contingency_df.iloc[:-1, :-3].values  # 仅保留蛋白×3等级数据
    chi2, p_value, dof, expected = stats.chi2_contingency(data)
    return chi2, p_value, dof, expected

def select_best_protein(contingency_df):
    """筛选高置信度构象最多的最优蛋白"""
    pure_data = contingency_df.iloc[:-1, :-1]  # 剔除合计行/列
    best_protein = pure_data["高置信度"].idxmax()
    best_count = pure_data.loc[best_protein, "高置信度"]
    return best_protein, best_count

def main():
    print("开始扫描模型A上游推理结果...")
    # 1. 扫描并解析所有SDF文件
    df = scan_all_sdf_files(DIFFDOCK_RESULT_ROOT)
    if df.empty:
        print("未找到任何SDF结果文件，请检查路径！")
        return
    print(f"解析完成：共{len(df)}个构象，{df['protein'].nunique()}个蛋白靶点")

    # 2. 构建RC列联表
    contingency_df = build_contingency_table(df)
    contingency_df.to_csv(CONTINGENCY_TABLE_CSV, encoding="utf-8-sig")
    print(f"RC列联表已保存：{CONTINGENCY_TABLE_CSV}")

    # 3. 卡方独立性检验
    chi2, p_value, dof, _ = chi_square_test(contingency_df)
    with open(STAT_TEST_REPORT, "w", encoding="utf-8") as f:
        f.write("=== 模型A构象置信度分布 卡方独立性检验报告 ===\n")
        f.write(f"检验类型：R×C列联表卡方独立性检验\n")
        f.write(f"卡方统计量：{chi2:.4f}\n")
        f.write(f"自由度：{dof}\n")
        f.write(f"p值：{p_value:.4e}\n")
        f.write(f"显著性判断：{'存在显著差异（p<0.05）' if p_value < 0.05 else '无显著差异（p≥0.05）'}\n")
    print(f"统计检验报告已保存：{STAT_TEST_REPORT}")

    # 4. 筛选最优蛋白靶点
    best_protein, best_count = select_best_protein(contingency_df)
    with open(BEST_PROTEIN_OUTPUT, "w", encoding="utf-8") as f:
        f.write(best_protein)
    print(f"最优蛋白靶点：{best_protein}（高置信度构象：{best_count}个）")
    print(f"最优靶点已保存至下游输入文件：{BEST_PROTEIN_OUTPUT}")

    print("\n模型A统计分析模块全流程执行完毕！")

if __name__ == "__main__":
    main()