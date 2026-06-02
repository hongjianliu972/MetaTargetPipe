reinitialize
bg_color white

# ========== 加载文件 ==========
load complex.pdb, complex
select protein, complex and polymer
select ligand, complex and organic

# ========== 蛋白渲染 ==========
hide everything, all
show cartoon, protein
color white, protein  # 白色卡通基底
show surface, protein # 蛋白表面
color lightgray, surface
transparency 0.7      # 表面透明度

# ========== 配体高亮渲染 ==========
show sticks, ligand
show spheres, ligand
color tv_red, ligand
stick_radius 0.22
sphere_scale 0.3

# ========== 结合口袋高亮 ==========
select pocket, (protein within 5 of ligand)
show surface, pocket
color palecyan, pocket
transparency 0.3

# ========== 显示氢键 ==========
dist hbond, ligand, protein, 3.2, 0
color black, hbond
set dash_radius, 0.1
set dash_gap, 0.4

# ========== 清理杂原子 ==========
remove solvent
remove resn HOH CL NA MG ZN

# ========== 视图与渲染参数 ==========
orient
set ray_trace_mode, 1
set antialias, 2
set depth_cue, 0

# ========== 导出超高清水印图 ==========
ray 2400, 1800
png docking_result_advanced.png, dpi=600