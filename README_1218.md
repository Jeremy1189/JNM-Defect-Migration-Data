# JNM 1218 数据核对

投稿依据为 D:/DYX/JNM_submit/1218/JNM_1214_Contributions.zip 内 files/Supplementary_Data_JNM.zip。data 下保留原绘图脚本、输入和环境统计结果。source_data 三张中文 CSV 与 D:/DYX 根目录同名表逐字节一致。未用旧版分析替换投稿数据。

按 family 和 path_id 关联，947 条中入选 827 条。空位 657，间隙 170。环境比较用 824 条，另有 3 条 Unmapped。间隙形成能参考不统一，不能据此整体排序。

在 data 目录用 Python 和 pandas>=2.2、NumPy、SciPy、Matplotlib 依次运行 environment_analysis.py、environment_correlation_diagnostics.py、audit_inputs.py、contrast.py。最后一个脚本生成 S6。此处保存的是投稿统计表，未重新渲染核对图像。

## 结构与来源
旧档 D:/DYX/JNM_submission_20261207_v5/Upload/Supplementary_Data.zip 中按 profile_file 读取第 4 列，相对最高能量减首尾值与投稿正反向能垒差均小于 1e-12 eV。provenance.csv 记录每条路径的来源和误差。将 v5_endpoint_directory 的 Revision3/inputs/neb_data/ 换为 structures/ 即本地目录。只取首末两张 POSCAR，检查了有限坐标和两端原子计数列表一致性。未独立验证收敛性、原子映射及化学势。

reference_cells 来自旧档 Revision3/inputs/neb_data/V-neb/Energy/chemical_potential/，37 个编号与 parent_manifest.csv 元素计数匹配。仅作为参考晶胞，不能证明与生成路径的母构型坐标完全一致。39 个分类编号中缺 0_0_2、2_3_2。未收录完整计算输出、内部说明或投稿文档。
