# 共用函数与辅助生成入口

- distance_ordination.R：未校正PCoA及dbRDA置换检验。
- export_alpha_comparison.R：alpha混合模型、效应量及Table S4。
- export_pcoa_axis_lmm.R：PCoA轴混合模型与离散度检查。
- export_network_nodes.R：从oil_response/focal_intersection.csv、microcosm_counts.tsv及metadata和taxonomy重建focal_network/nodes.csv；由run_pipeline.py selection/differential调用，可直接用Rscript运行，不读取旧节点表。
- sparcc_functions.R：服务器SparCC及其重采样/P值实现，由19调用。
- format_taxonomy.py：由02调用的分类表转换。

主分析编号仅用于analysis/顶层30个脚本。辅助文件不另编流水号，避免与模块执行顺序混淆。

- read_fixed_size_factors.R：按样本名读取固定归一化参数，只校验有效性，不计算size factors；由15调用。

- read_microcosm_input.R：读取共同计数、metadata及类型表；恢复样本顺序和因子水平，不加载RData或DESeq2，不归一化。
