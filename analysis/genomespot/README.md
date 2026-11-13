# 参考基因组GenomeSPOT预测

当前结果使用与HADEG相同的16套蛋白运行GenomeSPOT 1.0.1生成，每个参考10项预测。

- raw/：当前原始预测。
- predictions_long.csv：完整结果，包括预测值、误差、单位、novelty和warning。
- predictions_wide.csv：按参考基因组排列的预测矩阵。
- predictions_flags.csv：需要留意的预测标记。
- genomespot_sources.csv、method.json：输入来源与运行参数。

`python run_pipeline.py genomespot`重建汇总。重新预测使用batch_genome_spot.sh，默认读取reference_inputs/genomes/和reference_inputs/hadeg_proteins/，用--models-dir指定模型。

本次运行命令和版本信息保存在runs/20261113_hadeg_proteins/；日志保存在本地；此前结果及对照表保存在本地，不包含在Git发布范围。

这些是参考基因组的模型预测，不是ASV的实测生理特征。
