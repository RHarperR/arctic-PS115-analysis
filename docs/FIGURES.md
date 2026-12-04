# 图表与生成入口

正式图只保存在figures/。不同格式（PDF、PNG、TIFF）为同一张图的导出文件。

|图|生成脚本|统计与数据|
|---|---|---|
|Fig.1a|analysis/04_plot_figure1a.py|站位metadata、IBCAO|
|Fig.1b|analysis/05_plot_figure1b.py|地球化学metadata|
|Fig.2|analysis/08_plot_figure2.R|analysis/sediment_composition/中的组成数据|
|Fig.3|analysis/34_plot_figure3_11_stations.py|11站位CO₂数据、analysis/microcosm_results/及其中ordination/|
|Fig.4|analysis/30_plot_figure4.py|analysis/focal_network/、analysis/focal_phylogeny/|
|Fig.S1|analysis/07_plot_figure_s1.R|analysis/sediment_diversity/rarefaction_6000_main/|
|网络方法比较|analysis/21_plot_networks.py|analysis/focal_network/|

PCoA采用未校正weighted UniFrac距离，轴百分比以正特征值总和为分母。Fig.3的R²和P值来自控制Station的PERMANOVA边际置换检验。Table_PERMANOVA.md汇总距离检验；Table_beta_axis_models.md汇总PCoA轴模型。

python export_figures.py记录正式图的生成脚本，见figures/FIGURE_SOURCES.csv。
