# Fig. 1a 地图数据下载

地图栅格通过以下官方数据入口下载，并使用--bathymetry指定本地文件。

- 数据集：International Bathymetric Chart of the Arctic Ocean (IBCAO), Version 5.2（2026）。
- 官方数据记录及下载入口：https://catalogue.ceda.ac.uk/uuid/30ad58b60d8c4a4dab6d64a40640540a/
- GEBCO 项目页：https://www.gebco.net/data-products/gridded-bathymetry-data/arctic-ocean
- 本分析采用 200 m depth GeoTIFF：`ibcao_v5_2_2026_depth_200m.tiff`。
- 投影：EPSG:3996；高程单位 m。

下载并解压后，可放在任意本地目录：

```bash
python analysis/04_plot_figure1a.py --bathymetry /path/to/ibcao_v5_2_2026_depth_200m.tiff
```

输出为 figures/fig1_a.png、fig1_a.pdf。采样站 metadata.csv 已收录于analysis/reference_inputs/geochemistry/metadata.csv。
