# 项目内数据与资源获取

## 已随项目提供

本地INPUT_FILES.csv登记的73项关键输入已在项目内。参考基因组不需要重新下载：analysis/reference_inputs/genomes/含16套实际使用的基因组，hadeg_proteins/含目前两种分析共用的16套蛋白；genomespot_proteins/保留前次GenomeSPOT的16套输入供追溯。当前使用的32个序列文件纳入Git；前次GenomeSPOT蛋白保存在本地用于追溯。文件清单和来源见reference_files.csv。

此外，当前共同计数/metadata、固定size factors、群落表/metadata、CO₂汇总、参考匹配、修剪对齐、SparCC结果、HADEG数据库与命中、GenomeSPOT原始预测均已在项目中。输入的上游来源记录不构成运行时对旧项目目录的依赖。

当前分析所需的主要输入已纳入Git范围。原始FASTQ、缓存与外部大型数据库仍需另行准备。

## 数据库和模型如何获取

|资源|何时需要获取|官方入口及操作|
|---|---|---|
|HADEG|当前数据库已随项目提供，不必重下|[作者仓库](https://github.com/jarojasva/HADEG)提供数据库；本分析使用HADEG_protein_database_231119.faa，版本信息见reference_genome_functions/method.json|
|GTDB r226|仅在主动重新准备GTDB蛋白时需要；默认使用已打包的16套蛋白|[官方r226目录](https://data.gtdb.ecogenomic.org/releases/release226/226.0/genomic_files_reps/)下载gtdb_proteins_aa_reps_r226.tar.gz，解压后将bacteria蛋白目录传给23的--gtdb-proteins；默认工作流不需要完整蛋白库|
|GenomeSPOT模型|重新运行性状预测时需要；已有预测的汇总不需要|[官方项目](https://github.com/cultivarium/GenomeSPOT)的models目录配合相应软件环境使用；按下方说明指定路径，并记录实际commit或release|
|IBCAO地图栅格|重画Fig.1a需要|[Version 5.2官方记录](https://catalogue.ceda.ac.uk/uuid/30ad58b60d8c4a4dab6d64a40640540a/)，获取ibcao_v5_2_2026_depth_200m.tiff，通过--bathymetry指定；详见MAP_DATA.md|

GenomeSPOT可按官方README获取软件及模型：

```bash
git clone https://github.com/cultivarium/GenomeSPOT.git /path/to/GenomeSPOT
# 按该仓库README安装匹配的软件依赖，然后运行：
bash analysis/genomespot/batch_genome_spot.sh \
  --models-dir /path/to/GenomeSPOT/models \
  --parallel 8
```

上述命令在PS115-analysis根目录执行。脚本默认读取已打包的基因组和对应蛋白，输出到analysis/genomespot/rerun/。--dry-run只打印16个命令；--resume检查<Accession>.predictions.tsv。本次已用GenomeSPOT 1.0.1重跑，运行依赖、模型及软件信息见analysis/genomespot/runs/20261113_hadeg_proteins/run_manifest.json；旧结果保留供比较。

## 从已有分析输入起步与从FASTQ起步

本项目的常规分析入口以已经提供的ASV表、培养计数及参考输入起步。下载基因组与原始测序数据是两件不同的事：原始FASTQ/manifest及外部pipeline-denoise.sh仅在选择从头处理测序数据时需要，目前未在此项目内提供。该边界不妨碍直接使用项目内数据开展当前下游分析。

输出默认保存在analysis/各模块和figures/；带--out-dir参数的入口可指定项目内工作目录。软件依赖及服务器操作见SERVER_WORKFLOW.md。
