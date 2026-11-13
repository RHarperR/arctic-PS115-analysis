# 运行指南

所有命令从项目根目录运行。analysis/顶层有连续01–30号主脚本；用途、输入和输出见[SCRIPT_ORDER.csv](SCRIPT_ORDER.csv)。各模块存在独立分支，不需要依次执行所有脚本。

## 数据与执行顺序

|编号|模块|关系与条件|
|---|---|---|
|01–03|数据准备|01测序处理→02导出→03过滤；完整上游测序流程仍需外部工具|
|04–09|采样背景与沉积物|04地图、05地球化学；03→06多样性→07 Fig.S1；08 Fig.2→09组成汇总|
|10–14|培养与CO₂|03→10培养准备→11模型与12排序；13 CO₂为独立输入；14 Fig.3|
|15–17|油响应筛选|固定普通计数与metadata→15 DESeq2、16 dream→17交集→lib/export_network_nodes.R|
|18–21|网络|16/17→18准备SparCC→19服务器计算→20网络统计→21绘图|
|22|系统发育|从保存的25条修剪对齐重建FastTree|
|23–28|HADEG|23蛋白准备→24同源检索→25命中注释→26功能判定→27组分核查→28汇总；需要配套直接命中|
|29|GenomeSPOT|从保存的16个原始预测汇总|
|30|Fig.4|读取网络、树和HADEG结果生成图|

共同培养输入为analysis/input/microcosm_counts.tsv、microcosm_metadata.tsv和microcosm_metadata_schema.tsv，保存3254 ASV×143瓶未归一化计数、样本信息及列类型/因子水平。由lib/read_microcosm_input.R读取，不需要旧的RData对象。固定size factors单独保存在analysis/provenance/size_factors.csv，只由DESeq2读取，不重新估计。

## 常用命令

|模块|命令|调用脚本|
|---|---|---|
|输入校验|`python check_inputs.py --require-all`|检查声明输入是否存在，不检查外部软件|
|沉积物|`python run_pipeline.py sediment`|03、06|
|地图|`python run_pipeline.py map --bathymetry <GeoTIFF>`|04|
|地球化学|`python run_pipeline.py geochemistry`|05|
|培养与CO₂|`python run_pipeline.py microcosm`|10–13|
|差异分析及筛选|`python run_pipeline.py differential`|15–17及节点生成|
|已有统计筛选|`python run_pipeline.py selection`|17及节点生成；R读取普通表，不加载DESeq2|
|网络统计|`python run_pipeline.py network`|20；使用保存的238 ASV SparCC全表|
|建树|`python run_pipeline.py tree`|22；需FastTree|
|HADEG整理|`python run_pipeline.py function-summary`|25–28；不启动序列比对|
|GenomeSPOT汇总|`python run_pipeline.py genomespot`|29；不启动预测|
|绘图及汇总|`python run_pipeline.py figures`|07、08、09、14、21、30及统计表导出|

上述入口可加--dry-run预览命令；用--rscript <路径>指定Rscript。

## 外部工具与复现范围

项目内输入与需下载资源的边界见[EXTERNAL_RESOURCES.md](docs/EXTERNAL_RESOURCES.md)。该说明区分已有输入、特定重算步骤需要的资源和仍未补齐的下载清单。

服务器命令及回传位置见[SERVER_WORKFLOW.md](docs/SERVER_WORKFLOW.md)。01依赖外部pipeline-denoise.sh；02接受准备好的QZA产物。03从完整ASV表、taxonomy、基础树和metadata过滤群落数据，多样性稀释至6000 reads。

18导出143×238未归一化计数；19在Linux进行SparCC重采样。20不依赖旧pairs_36.csv，--check-saved可额外进行旧表比较。17的--check用于核对固定数据集的筛选快照。

共同培养普通表来自已核定分析子集的一次无归一化导出，记录见analysis/provenance/microcosm_input_provenance.json。上游筛选到该子集的规则仍需完整整合，不宣称从FASTQ端到端复现。其他缺口和实际验证见[REPRODUCIBILITY.md](docs/REPRODUCIBILITY.md)。

23默认准备已打包的16套HADEG蛋白，无需完整GTDB库；可选--gtdb-proteins才从外部GTDB档案重建。24默认读取项目内hadeg_proteins/及HADEG数据库，采用40% identity、70% coverage并加入tod补充参考。HADEG直接命中使用保存的direct_hits.csv，其独立生成入口尚未补齐。判定保留marker门槛、普通基因集50%和wzb+wzc。

正式图只保存在figures/。export_tables.py重建统计Markdown表，export_figures.py记录图表来源，export_manifest.py更新项目文件清单。数据文件及原始日志中的数字属于固定标识，与脚本编号独立。
