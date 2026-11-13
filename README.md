# arctic-PS115-analysis

北极海洋沉积物及原油培养实验的分析代码、结果与论文图表。研究内容包括来源沉积物群落背景，以及原油、营养添加和压力对培养群落的影响。

培养群落模型以Station随机截距控制来源站位；油响应筛选以CLR–dream为主、DESeq2为辅助验证，交集确定9个核心ASV。

## 当前复现范围

当前项目能够从已准备的分析输入和部分服务器中间结果重建下游统计、功能汇总及图表，尚不能从FASTQ和原始实验记录完整一键复现。缺口包括培养分析子集的上游筛选、Fig.2参考匹配、参考序列选取与比对修剪、HADEG直接比对和GenomeSPOT原始预测。详细分类见[复现审计](docs/REPRODUCIBILITY.md)。

当前分析需要的计数、样本信息、分类、树、CO₂汇总和参考匹配表已纳入Git范围；原始FASTQ、大型数据库及计算缓存需另行准备。INPUT_FILES.csv区分外部输入、缓存和可生成文件，check_inputs.py检查当前文件是否齐备。

## 分析全流程

```mermaid
flowchart TD
    A[样本信息与原始数据] --> B[测序质控与ASV数据准备]
    A --> C[采样背景与地球化学]
    B --> D[原始沉积物群落分析]
    B --> E[培养群落多样性与组成]
    A --> F[CO₂生产分析]
    B --> G[未稀释培养计数表]
    G --> H[CLR–dream主筛选]
    G --> I[DESeq2辅助验证]
    H --> J[阈值与丰度筛选：11个候选]
    I --> K[辅助阈值筛选：10个候选]
    J --> L[按完整ASV标识取交集：9个ASV]
    K --> L
    L --> M[9 ASV关联网络]
    L --> N[9 ASV与参考序列系统发育重建]
    N --> O[参考基因组功能注释与潜力解释]
    C --> P[论文图表]
    D --> P
    E --> P
    F --> P
    M --> P
    O --> P
```

## 六个分析模块

|模块|内容|主要输出|
|---|---|---|
|1 数据准备|QIIME2/DADA2、ASV过滤、分类注释、UniFrac基础树与样本信息|ASV表、序列、metadata、分析对象|
|2 沉积物背景|地图、地球化学、表层空间差异和深度差异、群落组成|Fig. 1、Fig. 2、Fig. S1及相关补充表|
|3 培养实验响应|Shannon、Chao1、PCoA轴混合模型、dbRDA及CO₂|Fig. 3、Table S4|
|4 油响应筛选|dream主分析、DESeq2辅助筛选与交集验证|238个dream响应ASV、筛选过程、9 ASV名单|
|5 关联结构|Spearman/Fisher、偏相关/Fisher及SparCC|Fig. 4a、36对统计及网络比较|
|6 系统发育与功能|9 ASV与16参考建树、参考基因组HADEG注释及GenomeSPOT性状预测|Fig. 4b、树、功能矩阵与性状预测表|

## 阅读与执行入口

- [运行指南](WORKFLOW.md)：执行顺序、命令与输出位置。
- [输入与外部资源](docs/EXTERNAL_RESOURCES.md)：项目内已有数据、下载入口及尚缺的资源说明。
- [服务器脚本说明](docs/SERVER_WORKFLOW.md)：服务器计算、输入输出、回传位置和现有复现缺口。
- [脚本清单](SCRIPT_ORDER.csv)：连续01–30号脚本的用途、输入和输出。
- [当前方法与筛选规则](docs/ANALYSIS_METHODS.md)：模型、阈值、校正范围和解释范围。
- [参考基因组HADEG](analysis/reference_genome_functions/README.md)与[GenomeSPOT预测](analysis/genomespot/README.md)。
- [9 ASV结果来源](docs/FOCAL_ASVS.md)：节点身份和结果文件。
- [图表索引](docs/FIGURES.md)：图表来源与生成入口。
- [复现与发布核对](docs/REPRODUCIBILITY.md)：输入、环境与执行范围。

## 数据与运行环境

测序数据包括56个原始沉积物样本和143个培养瓶；实际沉积物多样性子集由过滤及取样规则确定。培养数据来自11个站位，油响应检验覆盖3,254个ASV。多样性分析使用6,000 reads稀释数据；dream和DESeq2使用未稀释计数并分别转换或归一化。

历史记录环境为R 4.1.3、Python 3.11；这些不是锁定的可移植环境。依赖见[R-packages.txt](R-packages.txt)、[requirements.txt](requirements.txt)及已保存的session_info.txt。dream流程还需variancePartition、BiocParallel、edgeR；外部分析需要QIIME2、SINA/SILVA、trimAl、FastTree、Proteinortho/DIAMOND等。具体版本以对应运行记录为准。

16套参考基因组、HADEG与GenomeSPOT共用的16套蛋白以及HADEG数据库已随项目提供。原始FASTQ、部分R缓存、GenomeSPOT模型及IBCAO网格不随项目提供；模型和网格获取方式见docs/EXTERNAL_RESOURCES.md。地图数据见[MAP_DATA.md](MAP_DATA.md)，测序处理参数见[analysis/provenance/](analysis/provenance/)。

## 仓库与使用

项目仓库：[arctic-PS115-analysis](https://github.com/RHarperR/arctic-PS115-analysis)。执行方法见[WORKFLOW.md](WORKFLOW.md)，输入与环境要求见[复现说明](docs/REPRODUCIBILITY.md)。

本仓库描述参考基因组的功能检出与潜力，ASV本身未进行基因组测序；关联网络用于探索共同变化。


## 目录结构

|位置|内容|
|---|---|
|README.md|项目介绍与阅读入口|
|WORKFLOW.md|运行顺序和命令|
|docs/|分析方法、数据要求、ASV身份及图表说明|
|analysis/01–30脚本|各模块分析与绘图入口|
|analysis/lib/|共用分析函数|
|analysis/input/、reference_inputs/|分析输入和参考资料|
|analysis/各结果目录|按分析模块保存统计、筛选结果与必要中间数据|
|figures/|唯一一套正式图表、生成脚本与文件清单|

阅读项目从本文件开始，执行分析使用WORKFLOW.md，方法细节见docs/ANALYSIS_METHODS.md。正式图表从figures/取用。

DESeq2归一化参数固定保存在analysis/provenance/size_factors.csv，运行时直接读取，不重新估计；dream及网络仍使用原始计数。

