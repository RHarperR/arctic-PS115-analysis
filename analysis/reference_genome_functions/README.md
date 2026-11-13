# 参考基因组HADEG分析

分析对象为reference_inputs/reference_genomes.csv中人工核定的16个参考基因组；focal_phylogeny/reference_annotations.csv为26生成的功能结果。14套蛋白来自GTDB r226代表基因组库；GCF_000315075.1和GCA_002716545.1为非代表基因组，使用其原始基因组经Prodigal 2.6.3预测（-m -p single -g 11）。protein_sources.csv记录文件来源及蛋白数量。

23_prepare_reference_proteins.py准备蛋白；24_run_proteinortho.py进行同源组分析；25_summarize_hits.py关联参考蛋白与基因组同源组；26_integrate_reference_functions.py按pathway_gene_sets.csv判定7类功能并生成Fig.4矩阵。

## 同源组

Proteinortho 6.0.33，输入为16套基因组蛋白 + HADEG（627条） + todC1/C2补充参考（2条），参数 identity=40%、coverage=70%、E-value=1e-5、connectivity=0.1。hadeg/保存原始同源组，method.json记录参数与数据库版本。

每个蛋白在输出划分中属于一个同源组；同一组可以包含多个参考蛋白及功能标签。聚类拆分会影响参考标签的覆盖，因此保留直接比对补充通道。

## 判定规则

| 层级 | 通道 | 说明 |
|---|---|---|
| marker | **只用同源组** | 一票否决；Biphenyl/Toluene 用合并的 RHD α 家族（bphA、bphA1、bphAa、bedC1、todC1） |
| 基因集其余基因 | 同源组 **或** 直接比对 | 直接比对为DIAMOND best hit，identity≥40%、query coverage≥70%、E≤1e-20（summary/direct_hits.csv） |

通路存在的条件：marker 检出，且检出基因数/基因集基因数 ≥ 该类别阈值。多数类别为50%，Emulsan为100%（wzb 与 wzc 必须同时检出）。

完整度表示所定义基因集元素的检出比例。complete仅表示该集合全部检出；clustered表示所选位点中在同一序列上编号跨度不超过10的最大位点数量，不是operon判定。

类别不互斥。BphA与TodC1同属ring-hydroxylating dioxygenase，底物谱重叠；部分α/β亚基及下游组分共享位点，同一基因可同时支持两类。下游组分并非全部为同一批蛋白：当前7个双阳性参考均同时具有位于不同locus的bphD与todF同源蛋白，二者均有Proteinortho同源组支持。共享位点见summary/bph_tod_overlap.csv，primary_alpha记录α亚基更接近bphA还是todC1；各组分的全部合格命中见summary/bph_tod_component_evidence.csv，水解酶位点核查见summary/bph_tod_hydrolase_audit.csv。这是两类各自的组分证据，尚不等于实测底物专一性。

## 组分核查

每个基因集元素只按对应基因的实际命中计一次。运行`python analysis/27_audit_bph_tod_components.py`重建组分证据表；该脚本不改变分类。逐参考水解酶对照及功能解释见BPH_TOD_AUDIT.md。

## 补充参考序列

todC1（UniProt A5W4F2）与todC2（A5W4F1）不在HADEG中，单独存于tod_supplement.faa，来源为*P. putida* F1、EMBL J04996；对应基因名见supplementary_reference_genes.csv。UniProt主名为benzene 1,2-dioxygenase亚基，同义词为todC1/todC2。

ASV本身未进行基因组测序，功能解释限于相关参考基因组。

## 全部结果的统一入口

在项目根目录运行`python run_pipeline.py function-summary`，依次重建原始同源组注释、7类功能判定、bph/tod组分核查及全库结果整理。总报告见[summary/HADEG_RESULTS.md](summary/HADEG_RESULTS.md)。全部比对原始输入保留，当前整理不重跑序列比对。`24_run_proteinortho.py`的后续重跑参数已统一为40% identity、70% coverage，并默认加入tod补充蛋白。

Figure 4由`python analysis/30_plot_figure4.py`重建。低于基因集阈值的marker-only条目不着阳性色，包括仅有wzb而缺少wzc的Emulsan条目。

本次实际使用的16套蛋白已随项目放在reference_inputs/hadeg_proteins/，16套基因组放在reference_inputs/genomes/。24默认直接读取项目内蛋白及数据库；23默认校验后准备工作副本，仅显式指定--gtdb-proteins时才需要外部GTDB档案。
