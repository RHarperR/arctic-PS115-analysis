# 分析方法与当前实现

本文件对应当前01–30号脚本，执行顺序见WORKFLOW.md；可复现范围及缺失上游见REPRODUCIBILITY.md。说明基于代码核对，不能代替从原始数据全流程重跑。

## 数据准备

03从ASV计数、分类、树和metadata构建phyloseq对象；排除Unassigned Domain、Chloroplast和Mitochondria，样本至少800 reads；ASV至少在一个样本达到8 reads、两个样本达到4 reads或三个样本达到3 reads。当前过滤对象含211个样本、18,790个ASV。

沉积物与培养多样性稀释至6000 reads；差异分析使用未稀释计数。共同输入为input/microcosm_counts.tsv（3254 ASV×143瓶未归一化计数）、microcosm_metadata.tsv和microcosm_metadata_schema.tsv。辅助读取函数恢复列类型及因子水平；运行时无需旧DESeq2对象。数据来自原先核定的分析子集，来源见provenance/microcosm_input_provenance.json。

## 沉积物

06从过滤对象及沉积物metadata重新抽样，随机种子999；排除R2014，按站位及深度结构选择代表样本。表层比较24个站位代表，深度比较14个样本、5个站位。08绘制排序，09计算组成并绘图，10汇总候选ASV比例。09依赖保存的hydrocarbon_reference_matches.tsv；该匹配文件的生成过程不在当前代码内。

表层dbRDA分别拟合distance ~ Ecosystem和distance ~ Region；深度模型为distance ~ Depth + Condition(Station)，站内限制置换。各比较使用脚本实际导出的样本清单。

## 培养群落与排序

10准备143瓶的稀释数据；12拟合Shannon、Chao1及单独PCoA轴的模型：

```text
response ~ Oil + Nutrient + Pressure + (1 | Station)
```

模型采用REML；Type III检验采用Satterthwaite自由度。PCoA轴模型与距离层面的dbRDA分别报告。dbRDA为distance ~ Oil + Nutrient + Pressure + Condition(Station)，by="margin"、model="reduced"，站内限制9999次置换，并报告离散度检查。

PCoA使用未加常数、未开平方的weighted UniFrac，不作Lingoes校正；轴百分比以正特征值总和为分母。负特征值诊断保留在_eigenvalues.csv。各表的效应量、P值与BH校正范围以导出列及代码为准。

## CO₂

13读取均值和SE的Excel汇总，按每组n=3从汇总统计重建两侧Welch检验；不是从逐瓶原始CO₂读数拟合。当前排除PS115-04，展示其余4站的12组均值，对8个light/heavy与control比较作BH校正。排除决定及逐瓶测量到汇总表的过程需另行交代，当前代码不能复原这些原始测量。单位为µmol CO₂ g⁻¹湿沉积物 d⁻¹。

## 油响应筛选

16在全部3254个ASV及143瓶上计算：

```text
CLR_i = log2(count_i + 1) - mean_ASVs(log2(count + 1))
CLR ~ Oil + Nutrient + Pressure + (1 | Station)
```

variancePartition::dream不使用观测权重，拟合后未追加eBayes。light/control及heavy/control各自在全部ASV中作BH校正。当前正效应且q<0.05：light 171、heavy 161，并集238。17筛选同一对比中系数>2.5且q<0.05的14个，再以全部油处理瓶平均相对丰度>0.4%筛成11个。

15使用同一未稀释输入，拟合DESeq2：~ Station + Oil + Nutrient + Pressure；Station为固定效应，直接读取固定的provenance/size_factors.csv，按样本名匹配；只重估离散度和系数，不重新计算size factors。17在至少一个油对比中要求log2FoldChange>0且BH P<1e-4，得到56个，再以相同丰度条件筛成10个；与dream候选按完整ASV标识取交集，得到9个。

这些数量是当前数据计算结果，不用于截断名单。17的--check才检验历史数量及节点身份。analysis/lib/export_network_nodes.R由交集、原始计数及taxonomy重建节点统计，不需要旧nodes.csv。

## 网络

18从238 ASV准备计数；19使用项目保存的SparCC函数在Linux进行999次重采样，32核、seed=20261108、iter=20、inner_iter=10、th=0.1。全部28203对进入BH分母，缺失P值不缩小分母。20重新计算9节点的Spearman/Fisher及偏秩相关，并从全SparCC表提取36对；--check-saved可额外比较旧表，但正常运行无需旧pairs_36.csv。

显示规则：Spearman或偏相关系数≥0.35、相关BH q<0.05，同时Fisher OR>1且BH q<0.01；SparCC系数≥0.35且全配对BH q<0.05。偏相关控制营养和压力，未处理站内依赖；Fisher未调整协变量。网络解释为关联，不能确认相互作用。图中的位置、配色和显示名称为预设绘图配置。

## 参考基因组与HADEG

人工核定的16个参考身份存于analysis/reference_inputs/reference_genomes.csv；该文件仅含Reference、Accession和Display_label。reference_annotations.csv由26重建，包含7类功能判定。

22从保存的25序列修剪对齐运行FastTree -nt -gtr；SINA比对、trimAl修剪、参考选取和原始序列提取尚无完整重建入口。FastTree支持度为SH-like局部支持，不是传统bootstrap。

23默认准备已经打包的16套HADEG蛋白；其原始来源为14套GTDB r226代表蛋白及两个非代表基因组的Prodigal预测蛋白。24采用Proteinortho 6.0.33，identity=40%、coverage=70%、E=1e-5、connectivity=0.1，加入HADEG及todC1/C2补充参考。marker仅接受同源组证据；其余元素允许同源组或DIAMOND命中（identity≥40%、query coverage≥70%、E≤1e-20）。当前直接命中表有保存结果，但缺少其独立生成脚本。

普通基因集要求marker存在且检出比例≥50%；Emulsan要求wzb同源组marker及wzb、wzc同时检出；alkB/almA为marker判定。complete仅表示定义的基因集全部检出。联苯/甲苯使用共享RHD α家族marker；7个双阳性参考各有不同位点的bphD及todF同源组证据。clustered为所选位点编号跨度≤10的最大位点数，不是operon确认。

todC1/C2补充参考为UniProt A5W4F2/A5W4F1。25–28可从保存的同源组及直接命中重建全部汇总；30绘图保留颜色和共享位点圆圈，不显示完整度数字。功能对应参考基因组，ASV本身没有基因组测序。

## GenomeSPOT

当前GenomeSPOT结果于2026-11-13使用与HADEG相同的16套蛋白重新预测，软件版本1.0.1，16个任务正常退出，共160项预测。29核验原始预测及对应基因组和蛋白来源并重建汇总，保留error、novelty及warning。相比前次输入，5个基因组有42项预测值变化，11个一致；氧耐受分类、warning及novelty不变。软件依赖、模型及软件信息和运行命令保存在genomespot/runs/20261113_hadeg_proteins/；旧结果和逐项比较保留。后续batch默认使用共同蛋白，通过--models-dir指定模型。

## 固定归一化参数

provenance/size_factors.csv保存既有143个样本的DESeq2 size factors，作为固定输入。DESeq2通过lib/read_fixed_size_factors.R读取，只检查样本唯一性、集合一致、数值有限且为正，不从计数重新估计。15在DESeq拟合后确认这些值未改变。dream与网络使用原始计数，不使用该归一化参数。
