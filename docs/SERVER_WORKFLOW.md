# 服务器脚本与本地结果衔接

以下根据当前项目代码整理，不表示已经登录服务器检查或重新执行任务。所有项目相对路径均以PS115-analysis根目录为起点。

## 当前结构

|工作|入口|运行环境|结果后续处理|
|测序处理|analysis/01_process_reads.sh、02_export_asv_inputs.sh|Linux/Bash，外部测序流程、QIIME2、biom|03过滤ASV；培养差异分析独立读取固定普通表|
|SparCC|analysis/18_prepare_sparcc.R → 19_sparcc_server.R|18可在本地；19使用Linux多核R|20网络统计 → 21网络图及30 Fig.4|
|HADEG|analysis/23_prepare_reference_proteins.py → 24_run_proteinortho.py|Python、Prodigal、Proteinortho/DIAMOND|25–28整理，30绘图|
|GenomeSPOT|analysis/genomespot/batch_genome_spot.sh|Linux/Bash、GenomeSPOT及模型|29汇总保存的原始预测|

脚本只执行当前机器上的计算，没有SSH连接、上传下载、Slurm/PBS提交或远程状态监控。run_pipeline.py也不自动启动服务器计算；其中network读取已保存SparCC结果，function-summary读取已保存HADEG结果。

## 1. 测序处理与导出

01是外部pipeline-denoise.sh的参数封装，不包含完整的QIIME2流程实现。需要将该工具及其依赖放入PATH，或通过--tools-dir指定工具目录。

```bash
bash analysis/01_process_reads.sh \
  --manifest /path/to/manifest.tsv \
  --batch 2018 \
  --out-dir /path/to/denoise_2018 \
  --tools-dir /path/to/pipeline_tools \
  --threads 6
```

代码支持2014、2018、2019三个批次：2014采用forward=105、reverse=165、expected errors=5；2018/2019采用150、150、2。上述数值原样传递给外部工具的-rf/-rr/-ef/-er，具体含义依赖该工具实现。引物参数为515f/806r。当前帮助文本漏列2014，但case分支支持该批次。

```bash
bash analysis/02_export_asv_inputs.sh \
  --table /path/to/table.qza \
  --sequences /path/to/rep-seqs.qza \
  --taxonomy /path/to/taxonomy.qza \
  --tree /path/to/rooted-tree.qza \
  --metadata /path/to/metadata.tsv \
  --out-dir analysis/input
```

02依赖qiime、biom、awk、sed、Python及analysis/lib/format_taxonomy.py，生成01_otu_table_formated.txt、01_taxonomy_formated.tsv、01_tree.nwk、01_seq.fasta、01_metadata.txt。数据文件中的01是固定文件标识，与脚本重编号无关。

01到02之间各批次合并、分类和建树并未在当前封装中完整实现；02直接接受准备好的四个QZA产物。培养差异分析使用固定的microcosm_counts.tsv、microcosm_metadata.tsv及microcosm_metadata_schema.tsv，运行时不加载旧DESeq2对象。

## 2. SparCC：本地准备，Linux服务器重采样

本地先运行：

```bash
Rscript analysis/18_prepare_sparcc.R
```

输入为analysis/input/microcosm_counts.tsv及配套metadata/schema表及analysis/oil_response/dream/中的238个ASV名单和排序表；输出analysis/focal_network/sparcc238_input.csv，143行培养瓶×238列ASV，使用未归一化计数，保持既有丰度排序。

向服务器一个独立工作目录放入三个文件：

```text
sparcc_run/
  sparcc238_input.csv
  sparcc_functions.R       ← analysis/lib/sparcc_functions.R
  19_sparcc_server.R       ← analysis/19_sparcc_server.R
```

在这个目录执行，工作目录不能省略，因为脚本使用相对路径读取文件：

```bash
Rscript 19_sparcc_server.R > run.log 2>&1
```

19的核心实现：

```r
source("sparcc_functions.R")
x <- as.matrix(read.csv("sparcc238_input.csv", row.names=1, check.names=FALSE))
stopifnot(nrow(x)==143, ncol(x)==238)
set.seed(20261108)
bt <- sparccboot(x, R=999, ncpus=32,
                sparcc.params=list(iter=20, inner_iter=10, th=0.1))
```

lib函数内部调用boot::boot，使用parallel="multicore"，分别生成bootstrap与置换分布，因此按Linux多核R环境编写，需boot包。CPU数32、重采样999次、随机种子及SparCC内部参数目前都写死在19中，未提供命令行参数。

输出包括sparcc238_server_boot999.rds、sparcc238_server_pvalues.rds和sparcc238_all_pairs.csv。CSV包含全部28,203对的r、p和q_all_28203。保留缺失P值，并以全部配对数为BH分母。P值计算使用项目lib中的自定义pval.sparccboot实现；它不是简单的置换超过次数比例。原始RDS应与CSV一起保存以供追溯。

将CSV回传到analysis/focal_network/sparcc238_all_pairs.csv，核定后运行：

```bash
python run_pipeline.py network
```

20默认从输入计算，不需要旧pairs_36.csv；可用--check-saved额外比较旧结果。重算存在差异时应核对输入、环境及随机数设置。set.seed并非跨平台、跨并行环境逐字节复现的保证。

## 3. HADEG：直接使用已打包输入

16套基因组、HADEG原蛋白和GenomeSPOT原蛋白已放入analysis/reference_inputs/，无需从服务器旧目录转入，也不必重新下载完整GTDB库。reference_files.csv记录48个文件的来源。

在服务器上的项目根目录运行：

```bash
work="$PWD/server_work/hadeg_run"
python analysis/23_prepare_reference_proteins.py --out-dir "$work/proteins"
python analysis/24_run_proteinortho.py \
  --proteins-dir "$work/proteins" \
  --out-dir "$work/hadeg" \
  --project PS115_16refs_HADEG \
  --cpus 32
```

23默认复制已打包蛋白，不重新预测；只有显式指定--gtdb-proteins才走GTDB/Prodigal重建分支。24默认使用项目内HADEG数据库及tod补充序列，参数identity=40%、coverage=70%、E=1e-5、connectivity=0.1。生成命令及日志保存在输出目录；应使用新输出目录。

也可跳过工作副本准备，24默认直接读取reference_inputs/hadeg_proteins/。运行Proteinortho仍需在服务器环境安装相应软件。DIAMOND补充命中的独立重建脚本仍未补齐；固定结果整理使用summary/direct_hits.csv，不应把重新下载或重新预测的不同蛋白与旧直接命中混用。

核定结果后纳入reference_genome_functions/hadeg/，再执行python run_pipeline.py function-summary。该入口仅运行25–28，不启动比对。

## 4. GenomeSPOT：项目内基因组与配套蛋白

模型按[EXTERNAL_RESOURCES.md](EXTERNAL_RESOURCES.md)从官方项目获取；原始预测汇总不需要模型。批处理默认读取：

```text
analysis/reference_inputs/genomes/<Accession>.fna
analysis/reference_inputs/hadeg_proteins/RS_<Accession>_protein.faa 或 GB_<Accession>_protein.faa
```

当前GenomeSPOT与HADEG共享同一套蛋白，文件名按RS_/GB_前缀自动匹配。--models-dir指定模型目录，--out-dir指定输出目录；默认输出为analysis/genomespot/rerun/，所有路径均相对脚本解析，与启动目录无关。

```bash
bash analysis/genomespot/batch_genome_spot.sh --dry-run
bash analysis/genomespot/batch_genome_spot.sh \
  --models-dir /path/to/GenomeSPOT/models --parallel 8 --resume
```

--parallel 8和--parallel=8均支持，默认顺序执行；脚本检查16个基因组均有配对蛋白。GenomeSPOT的--output按文件前缀传入，输出<Accession>.predictions.tsv；--resume跳过非空预测文件，不校验预测完整性。dry-run不创建输出目录或启动预测，失败任务返回非零状态。

batch是重新预测入口；python run_pipeline.py genomespot调用29，从raw/中的16个预测文件重建汇总。当前结果已于2026-11-13用共同蛋白实际重跑，16/16成功；本次版本、模型及软件信息、命令及日志均保留在runs/20261113_hadeg_proteins/，旧结果保留在previous_input_results/。

## 文件回传位置

|服务器结果|本地项目位置|本地入口|
|---|---|---|
|QIIME2导出的五个固定输入|analysis/input/|03_prepare_asv_data.R|
|sparcc238_all_pairs.csv|analysis/focal_network/|run_pipeline.py network|
|经核定的HADEG同源组、配套直接命中及来源|analysis/reference_genome_functions/hadeg/及summary/|run_pipeline.py function-summary|
|16个<Accession>.predictions.tsv|analysis/genomespot/raw/|run_pipeline.py genomespot|

重画Fig.4使用python analysis/30_plot_figure4.py；更新图表索引用python export_figures.py。项目没有保存统一的服务器地址或账号配置，以上没有执行任何远程传输。
