# 固定输入与参考资料

本目录已包含本次分析实际使用的参考序列，无需重新下载基因组或完整GTDB蛋白库：

|目录/文件|内容|
|---|---|
|genomes/|16套参考基因组，<Accession>.fna|
|hadeg_proteins/|HADEG及当前GenomeSPOT共用的16套蛋白，RS_/GB_<Accession>_protein.faa|
|genomespot_proteins/|前次GenomeSPOT输入，保留追溯；不再作为默认输入|
|reference_files.csv|上述48个文件的来源和大小|
|reference_genomes.csv|16个参考身份，仅含Reference、Accession、Display_label|
|HADEG_protein_database_231119.faa|本次HADEG参考数据库；版本见method.json|
|geochemistry/metadata.csv|地球化学及站位数据|

当前HADEG和GenomeSPOT统一使用hadeg_proteins/。genomespot_proteins/保留前次运行输入，不参与默认流程。

23默认将已打包HADEG蛋白复制到工作目录；24可直接使用hadeg_proteins/及本目录数据库。只有明确选择--gtdb-proteins重新准备蛋白时，才需要下载GTDB r226。GenomeSPOT批处理默认使用genomes/和hadeg_proteins/，模型另行获取并指定--models-dir。

数据库、模型及地图栅格的官方获取方式见../../docs/EXTERNAL_RESOURCES.md。功能结果由26生成，不存入参考身份清单。此目录文件可随项目分发，无需附带整个服务器目录。
