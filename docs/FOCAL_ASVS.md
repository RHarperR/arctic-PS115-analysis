# 9个核心ASV与结果来源

nodes.csv现在可由lib/export_network_nodes.R从交集、taxonomy及原始计数重建。以下身份对应当前nodes.csv，ASV编号沿用11个候选的rank，不重新连续编号。属名列为节点表分类，图中显示标签可采用参考分类名称；匹配使用完整ASV标识。

|编号|完整ASV标识|节点文件分类|油处理平均相对丰度（%）|
|---|---|---|---:|
|ASV02|`0ed7c2e43f6578d8fdb44defc0d1f286`|Polycyclovorans|3.3660|
|ASV03|`60cfe7a3ea97c51c17aaca4840e5cc8e`|Cycloclasticus|2.8477|
|ASV04|`c197bfccc6da06a321f59bc2c96c7162`|Sphingorhabdus|2.8196|
|ASV06|`f6907f697361593491030f7dc8a198aa`|Oleispira|2.1235|
|ASV07|`b7da66106d452ca12472082fae16e107`|Alcanivorax|2.0083|
|ASV08|`285550e436be9cab73bd739cb66412bd`|uncultured alpha proteobacterium|0.9598|
|ASV09|`569f1f2a81b0cc2863f9b0965b347b97`|Immundisolibacter|0.8963|
|ASV10|`d17fb1649c579bc67de85c71ea8a4a98`|Pseudomonas|0.5871|
|ASV11|`3022aecd3cf0ed1b4e11f5f364b31690`|Paraglaciecola|0.4224|

## 实际文件

- [9节点身份](../analysis/focal_network/nodes.csv)
- [36对统计](../analysis/focal_network/pairs_36.csv)
- [dream全部ASV统计](../analysis/oil_response/dream/dream_all_ASVs.csv)
- [dream较强响应14个](../analysis/oil_response/dream_strong_candidates.csv)
- [dream候选11个（丰度>0.4%）](../analysis/oil_response/dream_candidates.csv)
- [DESeq2辅助候选（BH<1e-4）](../analysis/oil_response/deseq2_auxiliary_BH1e-4.csv)
- [DESeq2辅助候选（再取丰度>0.4%）](../analysis/oil_response/deseq2_auxiliary_BH1e-4_abundant.csv)
- [9 ASV/16参考对齐](../analysis/focal_phylogeny/nine_asv_16refs_sina_gt01.fasta)
- [9 ASV树](../analysis/focal_phylogeny/nine_asv_fasttree.tree)
- [参考基因组注释](../analysis/focal_phylogeny/reference_annotations.csv)

DESeq2辅助阈值与交集过程见[方法定义](ANALYSIS_METHODS.md)。输入与环境要求见[复现说明](REPRODUCIBILITY.md)。
