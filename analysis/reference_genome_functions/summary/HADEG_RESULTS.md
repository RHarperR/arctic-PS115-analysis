# HADEG结果汇总

本报告从已保存的Proteinortho原始同源组及DIAMOND直接命中重新整理，未重新运行序列比对。

判定沿用：marker仅接受同源组证据；其余元素接受同源组或直接比对（identity≥40%、query coverage≥70%、E≤1e-20）。普通基因集要求marker存在且检出率≥50%；Emulsan要求wzb同源组marker存在且wzb、wzc同时检出；alkB/almA按同源组marker判定。

每个基因集元素只按实际命中计一次，替代名称不重复计数。complete表示所定义基因集全部检出。没有预定义基因集的HADEG条目只整理命中，不新增阳性判定。

| category | n_references | n_positive | n_marker_only | threshold |
| --- | --- | --- | --- | --- |
| Naphthalene genes | 16 | 5 | 0 | 0.5 |
| Biphenyl genes | 16 | 7 | 0 | 0.5 |
| Toluene genes | 16 | 7 | 0 | 0.5 |
| chnC | 16 | 1 | 0 | 0.5 |
| Emulsan marker | 16 | 4 | 1 | 1.0 |
| alkB | 16 | 7 | 0 | 0.5 |
| almA | 16 | 9 | 0 | 0.5 |

## 16参考基因组功能矩阵

| genome | Display_label | Naphthalene genes | Biphenyl genes | Toluene genes | chnC | Emulsan marker | alkB | almA |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| RS_GCF_018861065.1 | Paraglaciecola arctica_B (RS_GCF_018861065.1) | 0 | 0 | 0 | 0 | 0 | 0 | 1 |
| RS_GCF_000315075.1 | Paraglaciecola psychrophila (RS_GCF_000315075.1) | 0 | 0 | 0 | 0 | 1 | 0 | 0 |
| RS_GCF_000384415.1 | Cycloclasticus pugetii (RS_GCF_000384415.1) | 1 | 1 | 1 | 0 | 0 | 0 | 0 |
| GB_GCA_002716545.1 | Cycloclasticus sp002700385 (GB_GCA_002716545.1) | 1 | 1 | 1 | 1 | 0 | 0 | 0 |
| GB_GCA_036960605.1 | Oleispira sp036960605 (GB_GCA_036960605.1) | 0 | 0 | 0 | 0 | 0 | 1 | 1 |
| GB_GCA_000967895.1 | Oleispira antarctica (GB_GCA_000967895.1) | 0 | 0 | 0 | 0 | 0 | 1 | 1 |
| RS_GCF_014359565.1 | Immundisolibacter sp014359565 (RS_GCF_014359565.1) | 1 | 1 | 1 | 0 | 0 | 0 | 0 |
| RS_GCF_001697225.1 | Immundisolibacter cernigliae (RS_GCF_001697225.1) | 1 | 1 | 1 | 0 | 0 | 0 | 0 |
| RS_GCF_020667895.1 | PGZG01 sp020667895 (RS_GCF_020667895.1) | 0 | 0 | 0 | 0 | 1 | 1 | 1 |
| RS_GCF_000410875.1 | Halopseudomonas pelagia (RS_GCF_000410875.1) | 0 | 0 | 0 | 0 | 1 | 1 | 1 |
| RS_GCF_002197985.1 | Halopseudomonas aestusnigri (RS_GCF_002197985.1) | 0 | 0 | 0 | 0 | 1 | 1 | 1 |
| RS_GCF_000711245.1 | Polycyclovorans algicola (RS_GCF_000711245.1) | 1 | 1 | 1 | 0 | 0 | 1 | 1 |
| GB_GCA_023252275.1 | UBA11222 sp023252275 (GB_GCA_023252275.1) | 0 | 1 | 1 | 0 | 0 | 0 | 0 |
| GB_GCA_009693835.1 | UBA11222 sp009693835 (GB_GCA_009693835.1) | 0 | 1 | 1 | 0 | 0 | 0 | 0 |
| RS_GCF_013371215.1 | Parasphingorhabdus flavimaris (RS_GCF_013371215.1) | 0 | 0 | 0 | 0 | 0 | 1 | 1 |
| RS_GCF_001586275.1 | Parasphingorhabdus sp001586275 (RS_GCF_001586275.1) | 0 | 0 | 0 | 0 | 0 | 0 | 1 |

全库证据去重后包含1083条genome/gene/locus记录、169种命中基因标签。基因标签可共享位点，记录数不等于独立蛋白数量。

## 文件

- all_gene_evidence.csv：全库逐位点证据，含同源组和直接比对来源。
- all_gene_inventory.csv / all_gene_locus_counts.csv：全库逐基因检出位点数量。
- category_element_evidence.csv：7类中全部marker及基因集元素，包括未检出项。
- category_calls.csv：112项分类决定、完整度、阈值及决定原因。
- reference_function_matrix.csv / category_summary.csv：最终矩阵及类别汇总。
- gene_hits.csv / pathway_summary.csv：完整HADEG同源组注释及其汇总；不包含直接比对补充。
- bph_tod_component_evidence.csv / bph_tod_hydrolase_audit.csv：联苯/甲苯组分核查。

7个联苯/甲苯双阳性参考均具有不同位点的bphD、todF同源组证据；部分其他组分共享位点。逐位点对照及文献解释见../BPH_TOD_AUDIT.md。

功能结果对应16个参考基因组；ASV本身没有基因组测序。
