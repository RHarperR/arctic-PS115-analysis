# 分析输入

共同培养输入为三个普通文本文件：

- microcosm_counts.tsv：3254个ASV×143个培养瓶的未归一化整数计数，首列ASV。
- microcosm_metadata.tsv：143瓶的样本信息，首列sample，与计数列名对应。
- microcosm_metadata_schema.tsv：metadata列类型及因子水平，保证模型参考水平和样本信息保持一致。

由analysis/lib/read_microcosm_input.R统一读取。当前脚本不再需要旧DESeq2对象；计数来自已经核定的原分析子集，导出来源见../provenance/microcosm_input_provenance.json。该导出不等于从原始ASV表重新实施筛选。

DESeq2归一化固定读取../provenance/size_factors.csv，不重新计算。dream和网络直接使用未归一化计数。

当前分析所需输入已纳入Git范围，具体见INPUT_FILES.csv。实验metadata及已准备的原始群落ASV表不由这三表替代。
