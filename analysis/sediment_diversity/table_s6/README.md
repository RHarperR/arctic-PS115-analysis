# Original sediment：Table S6 重新分析

数据：既有 6,000 reads 稀释结果，空间比较 24 样本，深度比较 14 样本、5 站位。PCoA 基于 weighted UniFrac。各数值使用现有稀释样本，不重新随机抽样。

空间：对每个 alpha 指标及 PCoA 轴拟合 response ~ Ecosystem + Region，以删项 F 检验求各变量相互调整后的效应；partial R² = SS(term | other) / [SS(term | other) + SS(residual)]。PERMANOVA 同时纳入 Ecosystem 和 Region，采用边际置换检验，R² 为边际项平方和除以总平方和。每个 response 内对两个空间变量的 P 值作 BH 校正。

深度：alpha 指标及各轴拟合 response ~ Depth + (1 | Station)，报告 Type III 检验及以 F 和分母自由度计算的效应量。深度比较报告未校正 P 值；整体群落 PERMANOVA 为主要检验，alpha 和 PCoA 轴为补充性分析，跨指标结果解释时注意多重检验。PERMANOVA 使用 Depth + Station，站内限制置换；R² 为 Depth 的平方和除以总平方和。Chao1 和 PCoA2 出现 singular fit，仍予报告并标记，解释时应注意该局限。

| 比较 | 指标 | 变量 | F | R² | P | BH q |
|---|---|---|---:|---:|---:|---:|
| 空间 | Shannon | Ecosystem | 0.3735 | 0.0378 | 0.6933 | 0.6933 |
| 空间 | Shannon | Region | 1.0141 | 0.0965 | 0.3815 | 0.6933 |
| 空间 | Chao1 | Ecosystem | 0.7579 | 0.0739 | 0.4823 | 0.4823 |
| 空间 | Chao1 | Region | 1.5170 | 0.1377 | 0.2448 | 0.4823 |
| 空间 | PCoA1 | Ecosystem | 29.0681 | 0.7537 | 0.00000166 | 0.00000331 |
| 空间 | PCoA1 | Region | 2.3535 | 0.1985 | 0.1221 | 0.1221 |
| 空间 | PCoA2 | Ecosystem | 13.4759 | 0.5865 | 0.000227 | 0.000454 |
| 空间 | PCoA2 | Region | 2.8182 | 0.2288 | 0.0848 | 0.0848 |
| 空间 | PCoA3 | Ecosystem | 0.4759 | 0.0477 | 0.6285 | 0.7347 |
| 空间 | PCoA3 | Region | 0.3133 | 0.0319 | 0.7347 | 0.7347 |
| 空间 | 群落整体 PERMANOVA | Ecosystem | 19.2752 | 0.4289 | 0.0001 | 0.0002 |
| 空间 | 群落整体 PERMANOVA | Region | 2.0265 | 0.0451 | 0.1350 | 0.1350 |
| 深度 | Shannon | Depth | 2.7429 | 0.2406 | 0.1334 | — |
| 深度 | Chao1（singular） | Depth | 2.5409 | 0.1747 | 0.1369 | — |
| 深度 | PCoA1 | Depth | 0.0066 | 0.0008 | 0.9373 | — |
| 深度 | PCoA2（singular） | Depth | 14.3948 | 0.5454 | 0.00256 | — |
| 深度 | PCoA3 | Depth | 0.8379 | 0.0916 | 0.3858 | — |
| 深度 | 群落整体 PERMANOVA | Depth | 1.9214 | 0.0756 | 0.1667 | — |

空间模型存在组合不均衡，例如 shelf 在 north 为零，Ecosystem 与 Region 的相互调整效果应谨慎解释。深度单轴显著与整体 PERMANOVA 不显著回答不同问题；5 站位样本量小，单轴结果应视为探索性。深度 PERMANOVA 实际枚举了 3,455 个非恒等置换（请求 9,999）。重新计算 UniFrac 时 phyloseq 对树结构产生 matrix 警告；该实现得到的 PERMANOVA 统计量与已有保存结果一致，但不能以此证明树结构无问题。
