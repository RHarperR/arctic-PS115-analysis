# Running guide

Run commands from the project root directory. See [SCRIPT_ORDER.csv](SCRIPT_ORDER.csv) for script purposes, inputs and outputs. The modules include independent branches, so not every script needs to be run in sequence.

## Data and execution order

| Scripts | Module | Dependencies and order |
|---|---|---|
| 01–03 | Data preparation | Sequence processing → export → filtering. Upstream processing requires external tools. |
| 04–09, 31 | Sampling context and sediments | 04: map; 05: geochemistry; 03 → 06: diversity → 31: Table S6; 06 → 07: Figure S1; 08: Figure 2 → 09: composition summary. |
| 10–13, 34 | Incubations and CO₂ | 03 → 10: incubation data → 11: models and 12: ordination; 13: CO₂ analysis with a separate input; 34: Figure 3. |
| 15–17 | Oil-responsive ASVs | Incubation counts and metadata → 15: DESeq2 and 16: dream → 17: intersection → network node export. |
| 18–21 | Networks | 16/17 → 18: SparCC input → 19: server computation → 20: network statistics → 21: plots. |
| 22 | Phylogeny | Build a FastTree tree from the saved alignment of 25 sequences. |
| 23–28 | HADEG | 23: protein preparation → 24: orthology analysis → 25: hit annotation → 26: functional classification → 27: component audit → 28: summary. The saved direct-hit table is also required. |
| 29 | GenomeSPOT | Summarize the saved predictions for 16 reference genomes. |
| 30 | Figure 4 | Plot the network, phylogeny and HADEG results. |

