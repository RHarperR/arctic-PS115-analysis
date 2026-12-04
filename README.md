# Arctic PS115 analysis

Analysis of Arctic marine sediments and crude-oil incubation experiments.

## Analysis workflow

```mermaid
flowchart TD
    A[Sample information and input data] --> B[Sequence processing and ASV data preparation]
    A --> C[Sampling context and geochemistry]
    B --> D[Original sediment communities]
    B --> E[Incubation community diversity and composition]
    A --> F[CO₂ production analysis]
    B --> G[Unrarefied incubation counts]
    G --> H[CLR-dream screening]
    G --> I[DESeq2 supporting analysis]
    H --> J[Effect and abundance filters: 11 candidates]
    I --> K[Supporting filters: 10 candidates]
    J --> L[Intersection by ASV identifier: 9 focal ASVs]
    K --> L
    L --> M[Association network]
    L --> N[ASV and reference phylogeny]
    N --> O[Reference-genome functional and trait analysis]
    C --> P[Manuscript figures and tables]
    D --> P
    E --> P
    F --> P
    M --> P
    O --> P
```

## Six analysis modules

| Module | Analysis | Main outputs |
|---|---|---|
| 1. Data preparation | QIIME2/DADA2, ASV filtering, taxonomy and phylogeny | ASV tables, sequences and metadata |
| 2. Sediment background | Sampling map, geochemistry, diversity and community composition | Figures 1–2, Figure S1 and Table S6 |
| 3. Incubation responses | Alpha diversity, PCoA, PERMANOVA and CO₂ production | Figure 3 and supplementary tables |
| 4. Oil-responsive ASVs | CLR-dream screening and DESeq2 supporting analysis | 238 responsive ASVs and 9 focal ASVs |
| 5. Association networks | Spearman, partial correlation, Fisher's exact test and SparCC | Figure 4a and network statistics |
| 6. Phylogeny and function | Nine focal ASVs, 16 reference genomes, HADEG and GenomeSPOT | Figure 4b, functional matrix and trait predictions |

## Reading and running the analysis

- [Workflow guide](WORKFLOW.md): execution order and commands.
- [Analysis methods](docs/ANALYSIS_METHODS.md): models, thresholds and interpretation.
- [Script index](SCRIPT_ORDER.csv): script inputs, outputs and roles.
- [Inputs and external resources](docs/EXTERNAL_RESOURCES.md) and [server workflow](docs/SERVER_WORKFLOW.md).
- [Original sediment Table S6](analysis/sediment_diversity/table_s6/README.md).
- [Focal ASVs](docs/FOCAL_ASVS.md), [HADEG](analysis/reference_genome_functions/README.md) and [GenomeSPOT](analysis/genomespot/README.md).
- [Figure index](docs/FIGURES.md).

## Directory structure

| Path | Contents |
|---|---|
| `WORKFLOW.md` | Execution order and commands |
| `docs/` | Methods, inputs and figures |
| `analysis/` | Analysis and plotting scripts, inputs and results |
| `analysis/input/` | Project analysis inputs |
| `analysis/oil_response/` | dream and DESeq2 results and focal ASV selection |
| `analysis/oil_response/dream/`, `analysis/oil_response/deseq2/` | Results of the two oil-response analyses |
| `analysis/reference_inputs/` | Reference genomes, proteins and databases |
| `analysis/lib/` | Shared analysis functions |
| `analysis/provenance/` | Input sources and processing records |
| `figures/` | Manuscript figures and figure source index |
