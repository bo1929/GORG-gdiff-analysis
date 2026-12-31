# GORG-gdiff-analysis
[![DOI](https://zenodo.org/badge/github/1306780957.svg)](https://doi.org/10.5281/zenodo.25834542)

Analysis code and processed tables for the GORG-Tropics ANI benchmark and gene-level comparison, and DIGS
simulations benchmark. This repository generates the GORG/DIGS panels of Figure 2, the Figure 4 top row,
and Supplementary Figures S1-S3.

## Figures

| Paper | Script | Description |
|---|---|---|
| Figure 2a; Digure S2-S3 | `Figure2-simulations.R` | DIGS ANI analysis and bias supplementary panels. |
| Figure 2c | `Figure2-GORG.R` | GORG ANI analysis; resource usage and gene-level comparisons come from `resource-benchmarking/plot-resource.R` and `gene_coordinates/compare-blastn.R`. |
| Figure 4a-c | `Figure4.R` | Horizontally transferred *phnCDEubiE* tracks. |
| Figure S1 | `Figure-S1.R` | Testing different configurations of methods for ANI estimation. |

## Data and layout

| Path | Contents |
|---|---|
| `all_pairs.tsv`, `anib-groundtruth.csv` | 251,534 GORG query-subject pairs with ANI%; the ground-truth table adds ANIb coverage and length, gene/ortholog counts, AAI, AAD, and 16S divergence. |
| `selected_pairs.tsv`, `selected_genomes-{ref,queries}.txt` | Pairs used for the gene-level comparisons. |
| `simulations/` | DIGS genomes metadata (`metadata.tsv`: GND, AAD, true ANI, completeness, missingness), baseline pairs (`pairs.tsv`), and per-method results. |
| `simulations/simgenomes-DIGS-default-intergenic/` | **See Dryad.** 29 seed genomes and 1,802 variant directories, with mutated FASTA, gene calls, per-position weights, and divergence labels. |
| `simulations/gene-level/` | Six-stage gene-level comparison pipeline for gdiff and wfmash. The raw results are on **Dryad**. |
| `simulations/results/`, `simulations/results-ORFvANI/` | ANI estimations in simulations and ORF-vs-ANI (BLASTn) comparisons; per-window gdiff samples are **Dryad**. |
| `results/` | Processed GORG outputs: per-method ANI estimates (`ani-comparison/`), per-genome rolling-window distances (`gdiff-roll/`), and phnCDEubiE detection intervals (`gdiff-detect-phnCDEubiE.tsv`). |
| `gene_coordinates/`, `blastn_blocks/` | Per-gene gdiff distances and BLASTn comparisons. |
| `resource-benchmarking/` | All-vs-all ANI estimation wall-time and peak-memory comparison. |
| `contigs-gt80-complete/` | **See Dryad.** 828 genome assemblies with >80% completeness. |
| `dataset-GORG/` | **See Dryad.** Wider GORG source data: 12,715 Prokka tables, curated GenBank sequences, 16S/ORF hit tables, and per-hit mappings. |

Paths marked **Dryad** are not tracked in Git and available on Dryad.
See [gdiff-analyses](https://github.com/bo1929/gdiff-analyses) for the links to the other analyses and the Dryad repository.
