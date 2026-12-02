# SAB-Marble-Biogeography

Data and analytical workflows for investigating taxonomic turnover, phylogenetic conservation, and core bacterial assemblages in subaerial biofilms (SABs) on historic urban marble monuments.

## Associated publication

**Taxonomic turnover with phylogenetic conservation in subaerial biofilm (SAB) communities of marble monuments**

Jean-David Grattepanche, Judith M. Jacob, Alberto Tenore, Fabiana Russo, Bettina Buttaro, Robert W. Sanders, and Isaac Klapper.

Preprint: [bioRxiv](https://doi.org/10.64898/2026.11.13.766465)

## Project overview

This study investigates bacterial community assembly and biogeography across spatial scales using subaerial biofilms colonizing three historic urban marble monuments in the United States:

- **FHNY:** Federal Hall National Memorial, New York, NY.
- **LMDC:** Lincoln Memorial, Washington, DC.
- **MEPA:** Merchants’ Exchange Building, Philadelphia, PA.

Bacterial communities were characterized using RNA-derived SSU rRNA amplicon sequencing. The study examines taxonomic and phylogenetic community composition, conserved core assemblages, and spatial heterogeneity within and among monuments.

## Repository contents

### Data

The `data/` directory contains the input datasets used for the analyses.

| File | Description |
|---|---|
| `OTUtable_d1.txt` | Original OTU abundance table generated using Swarm (d = 1) |
| `OTUtable_taxonomy_vfinal.tsv` | OTU table with taxonomic assignments |
| `SAB_2325baccor_metadata_ME.txt` | Sample metadata and environmental measurements |
| `SAB_core_tree.nwk` | Phylogenetic tree in Newick format |
| `Seq_reads_nochimera_nosingleton_renamed.fas` | Filtered OTU sequences in FASTA format |

### Scripts

The `scripts/` directory contains custom R and Python scripts used for statistical analyses and visualization.

**Environmental analyses**

- `PCA_Env.R` — Principal component analysis of environmental variables.

**SAB_core_pipeline_v1/**

| Script | Description |
|---|---|
| `00_parameters.R` | Analysis parameters and input configuration |
| `01_core_functions.R` | Functions for core assemblage identification |
| `02_sensitivity_tests.R` | Sensitivity analyses of core assemblage definitions |
| `03_plots.R` | Visualization functions |
| `04_run_pipeline.R` | Main core assemblage analysis workflow |
| `05_validation.R` | Independent evaluation of core OTUs at MEPA |
| `06_balanced_core_sensitivity.R` | Balanced subsampling and core assemblage robustness analyses |

**SAB_PlotTree_v1/**

| Script | Description |
|---|---|
| `00_parameters.r` | Analysis and visualization parameters |
| `Plot_core_tree.r` | Phylogenetic visualization of core assemblages |
| `accessory_python/Extract_CoreOTUs.py` | Extraction of core OTUs |
| `accessory_python/Extract_OTUs.py` | Extraction of OTU sequences |
| `accessory_python/rename_tree.py` | Phylogenetic tree label processing |

**SAB_NMDS_v1/**

| Script | Description |
|---|---|
| `00_parameters.R` | Analysis parameters and input configuration |
| `01_functions.r` | Community analysis functions |
| `02_run_NMDS.r` | Main community analysis and ordination workflow |

### Results

The `results/` directory contains selected analytical outputs supporting the manuscript.

| File | Description |
|---|---|
| `CoreOTUs.tsv` | Regional and monument-specific core OTU membership |
| `SensivityReads.pdf` | Sensitivity analysis of read-based thresholds |
| `SensivityOTUs.pdf` | Sensitivity analysis of OTU retention |
| `alpha_table.tsv` | Sample-level alpha diversity metrics |
| `alpha_summary_table.tsv` | Summary of alpha diversity metrics |
| `balanced_iterations.csv` | Results from individual balanced subsampling iterations |
| `balanced_OTU_stability.csv` | OTU-level stability across balanced subsampling iterations |
| `balanced_summary.csv` | Summary of balanced subsampling analyses |

Additional statistical results and figures are available in the associated manuscript and supplementary materials.

## Reference database

Taxonomic assignments were performed using the SILVA SSU rRNA reference database (release 138.2).

The complete