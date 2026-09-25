# Systematic benchmarking of single-cell DNA methylation clocks

## Introduction

Epigenetic clocks based on DNA methylation have received considerable attention in aging research as molecular tools for estimating DNAm age and investigating age-related biological variation. Advances in single-cell DNA methylation sequencing have enabled the characterization of epigenetic aging at cellular resolution, while also introducing substantial analytical challenges, particularly sparse CpG coverage and heterogeneous methylation representation.

To address these challenges, dedicated single-cell DNAm age estimation methods have been developed, including likelihood-based approaches and regression-based frameworks adapted to sparse single-cell methylation data. However, differences in statistical formulation, reference construction, preprocessing strategies, and CpG coverage make direct method selection challenging.

Here, we systematically benchmark three single-cell DNAm clocks across seven mouse single-cell DNA methylation datasets. The benchmark evaluates predictive accuracy in somatic tissues, prediction behavior in tissues with attenuated age-associated methylation signals, cross-system applications in embryonic and germline contexts, and robustness to technical factors including CpG coverage, input representation, stochastic noise, training-data selection, and training-set size.

## Workflow

<div align="center">
  <img src="Framework.png" width="80%">
</div>

## Project structure

The project is organized into four main directories: `data`, `preprocessing`, `method`, and `results`.

```text
.
├── data/                  # Input methylation matrices and raw coverage files
├── preprocessing/         # Data preprocessing scripts
├── method/                # Source code and environments for each algorithm
└── results/               # Prediction results and performance metrics
```

Example datasets and required reference files can be downloaded from [Google Drive](https://drive.google.com/drive/folders/1tIE0G3khHHm2Fw4W2udgVrKK3j-Zhe2_).

Please place the downloaded files into the corresponding `data/` and `method/03estiMAge/` directories before running the example workflows.

## Preprocessing

Scripts in the `preprocessing/` directory are provided to convert raw single-cell DNAm data into the input formats required by the benchmarked methods.

- **scAge** and **scEpiAge** can be applied to single-cell methylation coverage files (`.cov.gz`) using their method-specific preprocessing procedures.
- **estiMAge** requires a methylation matrix as input. The script `merge_methylation_data.py` aggregates individual `.cov.gz` files into a unified methylation matrix and generates files such as `estiMAge_{dataset}.csv`.
- `binarize_cov.py` is provided for the optional binarized-input sensitivity analysis.

The provided preprocessing scripts are configured for the example datasets. File paths and dataset-specific parameters should be modified accordingly when applying the workflow to other single-cell DNAm datasets.

## Installation

Each method has its own Conda environment file (`.yaml`) to improve reproducibility and avoid dependency conflicts.

For example, the environment for scAge can be created using:

```bash
cd method/01scAge
conda env create -f scAge_env.yaml
conda activate scAge_env
```

Repeat this process for the other methods using the corresponding environment files in their respective directories.

## Usage

Each method directory contains a `run.sh` script for executing the corresponding prediction workflow, including data loading, prediction, and result storage.

For example, scAge can be run using:

```bash
conda activate scAge_env
bash method/01scAge/run.sh
```

Repeat this process for the other methods using their corresponding Conda environments and `run.sh` scripts.

## Datasets

All single-cell validation datasets analyzed in this study are publicly available through the Gene Expression Omnibus ([GEO](https://www.ncbi.nlm.nih.gov/geo/)) or Sequence Read Archive ([SRA](https://www.ncbi.nlm.nih.gov/sra)).

### Single-cell validation datasets

- **Gravina:** [SRA344045](https://www.ncbi.nlm.nih.gov/sra/?term=SRA344045)  
  Single-cell hepatocytes from young and old mice. Preprocessed coverage files used by scAge are also available [here](https://github.com/alex-trapp/scAge/tree/main/sc_data_raw).

- **Bonder:** [GSE225171](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE225171)  
  Single-cell peripheral blood methylomes spanning multiple chronological ages.

- **Hernando-Herraez:** [GSE121436](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE121436)  
  Single-cell muscle stem cell methylomes from young and old mice.

- **Smallwood:** [GSE56879](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE56879)  
  Mouse embryonic stem cells cultured under 2i and Serum conditions.

- **Angermueller:** [GSE68642](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE68642)  
  An independent mouse embryonic stem cell dataset containing 2i and Serum culture conditions.

- **Castillo-Fernandez:** [GSE154370](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE154370)  
  Single-cell oocyte DNA methylation data from different maternal age groups.

- **Argelaguet:** [GSE121690](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE121690)  
  Single-cell DNA methylation data spanning mouse gastrulation stages E4.5–E7.5.

### Bulk reference datasets

The following bulk methylation datasets were additionally used for reference construction, retraining, or training-data sensitivity analyses:

- **[GSE120132](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE120132):** primary tissue-specific and multi-tissue reference dataset used in the benchmark
- **[GSE269932](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE269932):** alternative liver training dataset
- **[GSE200527](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE200527):** alternative blood training dataset

## Methods

The three single-cell DNAm age estimation methods evaluated in the benchmark are listed below.

| Method | Publication | Year |
| :--- | :--- | :---: |
| **[scAge](https://github.com/alex-trapp/scAge)** | *Profiling epigenetic age in single cells* | 2021 |
| **[scEpiAge](https://github.com/EpigenomeClock/scEpiAge)** | *scEpiAge: an age predictor highlighting single-cell ageing heterogeneity in mouse blood* | 2024 |
| **[estiMAge](https://github.com/DivEpigenetics/estiMAge)** | *estiMAge: development of a DNA methylation clock to estimate the methylation age of single cells* | 2025 |

## Benchmark dimensions

The benchmark evaluates the methods from several complementary perspectives:

- **Predictive accuracy:** Pearson correlation and mean absolute error in somatic datasets with chronological-age ground truth.
- **Prediction stability:** dispersion of predicted DNAm ages assessed using SD and IQR.
- **Single-cell CpG coverage:** association between method-specific per-cell CpG coverage and prediction performance.
- **Cross-system applications:** application of somatic-tissue-trained clocks to ESCs, oocytes, and early embryonic development.
- **Input representation:** comparison of original and binarized single-cell methylation inputs.
- **Training-data selection:** comparison of alternative single-tissue and combined training datasets.
- **Technical robustness:** sensitivity to stochastic methylation perturbation and reduced training-set size.
- **Computational performance:** runtime and peak memory usage under standardized execution settings.