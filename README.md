# Quantifying epigenetic age: a systematic benchmark of DNA methylation clocks at single-cell resolution

## Introduction
Traditional epigenetic clocks perform well on bulk tissues but mask cellular heterogeneity. While single-cell DNA methylation (scDNAm) offers higher resolution, it presents challenges like data sparsity that limit the standard algorithms. To address this, we present a comprehensive benchmark of eight epigenetic clocks. We evaluated these methods across diverse cell types, including somatic, stem, and germline cells, to assess their accuracy, specificity, generalizability and robustness. This repository provides a standardized framework and practical recommendations to help researchers select the optimal DNAm clocks for single-cell aging studies.

## Workflow
<div align="center">
  <img src="Framework.png" width="80%">
</div>

## Structure
The project is organized into four main directories: `data`, `preprocessing`, `method`, and `results`.
```text
.
├── data/                  # Input methylation matrices and raw coverage files
├── preprocessing/         # Data preprocessing
├── results/               # Output predictions and performance metrics
└── method/                # Source code and environments for each algorithm 
```
Please download the example datasets and reference files from [Google Drive](https://drive.google.com/drive/u/1/folders/1tIE0G3khHHm2Fw4W2udgVrKK3j-Zhe2_) and place them into the `data/` and `method/03estiMAge/` directory.

## Preprocessing

We provide two scripts in the `preprocessing/` directory to convert raw scDNAm data into the required formats.

* **scAge** and **scEpiAge** operate directly on raw coverage files (`.cov.gz`). 
* `merge_methylation_data.py` 
This script aggregates individual `.cov.gz` files into a unified matrix. `estiMAge_{dataset}.csv` used as input for **estiMAge**, **ElasticNet**, **Lasso**, **Thompson**, and **Stubbs**. `BayesAge_{dataset}.csv` used as an intermediate file used to generate the final BayesAge input.

* `merge_data_addage.py`
This script takes the `BayesAge_{dataset}.csv` with metadata to add the Age column. `BayesAge_{dataset}.csv` used as the final input for **BayesAge**.

The provided code is used for the example dataset. Please modify the paths and adapt the code accordingly for other scDNAm datasets.

## Installation
Each method has its own Conda environment file (`.yaml`) to ensure reproducibility and avoid dependency conflicts. You can create a new environment using the following command:

```bash
cd method/01scAge
conda env create -f scAge_env.yaml
conda activate scAge_env
```
Repeat this process for other methods using their respective `.yaml` files.

## Usage
 Each directory contains a `run.sh` script that automates the entire pipeline, including data loading, prediction, and result storage. The following example demonstrates how to run scAge using the example dataset.

```bash
conda activate scAge_env
bash method/01scAge/run.sh
```
Repeat this process for other methods using their respective `.sh` files.

## Datasets summary
All raw and processed data analyzed in this study are publicly available in the Gene Expression Omnibus ([GEO](https://www.ncbi.nlm.nih.gov/geo/)) and Sequence Read Archive ([SRA](https://www.ncbi.nlm.nih.gov/sra)) repositories.

* **GravinaLiver:** [SRA344045](https://www.ncbi.nlm.nih.gov/sra/?term=sra344045) (Pre-processed data available [here](https://github.com/alex-trapp/scAge/tree/main/sc_data_raw))
* **VaidyaLiver, VaidyaBlood, VaidyaLung:** [GSE213628](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213628)
* **HernandoMusc:** [GSE121436](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE121436)
* **SmallwoodEsc:** [GSE56879](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE56879)
* **CastilloOocyte** [GSE154370](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE154370)

## Methods summary

All benchmark methods analyzed in our study are listed below. We have included links to their original source codes or repositories.
| Method | Title | Year |
| :--- | :---  | :--- |
| **[scAge](https://github.com/alex-trapp/scAge)** | Profiling epigenetic age in single cells | 2021 |
| **[scEpiAge](https://github.com/EpigenomeClock/scEpiAge)** | scEpiAge: an age predictor highlighting single-cell ageing heterogeneity in mouse blood. | 2024 |
| **[estiMAge](https://github.com/DivEpigenetics/estiMAge)** | estiMAge: development of a DNA methylation clock to estimate the methylation age of single cells.  | 2025 |
| **ElasticNet** | Regularization and variable selection via the elastic net. | 2005 |
| **Lasso** | Regression shrinkage and selection via the lasso.  | 1996 |
| **[BayesAge](https://github.com/lajoycemboning/BayesAge)** | A maximum likelihood algorithm to predict epigenetic age. | 2024 |
| **[Thompson](https://qcb.ucla.edu/wp-content/uploads/sites/14/2020/04/PMID-30348905.pdf#:~:text=Using%20DNA%20methylation%20data%20from%20previous%20publications%20with,of%20CpGs%20%28all%20CpGs%20vs%20highly%20conserved%20CpGs%29.)** | A multi-tissue full lifespan epigenetic clock for mice. | 2018 |
| **[Stubbs](https://github.com/EpigenomeClock/MouseEpigeneticClock)** | Multi-tissue DNA methylation age predictor in mouse. | 2017 |