#!/usr/bin/env Rscript

# ==========================================
# 0. 
# ==========================================
if (!require("optparse")) {
  install.packages("optparse", repos="http://cran.us.r-project.org")
  library("optparse")
}

initial.options <- commandArgs(trailingOnly = FALSE)
file.arg.name <- "--file="
script.name <- sub(file.arg.name, "", initial.options[grep(file.arg.name, initial.options)])
script.dir <- dirname(script.name)

# ==========================================
# 1. 
# ==========================================
option_list = list(
  make_option(c("-i", "--input"), type="character", default=NULL, 
              help="Input methylation matrix (CSV)", metavar="FILE"),
  make_option(c("-o", "--output"), type="character", default=NULL, 
              help="Output CSV file", metavar="FILE"),
  make_option(c("-t", "--tissue"), type="character", default="liver", 
              help="Tissue type: 'liver' or 'blood'", metavar="STR"),
  make_option(c("-r", "--ref_dir"), type="character", default=file.path(script.dir, "reference_models"), 
              help="Base directory for reference models", metavar="DIR")
); 

opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser);

if (is.null(opt$input) || is.null(opt$output)){
  print_help(opt_parser)
  stop("Error: Input matrix (-i) and Output path (-o) are required.")
}

# ==========================================
# 2. 
# ==========================================
tissue <- opt$tissue
base_ref_dir <- opt$ref_dir

specific_ref_dir <- file.path(base_ref_dir, tissue)

if (!dir.exists(specific_ref_dir)) {
  stop(paste("Error: Reference directory not found for tissue:", tissue, 
             "\nExpected path:", specific_ref_dir))
}

print(paste("Loading references for tissue:", tissue))


# 1. Clock RData
Clock <- file.path(specific_ref_dir, "clock.RData")
if (!file.exists(Clock)) stop(paste("Missing:", Clock))

# 2. Clock CpG CSV
ClockCpG <- file.path(specific_ref_dir, "clockCpG.csv")
if (!file.exists(ClockCpG)) stop(paste("Missing:", ClockCpG))

# 3. Lambda RData
Lambda <- file.path(specific_ref_dir, "Lambda.RData")
if (!file.exists(Lambda)) stop(paste("Missing:", Lambda))

# 4. Sorted Indices
SortedIndices <- file.path(specific_ref_dir, "EUC_sorted.RData")
if (!file.exists(SortedIndices)) stop(paste("Missing:", SortedIndices))

# 5. Training Data
TrainingData <- file.path(specific_ref_dir, "training_data.csv")
if (!file.exists(TrainingData)) stop(paste("Missing:", TrainingData))

# 6. User Input
SingleCells <- opt$input
if (!file.exists(SingleCells)) stop(paste("Input file not found:", SingleCells))

# 7. Output Handling
temp_out_dir <- file.path(dirname(opt$output), "temp_estiMAge_out")
if (!dir.exists(temp_out_dir)) dir.create(temp_out_dir, recursive = TRUE)

Pathsave <- temp_out_dir
Name <- paste0("benchmark_", tissue) 

# ==========================================
# 3. 
# ==========================================
print("Running estiMAge Part 3 (PredictSingleCells)...")

lib_script <- file.path(script.dir, "lib", "estiMAge_3_PredictSingleCells.R")
if (!file.exists(lib_script)) stop(paste("Missing library script:", lib_script))

tryCatch({
  source(lib_script)
}, error = function(e) {
  stop(paste("Error running estiMAge script:", e$message))
})

# ==========================================
# 4. 
# ==========================================
print("Searching for output file...")
output_files <- list.files(Pathsave, pattern = "EUC_PredictedAges.*\\.csv$", full.names = TRUE, recursive = TRUE)

if (length(output_files) == 0) {
  output_files <- list.files(Pathsave, pattern = "\\.csv$", full.names = TRUE, recursive = TRUE)
}

if (length(output_files) == 0) {
  stop("estiMAge finished but no CSV output was found in temp folder (checked recursively).")
}

latest_file <- output_files[which.max(file.info(output_files)$mtime)]
print(paste("Found result:", latest_file))

file.rename(from = latest_file, to = opt$output)

unlink(temp_out_dir, recursive = TRUE)

print(paste("Result saved to:", opt$output))