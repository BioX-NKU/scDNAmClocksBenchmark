
if (!require("optparse")) {
  install.packages("optparse", repos="http://cran.us.r-project.org")
  library("optparse")
}

initial.options <- commandArgs(trailingOnly = FALSE)
file.arg.name <- "--file="
script.name <- sub(file.arg.name, "", initial.options[grep(file.arg.name, initial.options)])
script.dir <- dirname(script.name)

source(file.path(script.dir, "lib", "scEpiAge_functions.R"))

option_list = list(
  make_option(c("-i", "--input"), type="character", default=NULL, help="Input directory", metavar="DIR"),
  make_option(c("-o", "--output"), type="character", default=NULL, help="Output file path", metavar="FILE"),
  make_option(c("-t", "--tissue"), type="character", default="liver", help="Tissue type", metavar="STR"),
  make_option(c("-r", "--ref_dir"), type="character", default=file.path(script.dir, "reference_models"), help="Reference directory", metavar="DIR")
); 

opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser);

if (is.null(opt$input) || is.null(opt$output)){
  print_help(opt_parser)
  stop("Error: Input and Output paths are required.")
}

tissue <- opt$tissue
ref_dir <- opt$ref_dir

print(paste("Running scEpiAge for tissue:", tissue))

if(tissue == "liver"){
  exp_mat_file <- file.path(ref_dir, "ExpectedMethMat_Liver.tsv")
  site_info_file <- file.path(ref_dir, "clockSites_Liver_BackUp.txt")
} else if(tissue == "lung"){
  exp_mat_file <- file.path(ref_dir, "ExpectedMethMat_Lung.tsv")
  site_info_file <- file.path(ref_dir, "clockSites_Lung_BackUp.txt")
} else if(tissue == "blood"){
  exp_mat_file <- file.path(ref_dir, "ExpectedMethMat_Blood.tsv")
  site_info_file <- file.path(ref_dir, "clockSites_Blood_BackUp.txt")
} else {
  stop(paste("Error: Unknown tissue type:", tissue))
}

if (!file.exists(exp_mat_file)) stop(paste("Missing:", exp_mat_file))
if (!file.exists(site_info_file)) stop(paste("Missing:", site_info_file))

print("Loading reference models...")
expectedMethMatrix <- read.delim(exp_mat_file, as.is=TRUE, row.names=1, check.names=FALSE)
backupInformation <- read.delim(site_info_file, as.is=TRUE)

print(paste("Reading input data from:", opt$input))
inputMethMatrix <- readCovFiles(opt$input, backupInformation)

print("Starting prediction...")
predictionOut <- predictAges(inputMethMatrix, backupInformation, expectedMethMatrix)

out_dir <- dirname(opt$output)
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

print(paste("Saving results to:", opt$output))

write.table(predictionOut, file=opt$output, sep="\t", quote=FALSE)

print("Success!")