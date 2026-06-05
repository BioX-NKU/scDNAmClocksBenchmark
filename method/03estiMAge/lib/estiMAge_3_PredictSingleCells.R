#### Impute missing clock CpGs and predict age of single cells ####
###
### Zoe Sassmannshausen
### zoe.sassmannshausen@dkfz-heidelberg.de
###
### 2023.02.16
### 2024.01.21 include output of imputation depth, data.table for faster loading of indices (Günter Raddatz)
###
###
##
#
# R --vanilla --slave --args Clock ClockCpG Lambda SortedIndices TrainingData SingleCells Pathsave Name Method < estiMAge_3_PredictSingleCells.R

#args            <- commandArgs()
#Clock           <- args[5]
#ClockCpG        <- args[6]
#Lambda          <- args[7]
#SortedIndices   <- args[8]
#TrainingData    <- args[9]
#SingleCells     <- args[10]
#Pathsave        <- args[11]
#Name            <- args[12]

Sys.time()
Sys.Date()

print("--------------------------------")
print("Load required packages and data.")
print("--------------------------------")

# load libraries
library(glmnet)
library(data.table)

# load required data and modells
print("Load clock.")
load(Clock)

clock_cpgs        <- read.csv(ClockCpG, sep = ",") # vector of your clock CpGs
clock_cpgs        <- clock_cpgs[,2] 
print("loaded clock CpGs.")
print(paste("Number of your Clock CpGs:", length(clock_cpgs), sep = " "))

print("Load Lambda.")
load(Lambda)
databulk        <- read.csv2(TrainingData, sep = ",", row.names = 1) # matrix with your training data
print("Loaded databulk.")
agetrainingsset <- databulk[1,]
databulk <- databulk[-1,]

samples         <- read.csv(SingleCells, sep = ",", row.names = 1) # a matrix with your samples
print("Loaded samples.")
#head(samples)

samples <- as.matrix(samples[match(rownames(databulk), rownames(samples)),]) 
rownames(samples) <- rownames(databulk) 
dim(samples)
#length(samples)


print("Trainings matrix and samples have the same order.")

# load matrix with sorted indices of similar CpG sites

#sortedindi.Clock = fread(SortedIndices)
#sortedindi.Clock = as.matrix(as.data.frame(sortedindi.Clock))
load(SortedIndices)

# set path to save results
dirname <- paste("Prediction", Name, sep = "_")

if (!dir.exists(Pathsave)) {dir.create(Pathsave)}
if (!dir.exists(paste(Pathsave, dirname, sep = "/"))) {dir.create(paste(Pathsave, dirname, sep = "/"))}
print(paste("Save results in directory .", Pathsave, dirname, sep = "/"))
pathsaveresult = paste(Pathsave, "/", dirname, "/", sep = "")


### Imputation of Missing Values.

print("--------------------------------")
print("Imputation of missing Clock CpGs.")
print("--------------------------------")

print("Ready to start imputation if needed.")

indi.clock <- match(clock_cpgs, rownames(databulk)) # rownumbers of Clock CpGs 

if (anyNA(samples[indi.clock,]) == FALSE){
  print("No missing values for clock CpGs in your sample. No imputation needed.")
}
if (anyNA(samples[indi.clock,]) == TRUE){
  #vectorclock <- samples[clock_cpgs,]
  vectorclock <- samples[rownames(samples) %in% clock_cpgs, , drop = FALSE]

  allNA <- which(is.na(vectorclock))
  countNA <- sum(is.na(vectorclock))
  clockcpgwithNA <- clock_cpgs[allNA]
  print(paste("Found ",countNA, " missing clock CpGs in your samples. Imputation starts. This can take some time, depending on the amount of missing values.", sep = ""))
  d = 1
  depth = matrix(NA, nrow = length(clock_cpgs), ncol = ncol(samples), dimnames = list(clock_cpgs, colnames(samples))) # empty matrix to store imputation depth
  imputed_cpg = matrix(NA, nrow = length(clock_cpgs), ncol = ncol(samples), dimnames = list(clock_cpgs, colnames(samples))) # empty matrix to store imputated clock CpG
  for (i in 1:dim(samples)[2]){ # loop over experiments
    for (j in 1:length(clock_cpgs)){ #loop over Clock CpGs
      if (is.na(samples[indi.clock[j],i]) == TRUE){ # missing value for Clock CpG
        #a = rownames(as.matrix(samples[indi.clock[j],])) # name of Clock CpG of interest
        a = rownames(samples)[indi.clock[j]]
        sortedclockcpg <- samples[,i][sortedindi.Clock[,a]] # get vector with single cell experiment, sorted according to ordered indices of distances
        b = which(!is.na(sortedclockcpg)) # vector with indices of not NA values
        depth[j,i] = b[1]-1 # get index of chosen cpg as imputation depth (minus 1 because first entry is always clock CpG itself)
        index = sortedindi.Clock[b[1],a] # get index of chosen cpg in original sample dataframe
        imputed_cpg[j,i] = rownames(samples)[index] # get chosen CpG
        samples[indi.clock[j],i] <- sortedclockcpg[b[1]] # replace missing value with first not NA value in sorted vector
      } else { next}
    }
    print(paste("imputed exp ", d, "/", dim(samples)[2], sep = ""))
    print(paste("On average, in cell ", d, "/", dim(samples)[2], ",  ", colMeans(depth,na.rm=TRUE)[d], " steps had to be taken until a surrogate CpG was found (= average imputation depth per cell).", sep =""))
    d = d+1
  }
  print("Imputation finished.")
  max_depth = max(depth)
  mean_depth = colMeans(depth,na.rm=TRUE)
}
impClock <- samples[clock_cpgs,]
write.csv(impClock, file = paste(pathsaveresult, "EUC_ImputedClockCpgs.csv", sep = ""), sep = ",")

#print(paste("On average, ", mean_depth, " missing clock CpGs in your samples. Imputation starts. This can take some time, depending on the amount of missing values.", sep = ""))

Imputation_output <- list("samples" = samples, "impClockCpGs" = impClock, "Clockindi" = indi.clock, "imp_depth" = depth, "max_depth" = max_depth, "mean_imp_depth" = mean_depth, "chosen_cpg" = imputed_cpg) # contains information about imputation (depth, chosen site, ...) to assess quality of imputation
save(Imputation_output, file = paste(pathsaveresult, "Imputation_output.RData", sep=""))
print("Ready for prediciton")


print("--------------------------------")
print(" Age prediction of single cell samples.")
print("--------------------------------")

print("Prediction starts.")
to.test <- t(samples)

predicted.age = predict(Your.clock, to.test , type="response", s=lambda_train)


write.csv(predicted.age, file = paste(pathsaveresult, "EUC_PredictedAges.csv", sep = ""), sep = ",")
pdf(paste(pathsaveresult, "EUC_DistributionPredictedAge.pdf", sep = ""))
hist(predicted.age, breaks=51, xlab="predicted age [day]", main = "Predicted Age Of Your Sample (EUC)")
dev.off()


print(predicted.age)
minimalage <- min(predicted.age)
maximalage <- max(predicted.age)
print(paste("min predicted age: ", minimalage))
print(paste("max predicted age: ", maximalage))

print(paste("The predicted ages of your samples are stored in: ", pathsaveresult))

print("--------------------------------")
print("Prediction of single cell samples finished.")
print("--------------------------------")
print("Script finished.")
print("--------------------------------")

Sys.time()
Sys.Date()

