#### How to train an epigenetic clock based on bulk data ####
###
### Zoe Sassmannshausen 
### zoe.sassmannshausen@dkfz-heidelberg.de
###
### 2023.02.06
###
### 
### 
##
#
#R --vanilla --slave --args TrainingData TestData Alpha Pathsave Analyse < estiMAge_1_ClockTraining.R

args           <- commandArgs()
TrainingData   <- args[5]
TestData       <- args[6]
Alpha          <- args[7]
Pathsave       <- args[8]
Analyse        <- args[9]

Sys.time()
Sys.Date()

indices <- eval(parse(text = TestData))

print("--------------------------------")
print("Load required packages and data.")
print("--------------------------------")

# load libraries
library(glmnet)

# set path to save results
Pathsave <- paste(Pathsave, "/", sep = "")
if (!dir.exists(Pathsave)) {dir.create(Pathsave)}
print(paste("Save results in directory ", Pathsave, sep = ""))

# load data for elastic net regression
print("Load training data.")
databulk          <- read.csv(TrainingData, sep = ",", row.names = 1)
agetrainingsset   <- databulk[1,]
databulk          <- databulk[-1,]
print(paste("Number of samples:", dim(databulk)[2], "Number of CpG sites:", dim(databulk)[1]))

testname  <- colnames(databulk)[indices]
name      <- toString(testname)
print(paste("Test Set: ", name, sep = ""))
print(paste("Age test sets: ", agetrainingsset[indices], sep = "")) 


##############################
### ELASTIC NET REGRESSION ###
##############################

# 1. Step: define the train and test data sets
# definition: train sets are all data sets without the test sets, get them via the 
# indices of the test sets

x2  <- t(databulk[,-c(indices)] )     
#x2[,1]
y2  <- agetrainingsset[-indices] 
#y2                                

# define test input
x2.test <- t(databulk[,indices])    # x2.test = test input matrix
y2.test <- agetrainingsset[indices] # y2.test = test response


# 2. Step: decision of alpha! 
# alpha can be any value between 0 and 1
# alpha is "optimal", if cross validation error is minimized. 
# Caution: as cv.glmnet() does random 10x cross validation, the CVM changes
# Approach: try different alpha values via cross validation (cv.glmnet()) by 
# argument Analyse = TRUE to test alpha ranging from 0 to 10 in 0.1 steps

if (Analyse == TRUE) 
{
  list.of.fits <- list()
  alphas = vector()
  a_cvm = vector()
  
  print("--------------------------------")
  print("Start Cross Validation For Different Alpha.")
  print("--------------------------------")
  
  for (i in 0:10)
  {
    fit.name    <- paste0("alpha", i/10)
    list.of.fits[[fit.name]] <- cv.glmnet(x2, t(y2), alpha=i/10, family="gaussian")
    cat(sprintf("Calculated for alpha = %s \n", c(i/10)))
  }
  
  for (i in 0:10) 
  {
    cat(sprintf( "Alpha: %g \tCVM: %f \n",(i)/10, min(list.of.fits[[i+1]]$cvm ))) # logfile
    a_cvm[i+1] = min(list.of.fits[[i+1]]$cvm)
    alphas[i+1] = i/10
  }
  pdf(paste(Pathsave, "CvmDifferentAlpha.pdf", sep = ""))                                                     
  plot(alphas, a_cvm, type="l", main= paste("CVM for different alpha: ", name), xlab="alpha", ylab="cross validation mean error")
  dev.off()
  
  # 2.2. Step: Number of clock CpGs per alpha
  # alpha is important for the combination of your elastic net algorithm:
  # if alpha = 1 -> Lasso Regression: CpGs whose coefficients are shrunk to zero are removed from the model
  # if alpha = 0 -> Ridge Regression: higher penalty for higher variance, but all CpGs remain in the model
  # if 0 < alpha < 1 -> combination of Lasso and Ridge Regression
  
  print("--------------------------------")
  print("Calculate Number Of Clock CpGs For Different Alpha.")
  print("--------------------------------")
  
  number.clock.cpg <- list()
  
  for (i in 0:10) {
    fit.name     <- paste0("alpha", i/10)
    lambda_train = list.of.fits[[fit.name]]$lambda.min
    glmnet_train = glmnet(x2, t(y2), family="gaussian", alpha = i/10, nlambda = 100)
    outcome      <- coef(glmnet_train, s=lambda_train)
    number.clock.cpg[[fit.name]]  <-outcome[outcome[,1]!=0,] -1
    cat(sprintf("calculated for alpha = %s \n", c(i/10)))           
  }
  
  # plot number of cpgs per alpha 
  numbers = vector()
  for (i in 0:10) 
  {
    numbers[i+1] = length(number.clock.cpg[[i+1]])-1
    cat(sprintf( "Alpha: %g \tClock CpGs: %g \n", i/10, length(number.clock.cpg[[i+1]])-1 )) 
  }
  pdf(paste(Pathsave, "NumberOfClockCpGs.pdf", sep = ""))                                                     
  plot(alphas, numbers, type="l", log='y', main= "Clock CpGs per alpha", xlab="alpha", ylab="number of clock CpGs")
  dev.off()
}

# 3. Step: develop a model to get lambda via 10x cross validation
# chose alpha after the previous analysis! 
# it may be, to have more clock CpGs than less; alpha = 0.1 is recommended

ENR.fit <- cv.glmnet(x2, t(y2), alpha=Alpha, family= "gaussian")

# define and save lambda parameter 
lambda_train = ENR.fit$lambda.min
print(paste("Lambda For Clock: ",lambda_train)) 
filename = paste("Lambda_alpha", Alpha, sep ="_")
save(lambda_train, file = paste(Pathsave, filename, ".RData", sep = ""))

# 4. Step: develop the differentiation clock
# fit the elastic net predictor to the training data

print("--------------------------------")
print("Start devolpment of your final clock.")
print("--------------------------------")

Your.clock = glmnet(x2, t(y2), family="gaussian", alpha = Alpha, nlambda = 100)

pdf(paste(Pathsave, "Finalclock.pdf", sep = ""))                                                     
plot(Your.clock, xvar = c("norm"), label = TRUE, main= paste("Clock CpGs")) # change name!
dev.off()

# 5. Step: Validate clock with test data
# test clock on test subsets

print("--------------------------------")
print("Test clock on test sets.")
print("--------------------------------")

prediction = predict(Your.clock, x2.test, type="response", s=lambda_train)
print(paste("Test sets: ", name))
print(paste("Prediction Of Test Set: ", toString(prediction))) 
print(paste("Actual Age of Test Set: ", toString(y2.test)))

######################################
### SAVE YOUR CLOCK AND CLOCK CPGS ###
######################################

filename = paste("clock_alpha", Alpha, sep ="_")
print(paste("Save Clock as ",filename, ".RData", sep = ""))
save(Your.clock, file=paste(Pathsave, filename, ".RData", sep = ""))

# get the clock CpGs
outcome     <- coef(Your.clock, s=lambda_train)
clock_cpgs  <- data.frame(outcome[outcome[,1]!=0,])
print(clock_cpgs)
print("These are the Clock CpGs: ")
print(rownames(clock_cpgs[-1]))
cpgnames <- cbind(rownames(clock_cpgs)[-1], clock_cpgs[-1,])
colnames(cpgnames) <- c("Clock_CpG","Coefficient")

filename = paste("clockCpG_alpha", Alpha, sep ="_")
filenamepath <- paste(Pathsave, filename, ".csv", sep = "")
write.csv(cpgnames, file=filenamepath)
print(paste("Saved Clock CpGs as ", filename, ".csv", sep = ""))

print("Finished Clock Training.")

Sys.time()
Sys.Date()