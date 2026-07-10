# R Script for performing ABCRF using the reference table generated
# by simSnapNetABCRF
 
# Setting your working directory
setwd("/Users/rabier/Desktop/Bureau2025/ABCMeso/RESULTATS13Avril2025/18Mai")

# This script requires the package abcrf

# If you want to install the package, use the command
# install.packages("abcrf")

# Loading the package
library(abcrf)


MyTableSimulatedData <- read.table("TableSumStatNet189121516", header=TRUE)

# nbSimulPerNetwork refers to the number of simulations per network
nbSimulPerNetwork = 14000

# NbNetworks refers to the number evolutionary scenarios uneder study
nbNetworks = 6

# Here are the different IDs of the networks
networksID<-c(1,8,9,12,15,16)

indBegin<-1
indLast<-indBegin*nbSimulPerNetwork

for (i in 1:nbNetworks){
   
  indLast<-indBegin + nbSimulPerNetwork -1
   
  MyTableSimulatedData$Model[indBegin:indLast]<-networksID[i]
  
}


dim(MyTableSimulatedData)

# Remove missing data
MyTableSimulatedDataNoMissing <-  na.omit(MyTableSimulatedData)

dim(MyTableSimulatedDataNoMissing)

myModelIndex<-as.factor(MyTableSimulatedDataNoMissing$Model)

Model.rf<-abcrf(formula = myModelIndex ~ ., data = MyTableSimulatedDataNoMissing[ ,-1], lda = FALSE, ntree = 1000)

### Now handling real data ...


MyTableREALData <- read.table("MyTableREALDataFirstSampling", header=TRUE)
# you can also deal with the second sampling 
# MyTableREALData <- read.table("MyTableREALDataSecondSampling", header=TRUE)


# Removing missing data from real data
MyTableREALDataNoMissing <-  na.omit(MyTableREALData)

sumstaObs <- MyTableREALDataNoMissing[ ,-1]

dim(sumstaObs) 

myData <- data.frame(myModelIndex, MyTableSimulatedDataNoMissing[ ,-1])

realDataPredict<-predict(Model.rf, sumstaObs, myData, ntree=1000)


## Error out of bag ###

err.abcrf(Model.rf,training=myData)


## Variable Importance plot ###

variableImpPlot(Model.rf,n.var=10)


 
 
 
