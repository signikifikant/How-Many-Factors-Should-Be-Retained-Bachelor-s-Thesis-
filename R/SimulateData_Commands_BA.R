################################################################################

library(dplyr)
library(mvtnorm)
library(lavaan)
library(EFAtools)
library(Rnest)
library(future)

################################################################################

#This script defines the functions used to generate data

################################################################################


#Setting a seed for reproducibility 
set.seed(04022003)

################################################################################

#Minor Factors for the different conditions
##K = the condition with no minor factors 
##W = is for the weak condition
##M = is for the moderate condition, which should later getassigned + or -
MinFacList <- list(
  K = c(0, 0),
  W = c(-0.1, 0.1),
  M = c(0.09, 0.11)
)

#Loading list with two value sets for the different conditions 
LoadList <- list(
  S = c(0.65, 0.55, 0.45, 0.35),
  B = c(0.80, 0.70, 0.60, 0.50)
)

#Allows to change the variance of each item (used in errmat)
VarItem <- 1

#Determines how many minor factors get added (used in AddMinFac)
nMinFac <- 1

################################################################################

#Condition Grid
Conditions <- expand.grid(
  nOb = c(100, 500, 1000),
  nFac = c(1, 3, 5),
  FacInCorr = c(0, 0.50, 0.75),
  Ipf = c(4, 8, 12),
  LoadType = names(LoadList),
  MinFacType = names(MinFacList),
  CLoad = c(TRUE, FALSE),
  stringsAsFactors = FALSE
) %>%
  filter(!(nFac == 1 & CLoad == TRUE)) #Filtering conditions with one factor
                                       #and factor interrcorlation to avoid errors

################################################################################

#Assigns a unique identifier to every simulation condition
##sprintf("Cond_%04d"): d = integer, 4 = width of 4 digits, 
##0 = pad with zeroes on the left
Conditions$CondID <- sprintf("Cond_%04d", seq_len(nrow(Conditions)))

################################################################################

#Amount of repetitions for each condition
nRep <- 500

################################################################################

#Replacing the labels with actual parameter vectors 
Conditions$Load <- lapply(Conditions$LoadType, function(x) LoadList[[x]])
Conditions$MinFac <- lapply(Conditions$MinFacType, function(x) MinFacList[[x]])

################################################################################

#Function to generate the loading matrix 
make_loading_matrix <- function(nFac, Ipf, Load,  MinFac, CLoad) {

  #Calculates the total amount of items based on the number of factors and how
  #how many items per factor are desired = total amount of items
  nItems <- nFac * Ipf
    #Creates a matrix of 0s with one row for every Item and one column for each 
    #factor 
    mat <- matrix(0, nrow = nItems, ncol = nFac)
    #Fills the factor columns with the loading values
    for (f in 1:nFac) {
      rows <- ((f - 1) * Ipf + 1):(f * Ipf)
      mat[rows, f] <- Load
    }
    #If statment for the inclusion of cross loadings 
    if (CLoad == TRUE) {
      #Calculating how often the factor loadings get repeated (set of 4): 
      #Item per factor divided by 4. E.g 12 Ipf/4 (1 set of loadings) = 3 reps
      nRep <- Ipf / 4
      #
      for (f in 1:nFac) {
        #Determining the factors (columns) for each iteration where the cross
        #loadings are added (l{1} in the factor(column) after the current 
        #factor(column) and l{2} in the factor(column) after the next)
        col1 <- (f %% nFac) + 1
        col2 <- ((f + 1) %% nFac) + 1
        #
        for (r in 0:(nRep - 1)) {
          #Computes the starting index for the factor loadings of each factor
          #considering the amount of items per factor 
          base <- (f - 1) * Ipf + r * 4
          #Determines in which rows the cross loadings get added 
          #(for the next factor: every 2nd item in the block of 4)
          #(for the factor after the next: every 4th item in the block of 4)
          row2 <- base + 2
          row4 <- base + 4
          #Add the cross loadings to the previous determined cells 
          mat[row2, col1] <- 0.2
          mat[row4, col2] <- -0.2
        }
      }
    }
    #Check if Minor Factors get added 
    if(all(MinFac == 0)) {
      MinFacCol <- rep(0, nItems)
      #Check if it's the weak condition 
    } else if (MinFac[1] < 0) {
      #Pulling random values from a uniform distribution for the minor factors 
      MinFacCol <- runif(nItems, min = MinFac[1], max = MinFac[2]) 
      #Runs if the minor factors are moderate  
    } else {
      #Pulling random values from a uniform distribution for the minor factors 
      #and randomly giving them either a positive or negative sign
      MinFacCol <- runif(nItems, MinFac[1], MinFac[2]) *
        sign(runif(nItems, -1, 1)) 
    }
    #Adding the minor factors in the Matrix "mat"
    mat <- cbind(mat, MinFacCol)
    
    return(mat)
} 

################################################################################

#Factor-Covarianz-Matrix
FactorCovarianzMatGen <- function(nFac, FacInCorr) {
  FacCovMatMajor <- diag(1, nFac, nFac)
  if (nFac > 1) {
  FacCovMatMajor[lower.tri(FacCovMatMajor)] <- FacInCorr 
  FacCovMatMajor[upper.tri(FacCovMatMajor)] <- FacInCorr 
  }
  
  return(FacCovMatMajor)
}

################################################################################

#Add Minor Factor to FacCovMat
AddMinFac <- function(FacCovMatMajor, nFac, nMinFac) {
  #Creates a new matrix of size (nFac+1) * (nFac+1), consisting of zero
  FacCovMat <- matrix(0, nFac+nMinFac, nFac+nMinFac)
  #Overwrites the new matrix in the space of nFac*nFac with the matrix created
  #by FactorCovarianzMatGen 
  FacCovMat[1:nFac, 1:nFac] <- FacCovMatMajor
  #Adds the Variance for the minor factor 
  FacCovMat[nFac+nMinFac , nFac+nMinFac] <- 1
  
  return(FacCovMat)
}

################################################################################

#Error-Matrix
ErrorMatrixGen <- function(nFac, Ipf, FacCovMat, mat, VarItem) {
  nItems <- nFac * Ipf
  errmat <- matrix(0,nItems, nItems)
  
  for(i in 1:nItems) {
    row_loadings <- mat[i, , drop = FALSE]
    #Calculating the error for each item by substracting the communality 
    #from 1
    errmat[i,i] <- VarItem-(row_loadings %*% FacCovMat %*% t(row_loadings))
  }
  return(errmat)
}

################################################################################

#Combines the make_loading_matrix and ErrorMatrixGen
generate_valid_loading_matrix <- function(nFac, Ipf, Load,
                                          MinFac, CLoad,
                                          FacCovMat, VarItem) {
  i <- 0
  
  repeat {
    i <- i + 1
    
    mat <- make_loading_matrix(
      nFac,
      Ipf,
      Load,
      MinFac,
      CLoad
    )
    
    errmat <- ErrorMatrixGen(
      nFac,
      Ipf,
      FacCovMat,
      mat,
      VarItem
    )
   
    if (any(diag(errmat) < 0)) {
      cat("Heywood case at iteration", i, "- retrying\n")
      next
    }
    
    return(list(
      mat = mat,
      errmat = errmat,
      n_iter = i,
      nFac = nFac
    ))
  }
}

################################################################################





