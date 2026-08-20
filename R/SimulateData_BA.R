################################################################################

#Sources the script where the function used here are defined (makes this script easier to read)
source("SimulateData_Commands_BA.R", echo = FALSE)

################################################################################

#Loops the data generation process over every condition
for(cond in 1:nrow(Conditions)){
  
  #Print progress (which condition its on, in console)
  cat("Running condition:", cond, "of", nrow(Conditions), "\n")
  
  #Creates the Factor-Covariance-Matrix 
  FacCovMatMajor <- FactorCovarianzMatGen(Conditions$nFac[cond], 
                                          Conditions$FacInCorr[cond]
  )
  
  #Adds the minor factors tho the Factor-Covariance-Matrix
  FacCovMat <- AddMinFac(FacCovMatMajor, Conditions$nFac[cond], nMinFac)
  
  #Creates condition folder path
  cond_path <- file.path("SimResults", Conditions$CondID[cond])
  #Checks if the folder exists
  dir.create(cond_path, recursive = TRUE, showWarnings = FALSE)
  
  #Creates an integer (seed) for every Repetition in this condition 
  seed_rep <- sample.int(.Machine$integer.max, nRep)

  #Loops the data generation process nRep times for every condition
  for(rep in 1:nRep){
    
    #Sets the seed for the current repetition
    set.seed(seed_rep[rep])
    
    #Function, that generates the loading matrix 
    res <- generate_valid_loading_matrix(
      nFac = Conditions$nFac[cond],
      Ipf = Conditions$Ipf[cond],
      Load = Conditions$Load[[cond]],
      MinFac = Conditions$MinFac[[cond]],
      CLoad = Conditions$CLoad[cond],
      FacCovMat = FacCovMat,
      VarItem = VarItem
    )
    
    #Extract loading matrix
    mat <- res$mat
    #Extract error matrix
    errmat <- res$errmat 
    
    #Creating the covariance matrix with:
    sigma <- mat %*% FacCovMat %*% t(mat) + errmat
    
    #Pulls values from a multivariate normal distribution
    data <- rmvnorm(Conditions$nOb[cond], 
                    mean = rep(0, ncol(sigma)), 
                    sigma = sigma
                    )
    
    
    saveRDS(
      data,
      file = file.path(cond_path, sprintf("rep_%04d.rds", rep))
    )
    
    rm(mat, errmat, sigma, data)
  }
  #Clean up working memory (RAM)
  rm(FacCovMatMajor, FacCovMat)
  gc()
}

################################################################################

 