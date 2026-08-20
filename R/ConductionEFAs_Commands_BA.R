################################################################################

#Processes one simulation job by applying all retention methods and compares the 
#estimates with the number of factors used to generate the data

process_job <- function(job) {
  #Load the simulated data for the current replication
  data <- readRDS(job$file)
  
  #Match the conditoin to the corresponding information
  idx <- match(job$cond_name, Conditions$CondID)
  if (is.na(idx)) {
    stop(paste("No matching CondID:", job$cond_name))
  }
  
  cond_row <- Conditions[idx, ]
  
  #Determine the true number of factors and the total number of variables (number of factors * variabls per facto)
  target <- cond_row[["nFac"]]
  n_items <- cond_row[["nFac"]] * cond_row[["Ipf"]]
  
  #Parallel Analysis: Principal Axis Factoring; 95% AND
  #Parallel Analysis: Principal Component Analysis; 95%
  #Returns NA if an error occurs
  nFacPa <- tryCatch(
    psych::fa.parallel(
      x = data,
      fa = "both",
      n.iter = 100,
      quant = .95,
      plot = FALSE
    ),
    error = function(e) NULL
  )
  
  nFacPaPAF95 <- if(is.null(nFacPa)) {
    NA_real_ 
  } else {
      nFacPa$nfact}
  
  nFacPaPCA95 <- if(is.null(nFacPa)) {
    NA_real_
  } else {
    nFacPa$ncomp}
  
  #Sequential Model Test (Chi as in original study)
  #Returns NA if an error occurs
  nFacSMT <- tryCatch(
    as.numeric(
      EFAtools::SMT(
        x = data
      )$nfac_chi),
    error = function(e) NA_real_
  )
  
  #Hull Method: CFI
  #Returns NA if an error occurs
  if(n_items < 6) {
    nFacHullCFI <- NA_real_
  } else {
    nFacHullCFI <- tryCatch(
      suppressWarnings(
        EFAtools::HULL(
          x = data,
          method = "ML",
          gof = "CFI",
          n_datasets = 100
        )$n_fac_CFI
      ),
      error = function(e) NA_real_
    )
  }
  
  #Empirical Kaiser Criterion
  #Returns NA if an error occurs
  nFacEKC <- tryCatch( 
    as.numeric(
      EFAtools::EKC(
        x = data,
        type = "AM2019"
      )$n_factors_AM2019),
    error = function(e) NA_real_
  )
  
  #Next Eigenvalue Sufficiency Test
  #Returns NA if an error occurs
  nFacNEST <- tryCatch(
    Rnest::nest(
      .data = data,
      nreps = 100,
      method = "paf"
    )$nfactors[1,1],
    error = function(e) NA_real_
  )
  
  #Creates a list containing the estimated number of factors from each method
  estimates <- c(
    nFacEKC = nFacEKC,
    nFacHullCFI = nFacHullCFI,
    nFacNEST = nFacNEST,
    nFacPaPAF95 = nFacPaPAF95,
    nFacPaPCA95 = nFacPaPCA95,
    nFacSMT = nFacSMT
  )
  
  EstnFac <- character(length(estimates))
  names(EstnFac) <- names(estimates)
   
  #Compares the true number of factors with the estimated number of factors
  #and records whether an error occurred, or whether too few, correct, or 
  #too many factors were estimated for each method
  for(i in seq_along(estimates)) {
    x <- estimates[[i]]
    if (!is.numeric(x) ||
        length(x) != 1 ||
        is.na(x)) {
      EstnFac[i] <- "Error"
    } else if (x == target) {
      EstnFac[i] <- "Correct"
    } else if (x < target) {
      EstnFac[i] <- "Under"
    } else {
      EstnFac[i] <- "Over"
    }
  }
  
  data.frame(
    CondID = job$cond_name,
    rep = job$rep,
    method = names(estimates),
    estimate = estimates,
    result = EstnFac,
    target = target
  )
  
}

################################################################################



