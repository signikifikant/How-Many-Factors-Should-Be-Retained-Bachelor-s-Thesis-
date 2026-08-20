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

################################################################################

#Creates the Conditions grid 
ConditionsID <- expand.grid(
  nOb = c(100, 500, 1000),
  nFac = c(1, 3, 5),
  FacInCorr = c(0, 0.50, 0.75),
  Ipf = c(4, 8, 12),
  LoadType = names(LoadList),
  MinFacType = names(MinFacList),
  CLoad = c(TRUE, FALSE),
  stringsAsFactors = FALSE
) %>%
  filter(!(nFac == 1 & CLoad == TRUE))

################################################################################

#Assigns a unique identifier to every simulation condition
##sprintf("Cond_%04d"): d = integer, 4 = width of 4 digits, 
##0 = pad with zeroes on the left
ConditionsID$CondID <- sprintf("Cond_%04d", seq_len(nrow(ConditionsID)))

################################################################################

#Creates the main directory in which all simulation results will be stored
dir.create("SimResults", showWarnings = FALSE)

################################################################################

#Saves the complete condition table so that condition IDs can later be machted
#back to their parameter values 
saveRDS(ConditionsID, file.path("SimResults", "ConditionsID.rds"))

################################################################################

#Creates one folder for each simulation condition
for(i in seq_len(nrow(ConditionsID))) {
  dir.create(
    file.path("SimResults", ConditionsID$CondID[i]),
    recursive = TRUE,
    showWarnings = FALSE
  )
}

################################################################################

#Check
#Display the total number of condition folders created
cat("Created", nrow(ConditionsID), "condition folders.\n")

################################################################################

#Reads the saved condition table in r to verify that all conditions were 
#created correctly 
ConditionsIDTable <- readRDS("SimResults/ConditionsID.rds")
print(ConditionsIDTable)

################################################################################

#Creates a folder for the results of the Extraction
dir.create("ExtractionResults", showWarnings = FALSE)

################################################################################
