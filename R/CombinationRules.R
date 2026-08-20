################################################################################

library(tidyr)
library(knitr)
library(kableExtra)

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
  filter(!(nFac == 1 & CLoad == TRUE))


#Creates a unique identifier for each condition and adds it to the grid
Conditions$CondID <- sprintf("Cond_%04d", seq_len(nrow(Conditions)))

################################################################################
#Reads all the data containing the results of the factor retention
###The simulation was divided into 10 batches to prevent server crashes from 
##causing the loss of the entire simulation progress.
batch1 <- readRDS("/Users/niklaspfeifer/Documents/Uni/Bachelorarbeit/R/Bachelor_Thesis/ExtractionResults_Server/extraction_results_batch_1.rds")
batch2 <- readRDS("/Users/niklaspfeifer/Documents/Uni/Bachelorarbeit/R/Bachelor_Thesis/ExtractionResults_Server/extraction_results_batch_2.rds")
batch3 <- readRDS("/Users/niklaspfeifer/Documents/Uni/Bachelorarbeit/R/Bachelor_Thesis/ExtractionResults_Server/extraction_results_batch_3.rds")
batch4 <- readRDS("/Users/niklaspfeifer/Documents/Uni/Bachelorarbeit/R/Bachelor_Thesis/ExtractionResults_Server/extraction_results_batch_4.rds")
batch5 <- readRDS("/Users/niklaspfeifer/Documents/Uni/Bachelorarbeit/R/Bachelor_Thesis/ExtractionResults_Server/extraction_results_batch_5.rds")
batch6 <- readRDS("/Users/niklaspfeifer/Documents/Uni/Bachelorarbeit/R/Bachelor_Thesis/ExtractionResults_Server/extraction_results_batch_6.rds")
batch7 <- readRDS("/Users/niklaspfeifer/Documents/Uni/Bachelorarbeit/R/Bachelor_Thesis/ExtractionResults_Server/extraction_results_batch_7.rds")
batch8 <- readRDS("/Users/niklaspfeifer/Documents/Uni/Bachelorarbeit/R/Bachelor_Thesis/ExtractionResults_Server/extraction_results_batch_8.rds")
batch9 <- readRDS("/Users/niklaspfeifer/Documents/Uni/Bachelorarbeit/R/Bachelor_Thesis/ExtractionResults_Server/extraction_results_batch_9.rds")
batch10 <- readRDS("/Users/niklaspfeifer/Documents/Uni/Bachelorarbeit/R/Bachelor_Thesis/ExtractionResults_Server/extraction_results_batch_10.rds")

#Batch identifiers added to uniquely identify replications across batches,
#as each batch contains only 50 replications (10x rep 1-50 instead of 1x rep 1-500)
batch1$batch <- 1
batch2$batch <- 2
batch3$batch <- 3
batch4$batch <- 4
batch5$batch <- 5
batch6$batch <- 6
batch7$batch <- 7
batch8$batch <- 8
batch9$batch <- 9
batch10$batch <- 10

#Combines all the batches
allbatchescomb <- dplyr::bind_rows(batch1, batch2, batch3, batch4, batch5,
                               batch6, batch7, batch8, batch9, batch10)

#Renames the methods
allbatchescomb$method[allbatchescomb$method == "nFacPaPCA95"] <- "PaPCA95" #Parallel Analysis, 95th quantile cut off criterion, PCA eigenvalues
allbatchescomb$method[allbatchescomb$method == "nFacPaPAF95"] <- "PaPAF95" #Parallel Analysis, 95th quantile cut off criterion, PAF eigenvalues
allbatchescomb$method[allbatchescomb$method == "nFacEKC"] <- "EKC"#Empirical Kaiser Criterion
allbatchescomb$method[allbatchescomb$method == "nFacNEST"] <- "NEST" #Next Eigenvalue Sufficiency Test
allbatchescomb$method[allbatchescomb$method == "nFacSMT"] <- "SMT" #Sequtial Chi^2 model tests
allbatchescomb$method[allbatchescomb$method == "nFacHullCFI"] <- "Hull" #Hull method

#In "allbatches", each row represents one replication of one method under one condition
#Columns:
##CondID = Condition ID 
##rep = the replication number within each condition and batch
##method = the method to which the row belongs
##estimate = how many factors the method retained
##result = tells if the method: overextracted (Over), underextracted (Under), retained the correct number of factors (Correct), failed (Error)
##target = how many factors were used to generate data
##batch = from which batch the data comes

################################################################################

#Adds the condition details to the results be merging the two by matching the CondID
allbatchescombCond <- dplyr::left_join(
  allbatchescomb,
  Conditions,
  by = "CondID"
)

################################################################################

#Creates a vector with containing the factor retention mehtods
methods <- c("PaPCA95", "PaPAF95", "Hull", "EKC", "NEST", "SMT")

#Create all unique pairwise combinations of the methods
pairs <- combn(methods, 2, simplify = FALSE)

################################################################################

#Filter the data to observations with a sample size of 100
data_all_nOb100 <- allbatchescombCond %>%
  filter(nOb == 100
  )

#Calculate the accuracy of each factor retention method (for Table 2: Single Method row in the paper)
acc_meth_100 <- data_all_nOb100 %>%
  group_by(method) %>%
  summarise(accuracy = mean(estimate == target, na.rm = TRUE))

acc_meth_100_row <- data.frame(
  EKC = round(100 * acc_meth_100$accuracy[acc_meth_100$method == "EKC"], 0),
  Hull = round(100 * acc_meth_100$accuracy[acc_meth_100$method == "Hull"], 0),
  NEST = round(100 * acc_meth_100$accuracy[acc_meth_100$method == "NEST"], 0),
  PaPAF95 = round(100 * acc_meth_100$accuracy[acc_meth_100$method == "PaPAF95"], 0),
  PaPCA95 = round(100 * acc_meth_100$accuracy[acc_meth_100$method == "PaPCA95"], 0),
  SMT = round(100 * acc_meth_100$accuracy[acc_meth_100$method == "SMT"], 0)
)

rownames(acc_meth_100_row) <- "Single Method"


#Transforms the data in wide format to calculate the coverage and hit rates of the combination rules
data_all_nOb100_wide <- tidyr::pivot_wider(
  data_all_nOb100,
  id_cols = c(
    CondID, rep, target, nFac, batch),
  names_from = method,
  values_from = estimate
  )

#Calculate the pairwise coverage and hit rates for all combinations of methods
pair_results_100 <- do.call(rbind, 
                        lapply(pairs,
                               function(x) {
                                 m1 <- x[1]
                                 m2 <- x[2]
                                 agree <- data_all_nOb100_wide[[m1]] == 
                                   data_all_nOb100_wide[[m2]]
                                 data.frame(
                                   method1 = m1,
                                   method2 = m2,
                                   coverage_rate = mean(agree, na.rm = TRUE),
                                   n_agree = sum(agree, na.rm = TRUE),
                                   hit_rate = mean(
                                     data_all_nOb100_wide[[m1]][agree] == 
                                       data_all_nOb100_wide$target[agree],
                                     na.rm = TRUE
                                     )
                                   )}))

#Creates a sorted vector containing all method labels
methods <- sort(unique(c(pair_results_100$method1,
                         pair_results_100$method2)))

# Create empty matrix
comb_rule_tab_100 <- matrix("", nrow = length(methods), ncol = length(methods),
                            dimnames = list(methods, methods))

# Fill diagonal
diag(comb_rule_tab_100) <- "—"

# Fill upper and lower triangle with the hit and coverage rates of the methods
for(i in seq_len(nrow(pair_results_100))) {
  m1 <- pair_results_100$method1[i]
  m2 <- pair_results_100$method2[i]
  value <- sprintf("%d (%d)",
                   round(100 * pair_results_100$hit_rate[i], 0),
                   round(100 * pair_results_100$coverage_rate[i],0))
  comb_rule_tab_100[m1, m2] <- value
  comb_rule_tab_100[m2, m1] <- value
}

#Remove the values in the upper triangle (duplicates of lower) for nicer aesthetics
comb_rule_tab_100[upper.tri(comb_rule_tab_100)] <- ""

#Transform to data frame
comb_rule_tab_100 <- as.data.frame(comb_rule_tab_100)

#Add the single mehtods values to the data frame (view this table for results)
comb_rule_tab_100 <- rbind(comb_rule_tab_100, acc_meth_100_row)

#Create the LaTeX code for the table (needs to be adjusted in LaTeX for the same design)
comb_rule_tab_100 %>%
  kable(
    format = "latex",
    booktabs = TRUE,
    caption = "Pairwise agreement between factor retention methods.",
    align = "lcccccc"
  ) %>%
  kable_styling(latex_options = c("hold_position"))

#Sums up, how many times each method failed to retain factors in the sample size 100 conditions
sum(is.na(data_all_nOb100_wide[["Hull"]])) #9000
sum(is.na(data_all_nOb100_wide[["EKC"]]))
sum(is.na(data_all_nOb100_wide[["PaPCA95"]]))
sum(is.na(data_all_nOb100_wide[["PaPAF95"]]))
sum(is.na(data_all_nOb100_wide[["SMT"]])) #834
sum(is.na(data_all_nOb100_wide[["NEST"]]))

################################################################################

#Does the same as the code before, only for sample sizes of 500 & 1000 combined
data_all_nObBig <- allbatchescombCond %>%
  filter(nOb != 100
  )

acc_meth_Big <- data_all_nObBig %>%
  group_by(method) %>%
  summarise(accuracy = mean(estimate == target, na.rm = TRUE))

acc_meth_Big_row <- data.frame(
  EKC = round(100 * acc_meth_Big$accuracy[acc_meth_Big$method == "EKC"], 0),
  Hull = round(100 * acc_meth_Big$accuracy[acc_meth_Big$method == "Hull"], 0),
  NEST = round(100 * acc_meth_Big$accuracy[acc_meth_Big$method == "NEST"], 0),
  PaPAF95 = round(100 * acc_meth_Big$accuracy[acc_meth_Big$method == "PaPAF95"], 0),
  PaPCA95 = round(100 * acc_meth_Big$accuracy[acc_meth_Big$method == "PaPCA95"], 0),
  SMT = round(100 * acc_meth_Big$accuracy[acc_meth_Big$method == "SMT"], 0)
)

rownames(acc_meth_Big_row) <- "Single Method"

data_all_nObBig_wide <- tidyr::pivot_wider(
  data_all_nObBig,
  id_cols = c(
    CondID, rep, target, nFac, batch),
  names_from = method,
  values_from = estimate
)

pair_results_Big <- do.call(rbind, 
                        lapply(pairs,
                               function(x) {
                                 m1 <- x[1]
                                 m2 <- x[2]
                                 agree <- data_all_nObBig_wide[[m1]] == 
                                   data_all_nObBig_wide[[m2]]
                                 data.frame(
                                   method1 = m1,
                                   method2 = m2,
                                   coverage_rate = mean(agree, na.rm = TRUE),
                                   n_agree = sum(agree, na.rm = TRUE),
                                   hit_rate = mean(
                                     data_all_nObBig_wide[[m1]][agree] == 
                                       data_all_nObBig_wide$target[agree],
                                     na.rm = TRUE
                                   )
                                 )}))

methods <- sort(unique(c(pair_results_Big$method1,
                         pair_results_Big$method2)))

# Create empty matrix
comb_rule_tab_Big <- matrix("", nrow = length(methods), ncol = length(methods),
                            dimnames = list(methods, methods))

# Fill diagonal
diag(comb_rule_tab_Big) <- "—"

# Fill upper and lower triangle
for(i in seq_len(nrow(pair_results_Big))) {
  m1 <- pair_results_Big$method1[i]
  m2 <- pair_results_Big$method2[i]
  value <- sprintf("%d (%d)",
                   round(100 * pair_results_Big$hit_rate[i], 0),
                   round(100 * pair_results_Big$coverage_rate[i],0))
  comb_rule_tab_Big[m1, m2] <- value
  comb_rule_tab_Big[m2, m1] <- value
}

comb_rule_tab_Big[upper.tri(comb_rule_tab_Big)] <- ""

comb_rule_tab_Big <- as.data.frame(comb_rule_tab_Big)

comb_rule_tab_Big <- rbind(comb_rule_tab_Big, acc_meth_Big_row)

comb_rule_tab_Big %>%
  kable(
    format = "latex",
    booktabs = TRUE,
    caption = "Pairwise agreement between factor retention methods.",
    align = "lcccccc"
  ) %>%
  kable_styling(latex_options = c("hold_position"))


sum(is.na(data_all_nObBig_wide[["Hull"]])) #9000
sum(is.na(data_all_nObBig_wide[["EKC"]]))
sum(is.na(data_all_nObBig_wide[["PaPCA95"]]))
sum(is.na(data_all_nObBig_wide[["PaPAF95"]]))
sum(is.na(data_all_nObBig_wide[["SMT"]])) #505
sum(is.na(data_all_nObBig_wide[["NEST"]]))

################################################################################

