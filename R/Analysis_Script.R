################################################################################

#Loads the necessary packages
library(emmeans)
library(car)
library(effectsize)
library(dplyr)
library(ggplot2)
library(xtable)
library(patchwork)
library(grid)
library(cowplot)

################################################################################

#Creates the condition grid 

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
allbatches <- dplyr::bind_rows(batch1, batch2, batch3, batch4, batch5,
                               batch6, batch7, batch8, batch9, batch10)

#Renames the methods
allbatches$method[allbatches$method == "nFacPaPCA95"] <- "PaPCA95" #Parallel Analysis, 95th quantile cut off criterion, PCA eigenvalues
allbatches$method[allbatches$method == "nFacPaPAF95"] <- "PaEFA95" #Parallel Analysis, 95th quantile cut off criterion, PAF eigenvalues
allbatches$method[allbatches$method == "nFacNEST"] <- "NEST" #Next Eigenvalue Sufficiency Test
allbatches$method[allbatches$method == "nFacEKC"] <- "EKC" #Empirical Kaiser Criterion
allbatches$method[allbatches$method == "nFacSMT"] <- "SMT" #Sequtial Chi^2 model tests
allbatches$method[allbatches$method == "nFacHullCFI"] <- "Hull" #Hull method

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
################################################################################
################################################################################

##Adds the condition details to the results be merging the two by matching the CondID
#allbatches_acc <- allbatches %>%
#  group_by(CondID, method) %>%
#  summarise(
#    correct = sum(result == "Correct"),
#    incorrect = sum(result != "Correct"),
#    acc = mean(result ==  "Correct"),
#    .groups = "drop"
#  )

#Add condition information (nOb, nFac, FacInCorr, Ipf, LoadType, MinFacType, CLoad)
allbatchesCond <- dplyr::left_join(
  allbatches,
  Conditions,
  by = "CondID"
)



################################################################################
################################################################################
################################################################################

#The following sections filter the data to create the plots
##Section 1: Unidimensional models
##Section 2: Multidimensional models with orthogonal factors
##Section 3: Multidimensional models with correlated factors
##Section 4: Models with no, weak, and moderate minor factors

#Sections 1–3 are further divided by the number of variables per factor
#Section 3 is additionally divided by factor intercorrelations of .50 and .75
#Section 4 is divided by model type, corresponding to Sections 1–3


#Not all calculations conducted during the analysis are included here,
#as including them would make the script less structured and even harder to follow :p

#Additional variables can be added to group_by() to examine the influence
#of other simulation parameters, such as cross-loadings (CLoad) or loading magnitude (LoadType)

##acc_bias_example <- data_example4 %>%
##group_by(method, nOb) %>%
##  summarise(
##    acc = mean(result ==  "Correct"),
##    overextraction = mean(result == "Over"),
##    underextraction = mean(result == "Under"),
##    error = mean(result == "Error"),
##    .groups = "drop"
##  )

################################################################################
################################################################################

#Unidimensional

################################################################################

#Filter the data to retain unidimensional conditions with no minor factors
#and 4 indicators per factor
data_uni_Ipf4 <- allbatchesCond %>%
  filter(nFac == "1",
         MinFacType == "K",
         Ipf == "4"
         )

#Calculate accuracy, overextraction, underextraction, and error rates for each
#factor retention method and sample size
acc_bias_uni_Ipf4 <- data_uni_Ipf4 %>%
  group_by(method, nOb) %>%
  summarise(
    acc = mean(result ==  "Correct"),
    overextraction = mean(result == "Over"),
    underextraction = mean(result == "Under"),
    error = mean(result == "Error"),
    .groups = "drop"
  )

#Creates the plot 
plot_uni_Ipf4 <- acc_bias_uni_Ipf4 %>%
  ggplot(aes(x = nOb, y = acc, 
             linetype = method,
             group = method)) +
  geom_line() +
  geom_point() +
  labs(
    title = "4 Variables",
    x = "Observations",
    y = "Accuracy"
  ) +
  scale_x_continuous(breaks = c(100, 500, 1000)) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.2),
    limits = c(0,1)
    ) +
  theme(
    plot.title = element_text(hjust = 0.5)
  ) 


print(plot_uni_Ipf4)

#Save the plot
ggsave(
  filename = 
    "/Users/niklaspfeifer/Documents/Uni/Bachelorarbeit/R/Bachelor_Thesis/Plots/plot_uni_Ipf4.pdf",
  plot = plot_uni_Ipf4,
)

################################################################################

#Filter the Data so thats only Conditions with one factor and no minor factors remain
#8Ipf
data_uni_Ipf8 <- allbatchesCond %>%
  filter(nFac == "1",
         MinFacType == "K",
         Ipf == "8"
  )

#Calculate accuracy, overextraction, underextraction, and error rates for each
#factor retention method and sample size
acc_bias_uni_Ipf8 <- data_uni_Ipf8 %>%
  group_by(method, nOb) %>%
  summarise(
    acc = mean(result ==  "Correct"),
    overextraction = mean(result == "Over"),
    underextraction = mean(result == "Under"),
    error = mean(result == "Error"),
    .groups = "drop"
  )

#Creates the plot 
plot_uni_Ipf8 <- acc_bias_uni_Ipf8 %>%
  ggplot(aes(x = nOb, y = acc, 
             linetype = method,
             group = method)) +
  geom_line() +
  geom_point() +
  labs(
    title = "8 Variables",
    x = "Observations",
    y = "Accuracy"
  ) +
  scale_x_continuous(breaks = c(100, 500, 1000)) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.2),
    limits = c(0,1)
  ) +
  theme(
    plot.title = element_text(hjust = 0.5)
  )

print(plot_uni_Ipf8)

ggsave(
  filename = 
    "/Users/niklaspfeifer/Documents/Uni/Bachelorarbeit/R/Bachelor_Thesis/Plots/plot_uni_Ipf8.pdf",
  plot = plot_uni_Ipf8,
  )

################################################################################

#Filter the Data so thats only Conditions with one factor and no minor factors remain
#12Ipf
data_uni_Ipf12 <- allbatchesCond %>%
  filter(nFac == "1",
         MinFacType == "K",
         Ipf == "12"
  )

#Calculate accuracy, overextraction, underextraction, and error rates for each
#factor retention method and sample size
acc_bias_uni_Ipf12 <- data_uni_Ipf12 %>%
  group_by(method, nOb) %>%
  summarise(
    acc = mean(result ==  "Correct"),
    overextraction = mean(result == "Over"),
    underextraction = mean(result == "Under"),
    error = mean(result == "Error"),
    .groups = "drop"
  )

#Creates the plot 
plot_uni_Ipf12 <- acc_bias_uni_Ipf12 %>%
  ggplot(aes(x = nOb, y = acc, 
             linetype = method,
             group = method)) +
  geom_line() +
  geom_point() +
  labs(
    title = "12 Variables",
    x = "Observations",
    y = "Accuracy"
  ) +
  scale_x_continuous(breaks = c(100, 500, 1000)) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.2),
    limits = c(0,1)
  ) +
  theme(
    plot.title = element_text(hjust = 0.5)
  )

print(plot_uni_Ipf12)

ggsave(
  filename = 
    "/Users/niklaspfeifer/Documents/Uni/Bachelorarbeit/R/Bachelor_Thesis/Plots/plot_uni_Ipf12.pdf",
  plot = plot_uni_Ipf12,
)

################################################################################

#Adjust the indicidual plots and combine them into a single figure

plot_uni_Ipf4 <- plot_uni_Ipf4 + theme(aspect.ratio = 1.5, legend.position = "none")
plot_uni_Ipf8 <- plot_uni_Ipf8 + theme(aspect.ratio = 1.5, legend.position = "none")
plot_uni_Ipf12 <- plot_uni_Ipf12 + theme(aspect.ratio = 1.5, legend.position = "none")

plots_uni <- plot_uni_Ipf4 + plot_uni_Ipf8 + plot_uni_Ipf12 +
  plot_layout(ncol = 3)

print(plots_uni)

ggsave(
  filename = 
    "/Users/niklaspfeifer/Documents/Uni/Bachelorarbeit/R/Bachelor_Thesis/Plots/plots_uni.pdf",
  plot = plots_uni,
)

################################################################################
################################################################################
################################################################################

#Multiple orthogonal

################################################################################

#Filter the Data so thats only Conditions with multiple uncorrelated factors 
#and no minor factors remain for 4 Ipf
data_multi_org_Ipf4 <- allbatchesCond %>%
  filter(FacInCorr == "0",
         nFac != "1",
         MinFacType == "K",
         Ipf == "4"
         )

#Calculate accuracy, overextraction, underextraction, and error rates for each
#factor retention method and sample size
acc_bias_multi_org_Ipf4 <- data_multi_org_Ipf4 %>%
  group_by(method, nOb) %>%
  summarise(
    acc = mean(result ==  "Correct"),
    overextraction = mean(result == "Over"),
    underextraction = mean(result == "Under"),
    error = mean(result == "Error"),
    .groups = "drop"
  )

#Creates the plot
plot_org_Ipf4 <- acc_bias_multi_org_Ipf4 %>%
  ggplot(aes(x = nOb, y = acc, 
             linetype = method,
             group = method)) +
  geom_line() +
  geom_point() +
  labs(
    title = "4 Variables",
    x = "Observations",
    y = "Accuracy"
  ) +
  scale_x_continuous(breaks = c(100, 500, 1000)) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.2),
    limits = c(0,1)
  ) +
  theme(
    plot.title = element_text(hjust = 0.5)
  )

print(plot_org_Ipf4)

ggsave(
  filename = 
    "/Users/niklaspfeifer/Documents/Uni/Bachelorarbeit/R/Bachelor_Thesis/Plots/plot_org_Ipf4.pdf",
  plot = plot_org_Ipf4,
)

################################################################################

#Filter the Data so thats only Conditions with multiple uncorrelated factors 
#and no minor factors remain for 4 Ipf
data_multi_org_Ipf8 <- allbatchesCond %>%
  filter(FacInCorr == "0",
         nFac != "1",
         MinFacType == "K",
         Ipf == "8"
  )


#Calculate accuracy, overextraction, underextraction, and error rates for each
#factor retention method and sample size
acc_bias_multi_org_Ipf8 <- data_multi_org_Ipf8 %>%
  group_by(method, nOb) %>%
  summarise(
    acc = mean(result ==  "Correct"),
    overextraction = mean(result == "Over"),
    underextraction = mean(result == "Under"),
    error = mean(result == "Error"),
    .groups = "drop"
  )

#Creates the plot
plot_org_Ipf8 <- acc_bias_multi_org_Ipf8 %>%
  ggplot(aes(x = nOb, y = acc, 
             linetype = method,
             group = method)) +
  geom_line() +
  geom_point() +
  labs(
    title = "8 Variables",
    x = "Observations",
    y = "Accuracy"
  ) +
  scale_x_continuous(breaks = c(100, 500, 1000)) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.2),
    limits = c(0,1)
  ) +
  theme(
    plot.title = element_text(hjust = 0.5)
  )

print(plot_org_Ipf8)

ggsave(
  filename = 
    "/Users/niklaspfeifer/Documents/Uni/Bachelorarbeit/R/Bachelor_Thesis/Plots/plot_org_Ipf8.pdf",
  plot = plot_org_Ipf8,
)

################################################################################

#Filter the Data so thats only Conditions with multiple uncorrelated factors 
#and no minor factors remain for 4 Ipf
data_multi_org_Ipf12 <- allbatchesCond %>%
  filter(FacInCorr == "0",
         nFac != "1",
         MinFacType == "K",
         Ipf == "12"
  )

#Calculate accuracy, overextraction, underextraction, and error rates for each
#factor retention method and sample size
acc_bias_multi_org_Ipf12 <- data_multi_org_Ipf12 %>%
  group_by(method, nOb) %>%
  summarise(
    acc = mean(result ==  "Correct"),
    overextraction = mean(result == "Over"),
    underextraction = mean(result == "Under"),
    error = mean(result == "Error"),
    .groups = "drop"
  )


#Creates the plot
plot_org_Ipf12 <- acc_bias_multi_org_Ipf12 %>%
  ggplot(aes(x = nOb, y = acc, 
             linetype = method,
             group = method)) +
  geom_line() +
  geom_point() +
  labs(
    title = "12 Variables",
    x = "Observations",
    y = "Accuracy"
  ) +
  scale_x_continuous(breaks = c(100, 500, 1000)) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.2),
    limits = c(0,1)
  ) +
  theme(
    plot.title = element_text(hjust = 0.5)
  )

print(plot_org_Ipf12)

ggsave(
  filename = 
    "/Users/niklaspfeifer/Documents/Uni/Bachelorarbeit/R/Bachelor_Thesis/Plots/plot_org_Ipf12.pdf",
  plot = plot_org_Ipf12,
)

################################################################################

#Adjust the individual plots and combine them into a single figure

plot_org_Ipf4 <- plot_org_Ipf4 + theme(aspect.ratio = 1.5, legend.position = "none")
plot_org_Ipf8 <- plot_org_Ipf8 + theme(aspect.ratio = 1.5, legend.position = "none")
plot_org_Ipf12 <- plot_org_Ipf12 + theme(aspect.ratio = 1.5, legend.position = "none")


plots_org <- plot_org_Ipf4 + plot_org_Ipf8 + plot_org_Ipf12 +
  plot_layout(ncol = 3)

print(plots_org)

ggsave(
  filename = 
    "/Users/niklaspfeifer/Documents/Uni/Bachelorarbeit/R/Bachelor_Thesis/Plots/plots_org.pdf",
  plot = plots_org,
)

################################################################################
################################################################################
################################################################################

#Multiple correlated

################################################################################

#Filter the Data so thats only Conditions with multiple correlated factors 
#and no minor factors remain with 4 Ipf and FacInCorr 0.5
data_corr_4Ipf_0.5FacInCorr <- allbatchesCond %>%
  filter(FacInCorr == "0.5",
         nFac != "1",
         MinFacType == "K",
         Ipf == "4"
  )

#Calculate accuracy, overextraction, underextraction, and error rates for each
#factor retention method and sample size
acc_bias_corr_4Ipf_0.5FacIncorr <- data_corr_4Ipf_0.5FacInCorr %>%
  group_by(method, nOb) %>%
  summarise(
    acc = mean(result ==  "Correct"),
    overextraction = mean(result == "Over"),
    underextraction = mean(result == "Under"),
    error = mean(result == "Error"),
    .groups = "drop"
  )

#Creates the plot
plot_corr_Ipf4_FacInCorr0.5 <- acc_bias_corr_4Ipf_0.5FacIncorr %>%
  ggplot(aes(x = nOb, y = acc, 
             linetype = method,
             group = method)) +
  geom_line() +
  geom_point() +
  labs(
    title = "4 Variables",
    x = "Observations",
    y = "Accuracy"
  ) +
  scale_x_continuous(breaks = c(100, 500, 1000)) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.2),
    limits = c(0,1)
  ) +
  theme(
    plot.title = element_text(size = 12, hjust = 0.5),
    axis.title.x = element_text(size = 10),
    axis.title.y = element_text(size = 10)
  )

print(plot_corr_Ipf4_FacInCorr0.5)

ggsave(
  filename = 
    "/Users/niklaspfeifer/Documents/Uni/Bachelorarbeit/R/Bachelor_Thesis/Plots/plot_corr_Ipf4_FacInCorr0.5.pdf",
  plot = plot_corr_Ipf4_FacInCorr0.5,
)

################################################################################

#Filter the Data so thats only Conditions with multiple correlated factors 
#and no minor factors remain with 8 Ipf and FacInCorr 0.5
data_corr_8Ipf_0.5FacInCorr <- allbatchesCond %>%
  filter(FacInCorr == "0.5",
         nFac != "1",
         MinFacType == "K",
         Ipf == "8"
  )

#Calculate accuracy, overextraction, underextraction, and error rates for each
#factor retention method and sample size
acc_bias_corr_8Ipf_0.5FacIncorr <- data_corr_8Ipf_0.5FacInCorr %>%
  group_by(method, nOb) %>%
  summarise(
    acc = mean(result ==  "Correct"),
    overextraction = mean(result == "Over"),
    underextraction = mean(result == "Under"),
    error = mean(result == "Error"),
    .groups = "drop"
  )

#Creates the plot
plot_corr_Ipf8_FacInCorr0.5 <- acc_bias_corr_8Ipf_0.5FacIncorr %>%
  ggplot(aes(x = nOb, y = acc, 
             linetype = method,
             group = method)) +
  geom_line() +
  geom_point() +
  labs(
    title = "8 Variables",
    x = "Observations",
    y = "Accuracy"
  ) +
  scale_x_continuous(breaks = c(100, 500, 1000)) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.2),
    limits = c(0,1)
  ) +
  theme(
    plot.title = element_text(size = 12, hjust = 0.5),
    axis.title.x = element_text(size = 10),
    axis.title.y = element_text(size = 10)
  )

print(plot_corr_Ipf8_FacInCorr0.5)

ggsave(
  filename = 
    "/Users/niklaspfeifer/Documents/Uni/Bachelorarbeit/R/Bachelor_Thesis/Plots/plot_corr_Ipf8_FacInCorr0.5.pdf",
  plot = plot_corr_Ipf8_FacInCorr0.5,
)

################################################################################
#Filter the Data so thats only Conditions with multiple correlated factors 
#and no minor factors remain with 4 Ipf and FacInCorr 0.5
data_corr_12Ipf_0.5FacInCorr <- allbatchesCond %>%
  filter(FacInCorr == "0.5",
         nFac != "1",
         MinFacType == "K",
         Ipf == "12"
  )

#Calculate accuracy, overextraction, underextraction, and error rates for each
#factor retention method and sample size
acc_bias_corr_12Ipf_0.5FacIncorr <- data_corr_12Ipf_0.5FacInCorr %>%
  group_by(method, nOb) %>%
  summarise(
    acc = mean(result ==  "Correct"),
    overextraction = mean(result == "Over"),
    underextraction = mean(result == "Under"),
    error = mean(result == "Error"),
    .groups = "drop"
  )

#Creates the plot
plot_corr_Ipf12_FacInCorr0.5 <- acc_bias_corr_12Ipf_0.5FacIncorr %>%
  ggplot(aes(x = nOb, y = acc, 
             linetype = method,
             group = method)) +
  geom_line() +
  geom_point() +
  labs(
    title = "12 Variables",
    x = "Observations",
    y = "Accuracy"
  ) +
  scale_x_continuous(breaks = c(100, 500, 1000)) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.2),
    limits = c(0,1)
  ) +
  theme(
    plot.title = element_text(size = 12, hjust = 0.5),
    axis.title.x = element_text(size = 10),
    axis.title.y = element_text(size = 10)
  )

print(plot_corr_Ipf12_FacInCorr0.5)

ggsave(
  filename = 
    "/Users/niklaspfeifer/Documents/Uni/Bachelorarbeit/R/Bachelor_Thesis/Plots/plot_corr_Ipf12_FacInCorr0.5.pdf",
  plot = plot_corr_Ipf12_FacInCorr0.5,
)

################################################################################
################################################################################

#Filter the Data so thats only Conditions with multiple correlated factors 
#and no minor factors remain with 4 Ipf and FacInCorr 0.75
data_corr_4Ipf_0.75FacInCorr <- allbatchesCond %>%
  filter(FacInCorr == "0.75",
         nFac != "1",
         MinFacType == "K",
         Ipf == "4"
  )

#Calculate accuracy, overextraction, underextraction, and error rates for each
#factor retention method and sample size
acc_bias_corr_4Ipf_0.75FacIncorr <- data_corr_4Ipf_0.75FacInCorr %>%
  group_by(method, nOb) %>%
  summarise(
    acc = mean(result ==  "Correct"),
    overextraction = mean(result == "Over"),
    underextraction = mean(result == "Under"),
    error = mean(result == "Error"),
    .groups = "drop"
  )

#Creates the plot
plot_corr_Ipf4_FacInCorr0.75 <- acc_bias_corr_4Ipf_0.75FacIncorr %>%
  ggplot(aes(x = nOb, y = acc, 
             linetype = method,
             group = method)) +
  geom_line() +
  geom_point() +
  labs(
    title = "4 Variables",
    x = "Observations",
    y = "Accuracy"
  ) +
  scale_x_continuous(breaks = c(100, 500, 1000)) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.2),
    limits = c(0,1)
  ) +
  theme(
    plot.title = element_text(size = 12, hjust = 0.5),
    axis.title.x = element_text(size = 10),
    axis.title.y = element_text(size = 10)
  )

print(plot_corr_Ipf4_FacInCorr0.75)

ggsave(
  filename = 
    "/Users/niklaspfeifer/Documents/Uni/Bachelorarbeit/R/Bachelor_Thesis/Plots/plot_corr_Ipf4_FacInCorr0.75.pdf",
  plot = plot_corr_Ipf4_FacInCorr0.75,
)

################################################################################

#Filter the Data so thats only Conditions with multiple correlated factors 
#and no minor factors remain with 8 Ipf and FacInCorr 0.75
data_corr_8Ipf_0.75FacInCorr <- allbatchesCond %>%
  filter(FacInCorr == "0.75",
         nFac != "1",
         MinFacType == "K",
         Ipf == "8"
  )

#Calculate accuracy, overextraction, underextraction, and error rates for each
#factor retention method and sample size
acc_bias_corr_8Ipf_0.75FacIncorr <- data_corr_8Ipf_0.75FacInCorr %>%
  group_by(method, nOb) %>%
  summarise(
    acc = mean(result ==  "Correct"),
    overextraction = mean(result == "Over"),
    underextraction = mean(result == "Under"),
    error = mean(result == "Error"),
    .groups = "drop"
  )

#Creates the plot
plot_corr_Ipf8_FacInCorr0.75 <- acc_bias_corr_8Ipf_0.75FacIncorr %>%
  ggplot(aes(x = nOb, y = acc, 
             linetype = method,
             group = method)) +
  geom_line() +
  geom_point() +
  labs(
    title = "8 Variables",
    x = "Observations",
    y = "Accuracy"
  ) +
  scale_x_continuous(breaks = c(100, 500, 1000)) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.2),
    limits = c(0,1)
  ) +
  theme(
    plot.title = element_text(size = 12, hjust = 0.5),
    axis.title.x = element_text(size = 10),
    axis.title.y = element_text(size = 10)
  )

print(plot_corr_Ipf8_FacInCorr0.75)

ggsave(
  filename = 
    "/Users/niklaspfeifer/Documents/Uni/Bachelorarbeit/R/Bachelor_Thesis/Plots/plot_corr_Ipf8_FacInCorr0.75.pdf",
  plot = plot_corr_Ipf8_FacInCorr0.75,
)

################################################################################

#Filter the Data so thats only Conditions with multiple correlated factors 
#and no minor factors remain with 12 Ipf and FacInCorr 0.75
data_corr_12Ipf_0.75FacInCorr <- allbatchesCond %>%
  filter(FacInCorr == "0.75",
         nFac != "1",
         MinFacType == "K",
         Ipf == "12"
  )

#Calculate accuracy, overextraction, underextraction, and error rates for each
#factor retention method and sample size
acc_bias_corr_12Ipf_0.75FacIncorr <- data_corr_12Ipf_0.75FacInCorr %>%
  group_by(method, nOb) %>%
  summarise(
    acc = mean(result ==  "Correct"),
    overextraction = mean(result == "Over"),
    underextraction = mean(result == "Under"),
    error = mean(result == "Error"),
    .groups = "drop"
  )

#Creates the plot
plot_corr_Ipf12_FacInCorr0.75 <- acc_bias_corr_12Ipf_0.75FacIncorr %>%
  ggplot(aes(x = nOb, y = acc, 
             linetype = method,
             group = method)) +
  geom_line() +
  geom_point() +
  labs(
    title = "12 Variables",
    x = "Observations",
    y = "Accuracy"
  ) +
  scale_x_continuous(breaks = c(100, 500, 1000)) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.2),
    limits = c(0,1)
  ) +
  theme(
    plot.title = element_text(size = 12, hjust = 0.5),
    axis.title.x = element_text(size = 10),
    axis.title.y = element_text(size = 10)
  )

print(plot_corr_Ipf12_FacInCorr0.75)

ggsave(
  filename = 
    "/Users/niklaspfeifer/Documents/Uni/Bachelorarbeit/R/Bachelor_Thesis/Plots/plot_corr_Ipf12_FacInCorr0.75.pdf",
  plot = plot_corr_Ipf12_FacInCorr0.75,
)

################################################################################

#Adjust the individual plots and combine them into a single figure
#The figure includes to rows of plots, one for factor intercorrelation .5 and for .75

plot_corr_Ipf4_FacInCorr0.5 <- plot_corr_Ipf4_FacInCorr0.5 + theme(aspect.ratio = 1.5, legend.position = "none")
plot_corr_Ipf8_FacInCorr0.5 <- plot_corr_Ipf8_FacInCorr0.5 + theme(aspect.ratio = 1.5, legend.position = "none")
plot_corr_Ipf12_FacInCorr0.5 <- plot_corr_Ipf12_FacInCorr0.5 + theme(aspect.ratio = 1.5, legend.position = "none")

plot_corr_Ipf4_FacInCorr0.75 <- plot_corr_Ipf4_FacInCorr0.75 + theme(aspect.ratio = 1.5, legend.position = "none")
plot_corr_Ipf8_FacInCorr0.75 <- plot_corr_Ipf8_FacInCorr0.75 + theme(aspect.ratio = 1.5, legend.position = "none")
plot_corr_Ipf12_FacInCorr0.75 <- plot_corr_Ipf12_FacInCorr0.75 + theme(aspect.ratio = 1.5, legend.position = "none")


label05 <- wrap_elements(
  grid::textGrob("Intercorrelation = .50", rot = 270,
                 x = unit(0.15, "npc"),
                 gp = gpar(fontsize = 12))
)

label075 <- wrap_elements(
  grid::textGrob("Intercorrelation = .75", rot = 270,
                 x = unit(0.15, "npc"),
                 gp = gpar(fontsize = 12))
)



row05 <- (plot_corr_Ipf4_FacInCorr0.5 |
            plot_corr_Ipf8_FacInCorr0.5 |
            plot_corr_Ipf12_FacInCorr0.5 |
            label05) 

row075 <- (plot_corr_Ipf4_FacInCorr0.75 |
             plot_corr_Ipf8_FacInCorr0.75 |
             plot_corr_Ipf12_FacInCorr0.75 |
             label075)  


plots_corr <- (row05 / row075) +
  plot_layout(
    widths = c(1, 1, 1, 0.01),
    heights = c(1, 1)
  )

print(plots_corr)

ggsave(
  filename = 
    "/Users/niklaspfeifer/Documents/Uni/Bachelorarbeit/R/Bachelor_Thesis/Plots/plots_corr.pdf",
  plot = plots_corr,
  height = 5.5
)

################################################################################
################################################################################
################################################################################

#No Minor factors

################################################################################

#Filter the Data so thats only Conditions with no Minor Factors remain and 1 factor
data_uni_MinFacK <- allbatchesCond %>%
  filter(
         MinFacType == "K",
         nFac == "1",
         FacInCorr == "0"
  ) %>% filter(!(method == "Hull" & Ipf == "4"))

#Calculate accuracy, overextraction, underextraction, and error rates for each
#factor retention method and sample size
acc_bias_uni_MinFacK <- data_uni_MinFacK %>%
  group_by(method, nOb) %>%
  summarise(
    acc = mean(result ==  "Correct"),
    overextraction = mean(result == "Over"),
    underextraction = mean(result == "Under"),
    error = mean(result == "Error"),
    .groups = "drop"
  )

#Creates the plot
plot_uni_MinFacK <- acc_bias_uni_MinFacK %>%
  ggplot(aes(x = nOb, y = acc, 
             linetype = method,
             group = method)) +
  geom_line() +
  geom_point() +
  labs(
    title = "Unidimensional",
    x = "Observations",
    y = "Accuracy"
  ) +
  scale_x_continuous(breaks = c(100, 500, 1000)) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.2),
    limits = c(0,1)
  ) +
  theme(
    plot.title = element_text(size = 10, hjust = 0.5),
    axis.title.x = element_text(size = 8),
    axis.title.y = element_text(size = 8)
  )

print(plot_uni_MinFacK)

ggsave(
  filename = 
    "/Users/niklaspfeifer/Documents/Uni/Bachelorarbeit/R/Bachelor_Thesis/Plots/plot_uni_MinFacK.pdf",
  plot = plot_uni_MinFacK,
)

################################################################################

#Filter the Data so thats only Conditions with no Minor Factors remain and
#multiple orthogonal factors
data_org_MinFacK <- allbatchesCond %>%
  filter(
    MinFacType == "K",
    nFac != "1",
    FacInCorr == "0"
  )

#Calculate accuracy, overextraction, underextraction, and error rates for each
#factor retention method and sample size
acc_bias_org_MinFacK <- data_org_MinFacK %>%
  group_by(method, nOb) %>%
  summarise(
    acc = mean(result ==  "Correct"),
    overextraction = mean(result == "Over"),
    underextraction = mean(result == "Under"),
    error = mean(result == "Error"),
    .groups = "drop"
  )

#Creates the plot
plot_org_MinFacK <- acc_bias_org_MinFacK %>%
  ggplot(aes(x = nOb, y = acc, 
             linetype = method,
             group = method)) +
  geom_line() +
  geom_point() +
  labs(
    title = "Orthogonal",
    x = "Observations",
    y = "Accuracy"
  ) +
  scale_x_continuous(breaks = c(100, 500, 1000)) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.2),
    limits = c(0,1)
  ) +
  theme(
    plot.title = element_text(size = 10, hjust = 0.5),
    axis.title.x = element_text(size = 8),
    axis.title.y = element_text(size = 8)
  )

print(plot_org_MinFacK)

ggsave(
  filename = 
    "/Users/niklaspfeifer/Documents/Uni/Bachelorarbeit/R/Bachelor_Thesis/Plots/plot_org_MinFacK.pdf",
  plot = plot_org_MinFacK,
)

################################################################################

#Filter the Data so thats only Conditions with no Minor Factors remain and
#multiple correlated factors
data_corr_MinFacK <- allbatchesCond %>%
  filter(
    MinFacType == "K",
    nFac != "1",
    FacInCorr != "0"
  )

#Calculate accuracy, overextraction, underextraction, and error rates for each
#factor retention method and sample size
acc_bias_corr_MinFacK <- data_corr_MinFacK %>%
  group_by(method, nOb) %>%
  summarise(
    acc = mean(result ==  "Correct"),
    overextraction = mean(result == "Over"),
    underextraction = mean(result == "Under"),
    error = mean(result == "Error"),
    .groups = "drop"
  )

#Creates the plot
plot_corr_MinFacK <- acc_bias_corr_MinFacK %>%
  ggplot(aes(x = nOb, y = acc, 
             linetype = method,
             group = method)) +
  geom_line() +
  geom_point() +
  labs(
    title = "Correlated",
    x = "Observations",
    y = "Accuracy"
  ) +
  scale_x_continuous(breaks = c(100, 500, 1000)) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.2),
    limits = c(0,1)
  ) +
  theme(
    plot.title = element_text(size = 10, hjust = 0.5),
    axis.title.x = element_text(size = 8),
    axis.title.y = element_text(size = 8)
  )

print(plot_corr_MinFacK)

ggsave(
  filename = 
    "/Users/niklaspfeifer/Documents/Uni/Bachelorarbeit/R/Bachelor_Thesis/Plots/plot_corr_MinFacK.pdf",
  plot = plot_corr_MinFacK,
)

################################################################################
################################################################################

#Weak Minor factors

################################################################################

#Filter the Data so thats only Conditions with weak Minor Factors remain and 1 factor
data_uni_MinFacW <- allbatchesCond %>%
  filter(
    MinFacType == "W",
    nFac == "1",
    FacInCorr == "0"
  ) %>% filter(!(method == "Hull" & Ipf == "4"))

#Calculate accuracy, overextraction, underextraction, and error rates for each
#factor retention method and sample size
acc_bias_uni_MinFacW <- data_uni_MinFacW %>%
  group_by(method, nOb) %>%
  summarise(
    acc = mean(result ==  "Correct"),
    overextraction = mean(result == "Over"),
    underextraction = mean(result == "Under"),
    error = mean(result == "Error"),
    .groups = "drop"
  )

#Creates the plot
plot_uni_MinFacW <- acc_bias_uni_MinFacW %>%
  ggplot(aes(x = nOb, y = acc, 
             linetype = method,
             group = method)) +
  geom_line() +
  geom_point() +
  labs(
    title = "Unidimensional",
    x = "Observations",
    y = "Accuracy"
  ) +
  scale_x_continuous(breaks = c(100, 500, 1000)) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.2),
    limits = c(0,1)
  ) +
  theme(
    plot.title = element_text(size = 10, hjust = 0.5),
    axis.title.x = element_text(size = 8),
    axis.title.y = element_text(size = 8)
  )

print(plot_uni_MinFacW)

ggsave(
  filename = 
    "/Users/niklaspfeifer/Documents/Uni/Bachelorarbeit/R/Bachelor_Thesis/Plots/plot_uni_MinFacW.pdf",
  plot = plot_uni_MinFacW,
)

################################################################################

#Filter the Data so thats only Conditions with weak Minor Factors remain and
#multiple orthogonal factors
data_org_MinFacW <- allbatchesCond %>%
  filter(
    MinFacType == "W",
    nFac != "1",
    FacInCorr == "0"
  )

#Calculate accuracy, overextraction, underextraction, and error rates for each
#factor retention method and sample size
acc_bias_org_MinFacW <- data_org_MinFacW %>%
  group_by(method, nOb) %>%
  summarise(
    acc = mean(result ==  "Correct"),
    overextraction = mean(result == "Over"),
    underextraction = mean(result == "Under"),
    error = mean(result == "Error"),
    .groups = "drop"
  )

#Creates the plot
plot_org_MinFacW <- acc_bias_org_MinFacW %>%
  ggplot(aes(x = nOb, y = acc, 
             linetype = method,
             group = method)) +
  geom_line() +
  geom_point() +
  labs(
    title = "Orthogonal",
    x = "Observations",
    y = "Accuracy"
  ) +
  scale_x_continuous(breaks = c(100, 500, 1000)) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.2),
    limits = c(0,1)
  ) +
  theme(
    plot.title = element_text(size = 10, hjust = 0.5),
    axis.title.x = element_text(size = 8),
    axis.title.y = element_text(size = 8)
  )

print(plot_org_MinFacW)

ggsave(
  filename = 
    "/Users/niklaspfeifer/Documents/Uni/Bachelorarbeit/R/Bachelor_Thesis/Plots/plot_org_MinFacW.pdf",
  plot = plot_org_MinFacW,
)

################################################################################

#Filter the Data so thats only Conditions with weak Minor Factors remain and
#multiple correlated factors
data_corr_MinFacW <- allbatchesCond %>%
  filter(
    MinFacType == "W",
    nFac != "1",
    FacInCorr != "0"
  )

#Calculate accuracy, overextraction, underextraction, and error rates for each
#factor retention method and sample size
acc_bias_corr_MinFacW <- data_corr_MinFacW %>%
  group_by(method, nOb) %>%
  summarise(
    acc = mean(result ==  "Correct"),
    overextraction = mean(result == "Over"),
    underextraction = mean(result == "Under"),
    error = mean(result == "Error"),
    .groups = "drop"
  )

#Creates the plot
plot_corr_MinFacW <- acc_bias_corr_MinFacW %>%
  ggplot(aes(x = nOb, y = acc, 
             linetype = method,
             group = method)) +
  geom_line() +
  geom_point() +
  labs(
    title = "Correlated",
    x = "Observations",
    y = "Accuracy"
  ) +
  scale_x_continuous(breaks = c(100, 500, 1000)) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.2),
    limits = c(0,1)
  ) +
  theme(
    plot.title = element_text(size = 10, hjust = 0.5),
    axis.title.x = element_text(size = 8),
    axis.title.y = element_text(size = 8)
  )

print(plot_corr_MinFacW)

ggsave(
  filename = 
    "/Users/niklaspfeifer/Documents/Uni/Bachelorarbeit/R/Bachelor_Thesis/Plots/plot_corr_MinFacW.pdf",
  plot = plot_corr_MinFacW,
)



################################################################################
################################################################################

#Moderate Minor factors

################################################################################

#Filter the Data so thats only Conditions with moderate Minor Factors remain and 1 factor
data_uni_MinFacM <- allbatchesCond %>%
  filter(
    MinFacType == "M",
    nFac == "1",
    FacInCorr == "0"
  ) %>% filter(!(method == "Hull" & Ipf == "4"))

#Calculate accuracy, overextraction, underextraction, and error rates for each
#factor retention method and sample size
acc_bias_uni_MinFacM <- data_uni_MinFacM %>%
  group_by(method, nOb) %>%
  summarise(
    acc = mean(result ==  "Correct"),
    overextraction = mean(result == "Over"),
    underextraction = mean(result == "Under"),
    error = mean(result == "Error"),
    .groups = "drop"
  )

#Creates the plot
plot_uni_MinFacM <- acc_bias_uni_MinFacM %>%
  ggplot(aes(x = nOb, y = acc, 
             linetype = method,
             group = method)) +
  geom_line() +
  geom_point() +
  labs(
    title = "Unidimensional",
    x = "Observations",
    y = "Accuracy"
  ) +
  scale_x_continuous(breaks = c(100, 500, 1000)) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.2),
    limits = c(0,1)
  ) +
  theme(
    plot.title = element_text(size = 10, hjust = 0.5),
    axis.title.x = element_text(size = 8),
    axis.title.y = element_text(size = 8)
  )

print(plot_uni_MinFacM)

ggsave(
  filename = 
    "/Users/niklaspfeifer/Documents/Uni/Bachelorarbeit/R/Bachelor_Thesis/Plots/plot_uni_MinFacM.pdf",
  plot = plot_uni_MinFacM,
)

################################################################################

#Filter the Data so thats only Conditions with moderate Minor Factors remain and
#multiple orthogonal factors
data_org_MinFacM <- allbatchesCond %>%
  filter(
    MinFacType == "M",
    nFac != "1",
    FacInCorr == "0"
  )

#Calculate accuracy, overextraction, underextraction, and error rates for each
#factor retention method and sample size
acc_bias_org_MinFacM <- data_org_MinFacM %>%
  group_by(method, nOb) %>%
  summarise(
    acc = mean(result ==  "Correct"),
    overextraction = mean(result == "Over"),
    underextraction = mean(result == "Under"),
    error = mean(result == "Error"),
    .groups = "drop"
  )

#Creates the plot
plot_org_MinFacM <- acc_bias_org_MinFacM %>%
  ggplot(aes(x = nOb, y = acc, 
             linetype = method,
             group = method)) +
  geom_line() +
  geom_point() +
  labs(
    title = "Orthogonal",
    x = "Observations",
    y = "Accuracy"
  ) +
  scale_x_continuous(breaks = c(100, 500, 1000)) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.2),
    limits = c(0,1)
  ) +
  theme(
    plot.title = element_text(size = 10, hjust = 0.5),
    axis.title.x = element_text(size = 8),
    axis.title.y = element_text(size = 8)
  )

print(plot_org_MinFacM)

ggsave(
  filename = 
    "/Users/niklaspfeifer/Documents/Uni/Bachelorarbeit/R/Bachelor_Thesis/Plots/plot_org_MinFacM.pdf",
  plot = plot_org_MinFacM,
)

################################################################################

#Filter the Data so thats only Conditions with moderate Minor Factors remain and
#multiple correlated factors
data_corr_MinFacM <- allbatchesCond %>%
  filter(
    MinFacType == "M",
    nFac != "1",
    FacInCorr != "0"
  )

#Calculate accuracy, overextraction, underextraction, and error rates for each
#factor retention method and sample size
acc_bias_corr_MinFacM <- data_corr_MinFacM %>%
  group_by(method, nOb) %>%
  summarise(
    acc = mean(result ==  "Correct"),
    overextraction = mean(result == "Over"),
    underextraction = mean(result == "Under"),
    error = mean(result == "Error"),
    .groups = "drop"
  )

#Creates the plot
plot_corr_MinFacM <- acc_bias_corr_MinFacM %>%
  ggplot(aes(x = nOb, y = acc, 
             linetype = method,
             group = method)) +
  geom_line() +
  geom_point() +
  labs(
    title = "Correlated",
    x = "Observations",
    y = "Accuracy"
  ) +
  scale_x_continuous(breaks = c(100, 500, 1000)) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.2),
    limits = c(0,1)
  ) +
  theme(
    plot.title = element_text(size = 10, hjust = 0.5),
    axis.title.x = element_text(size = 8),
    axis.title.y = element_text(size = 8)
  )

print(plot_corr_MinFacM)

ggsave(
  filename = 
    "/Users/niklaspfeifer/Documents/Uni/Bachelorarbeit/R/Bachelor_Thesis/Plots/plot_corr_MinFacM.pdf",
  plot = plot_corr_MinFacM,
)

################################################################################

#Create a legend showing the factor retention methods used in the plots
legend <- get_legend(
  plot_corr_MinFacM +
    labs(linetype = NULL) +      # removes "method"
    theme(
      legend.position = "bottom",
      legend.text = element_text(size = 9),
      legend.key.width = unit(0.6, "cm"),
      legend.key.height = unit(0.4, "cm")
    ) +
    guides(
      linetype = guide_legend(
        nrow = 1,
        title = NULL
      )
    )
)

ggsave(
  filename =
    "/Users/niklaspfeifer/Documents/Uni/Bachelorarbeit/R/Bachelor_Thesis/Plots/legend_MinFac.pdf",
  plot = ggdraw(legend),
  width = 12,
  height = 1,
  units = "cm"
)


################################################################################

#Adjust the individual plots and combine them into a single figure
#The figure includes three rows of plots, one for factor each minor factor level

plot_uni_MinFacK  <- plot_uni_MinFacK  + theme(aspect.ratio = 1.5, legend.position = "none")
plot_org_MinFacK  <- plot_org_MinFacK  + theme(aspect.ratio = 1.5, legend.position = "none")
plot_corr_MinFacK <- plot_corr_MinFacK + theme(aspect.ratio = 1.5, legend.position = "none")

plot_uni_MinFacW  <- plot_uni_MinFacW  + theme(aspect.ratio = 1.5, legend.position = "none")
plot_org_MinFacW  <- plot_org_MinFacW  + theme(aspect.ratio = 1.5, legend.position = "none")
plot_corr_MinFacW <- plot_corr_MinFacW + theme(aspect.ratio = 1.5, legend.position = "none")

plot_uni_MinFacM <- plot_uni_MinFacM + theme(aspect.ratio = 1.5, legend.position = "none")
plot_org_MinFacM  <- plot_org_MinFacM  + theme(aspect.ratio = 1.5, legend.position = "none")
plot_corr_MinFacM  <- plot_corr_MinFacM  + theme(aspect.ratio = 1.5, legend.position = "none")


labelMinFacK <- wrap_elements(
  grid::textGrob("No Minor", rot = 270,
                 x = unit(0.05, "npc"),
                 gp = gpar(fontsize = 12))
)

labelMinFacW <- wrap_elements(
  grid::textGrob("Weak Minor", rot = 270,
                 x = unit(0.05, "npc"),
                 gp = gpar(fontsize = 12))
)

labelMinFacM <- wrap_elements(
  grid::textGrob("Moderate Minor", rot = 270,
                 x = unit(0.05, "npc"),
                 gp = gpar(fontsize = 12))
)

rowMinFacK <- (plot_uni_MinFacK |
                 plot_org_MinFacK |
                 plot_corr_MinFacK |
                 labelMinFacK)

rowMinFacW <- (plot_uni_MinFacW |
                 plot_org_MinFacW |
                 plot_corr_MinFacW |
                 labelMinFacW)

rowMinFacM <- (plot_uni_MinFacM |
                 plot_org_MinFacM |
                 plot_corr_MinFacM |
                 labelMinFacM)

plots_MinFac <- (rowMinFacK / rowMinFacW / rowMinFacM) +
  plot_layout(
    widths = c(1, 1, 1, 0.01),
    heights = c(1, 1, 1)
  )

print(plots_MinFac)
print(plots_corr)

ggsave(
  filename = 
    "/Users/niklaspfeifer/Documents/Uni/Bachelorarbeit/R/Bachelor_Thesis/Plots/plots_MinFac.pdf",
  plot = plots_MinFac,
)

################################################################################
################################################################################
################################################################################

#Checking for NAs
#adding the batch number to the data so that they can be transfered to wide
#as otherwise not each is unique as rep only goes 1-50 instead of 1-500
allbatchesCond <- dplyr::left_join(
  allbatches,
  Conditions,
  by = "CondID"
)

allbatchesCond_wide <- tidyr::pivot_wider(
  allbatchesCond,
  id_cols = c(
    CondID, rep, batch, target, Ipf),
  names_from = method,
  values_from = estimate
)

sum(is.na(allbatchesCond_wide[["PaPCA95"]]))
sum(is.na(allbatchesCond_wide[["PaPAF95"]]))
sum(is.na(allbatchesCond_wide[["EKC"]]))
sum(is.na(allbatchesCond_wide[["Hull"]])) #27000
sum(is.na(allbatchesCond_wide[["SMT"]])) #1896
sum(is.na(allbatchesCond_wide[["NEST"]]))

NA_SMT <- table(allbatchesCond_wide$CondID[is.na(allbatchesCond_wide$SMT)])
NA_Hull <- table(allbatchesCond_wide$CondID[is.na(allbatchesCond_wide$Hull)])

#All CondID for 4 Variables and 1 factor
Cond4IpF1Fac <- table(allbatchesCond_wide$CondID[allbatchesCond_wide$target == 1 & 
                                                   allbatchesCond_wide$Ipf == 4]) 

#Checking is the NAs from Hull come from these condition = TRUE
NA_Hull == Cond4IpF1Fac
print(NA_SMT)

#Checking condition for SMT = NA
na_rate_SMT <- tapply(is.na(allbatchesCond_wide$SMT), allbatchesCond_wide$CondID, mean)
#Vector of ConditionsID where the SMT has NA
CondID_NA_SMT <- names(na_rate_SMT[na_rate_SMT > 0])
#Only the Conditions for which SMT has NA
Cond_NA_SMT <- Conditions[Conditions$CondID %in% CondID_NA_SMT, ]
#Adding the SMT_NA_rate
Cond_NA_SMT$NA_rate_SMT <- na_rate_SMT[Cond_NA_SMT$CondID]

Cond_NA_SMT_sorted <- Cond_NA_SMT %>%
  dplyr::arrange(desc(NA_rate_SMT))



Cond_NA_SMT_sorted <- Cond_NA_SMT_sorted %>%
  rename(
    N = nOb,
    F = nFac,
    Corr = FacInCorr,
    MinFac = MinFacType,
    Load = LoadType,
    NA_rate = NA_rate_SMT
  )
print(Cond_NA_SMT_sorted)

Cond_NA_SMT_sorted <- Cond_NA_SMT_sorted %>%
  dplyr::mutate(
    N = as.integer(N),
    F = as.integer(F),
    Ipf = as.integer(Ipf)
  )

print(
  xtable(Cond_NA_SMT_sorted),
  tabular.environment = "longtable",
  floating = FALSE,
  include.rownames = FALSE
)

################################################################################

#This section is not included in the paper. It was conducted during the
#analysis process to examine the effects of the simulation parameters.
#The categorization of results was adopted from Auerswald and Moshagen (2019)

#Calculates the acc (proportion of correct factor recoveries) for each 
#method within each condition
acc_bias_cond <- allbatchesCond %>%
  group_by(CondID, method) %>%
  summarise(
    acc = mean(result ==  "Correct"),
    overextraction = mean(result == "Over"),
    underextraction = mean(result == "Under"),
    error = mean(result == "Error"),
    .groups = "drop"
  )

acc_bias_cond <- dplyr::left_join(
  acc_bias_cond,
  Conditions,
  by = "CondID"
)

acc_bias_cond$nOb <- factor(acc_bias_cond$nOb)
acc_bias_cond$nFac <- factor(acc_bias_cond$nFac)
acc_bias_cond$Ipf <- factor(acc_bias_cond$Ipf)
acc_bias_cond$FacInCorr <- factor(acc_bias_cond$FacInCorr)
acc_bias_cond$LoadType <- factor(acc_bias_cond$LoadType)
acc_bias_cond$MinFacType <- factor(acc_bias_cond$MinFacType)
acc_bias_cond$CLoad <- factor(acc_bias_cond$CLoad)

#Linear regression to see which parameter has the biggest influence 
##Method is included to include the explained variance by method
model1 <- lm(acc ~
               method + nOb + nFac + FacInCorr + Ipf + LoadType + MinFacType + CLoad,
             data = acc_bias_cond)

#Type = II, because all predictors are factors, otherwise eta_squared uses type = I
anova_model <- Anova(model1, type = "II")
#Calculating the effect size for each predictor on the regression
eta_squared(anova_model, partial = TRUE)

#Gives the estimated marginal means, corrects the mean for each condition level
#by accounting for the other parameters 
#Shows the direction and magnitude of the effect
emmeans(model1, ~ nOb)
emmeans(model1, ~ nFac)
emmeans(model1, ~ FacInCorr)
emmeans(model1, ~ Ipf)
emmeans(model1, ~ LoadType)
emmeans(model1, ~ MinFacType)
emmeans(model1, ~ CLoad)






