################################################################################

library(future)
library(future.apply)

################################################################################

#Sourcing the scripts, which defines the functions used here (done to make this script easier to read)
source("ConductionEFAs_Commands_BA.R", echo = FALSE)

################################################################################

#Starts a timer to measure the time one batch takes (to estimate total run time)
start_time <- Sys.time()

################################################################################

#Get the paths of all condition directories in the SimResults folder
cond_dirs <- list.dirs("SimResults", recursive = FALSE, full.names = TRUE)
#Lad the condition info from the RDS file
Conditions <- readRDS("SimResults/ConditionsID.rds")

################################################################################

#Creates a list of jobs that is used for the parallelization 
#Each job is one replication within one simulation condition (fastest variant in the tests)
jobs <- do.call(rbind, lapply(cond_dirs, function(cond_path) {
  rep_files <- sort(list.files(cond_path, full.names = TRUE))
  #Decide which reps get used in this run
  rep_files <- rep_files[1:50]
  
  cond_name <- basename(cond_path)
 
   data.frame(
    cond_name = cond_name,
    rep = seq_along(rep_files),
    file = rep_files
  )
}))

#Assign a unique ID to each job
jobs$jobID <- seq_len(nrow(jobs))

################################################################################

#Parallelization
plan(multisession, workers = 25)

################################################################################

saveRDS(jobs, "job_index.rds")
jobs <- readRDS("job_index.rds")

################################################################################

#Run each job in parallel and store the factor extraction results
extraction_results <- future_lapply(
  seq_len(nrow(jobs)),
  function(i) {
    
    result <- process_job(as.list(jobs[i, ]))
    
  }
)

#Combines the results
final_results <- dplyr::bind_rows(extraction_results)    

#Set the number for the batch that is run (1-10)
batch <- 1
  
#Saves the previously created results object as an .rds file
saveRDS(final_results, 
        file = file.path(
          "ExtractionResults",
          paste0("extraction_results_batch_", batch, ".rds")
          )
        )

################################################################################

#Stops the timer
runtime <- round(
  as.numeric(difftime(Sys.time(), start_time, units = "mins")),
  2
)
cat("Total runtime:", runtime, "minutes\n")

################################################################################


