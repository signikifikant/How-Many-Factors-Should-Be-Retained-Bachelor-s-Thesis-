# Bachelor Thesis

Not all scripts can be sourced without adaptation, as directory paths are 
specific to the author’s setup.

## Script Management

The simulation study was conducted using multiple scripts to keep the code
organized.

`install_packages.R` installs and loads all packages used throughout the scripts.

`Data_Storage.R` creates the folders used to store the simulated data, the
condition grid, and the extraction results.

`SimulateData_Commands_BA.R` contains the custom functions used in
`Simulate_Data_BA.R` to generate the data.

`ConductingEFAs_Commands_BA.R` contains the custom functions used in
`ConductingEFAs_BA.R` to conduct the factor retention analyses.  
**Warning:** `ConductingEFAs_BA.R` uses parallelization on 25 cores.

`CombinationRules` calculates the hit and coverage rates for the pairwise
combinations of factor retention methods.

`Analysis_Script.R` splits the data according to the different plot conditions
and creates the corresponding plots.

The simulation was run in ten batches. The batches can be combined and viewed
using the first part of `Analysis_Script.R`.
The extraction results are stored in the folder 'ExtractionResults'.

## Abbreviations

The following abbreviations and variable names are used throughout the scripts.

- `CondID` = unique identifier of the simulation condition
- `rep` = replication number within each condition and batch
- `target` = number of factors used to generate the data
- `method` = factor retention method 
- `estimate` = number of factors retained by the method
- `result` = outcome of the factor retention method
    - `Over` = overextracted
    - `Under` = underextracted
    - `Correct` = correct number of factors retained
    - `Error` = method failed
- `nOb` = sample size
- `nFac` = number of factors used to generate the data
- `FacInCorr` = magnitude of factor intercorrelation
- `Ipf` = number of manifest variables per factor
- `LoadType` = loading magnitude condition
    - `S` = 0.65, 0.55, 0.45, 0.35
    - `B` = 0.80, 0.70, 0.60, 0.50
- `MinFacType` = inclusion of minor factors
    - `K` = no minor factors
    - `W` = weak minor factors
    - `M` = moderate minor factors
- `CLoad` = inclusion of cross-loadings
    - `TRUE` = cross-loadings included
    - `FALSE` = cross-loadings absent