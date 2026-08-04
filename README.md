# Extreme Conformal Prediction Code

This supplementary material repository contains code, data, and instructions, for reproducing the results presented in the article:

> Pasche, O. C., Lam, H., and Engelke, S. (2026). "Extreme Conformal Prediction: Reliable Intervals for High-Impact Events." <i>Extremes</i> 29(2), 129–155. https://doi.org/10.1007/s10687-026-00536-9

- Published article: [doi:10.1007/s10687-026-00536-9](https://doi.org/10.1007/s10687-026-00536-9) ([PDF](https://link.springer.com/content/pdf/10.1007/s10687-026-00536-9.pdf)). 
- Preprint: [ArXiv:2505.08578](https://arxiv.org/abs/2505.08578) ([PDF](https://arxiv.org/pdf/2505.08578)). 


## ExtremeConformal Package

An open-source R package implementation of the proposed methods, named `ExtremeConformal`, is available in open access ([source code](https://github.com/opasche/ExtremeConformal), [documentation](https://opasche.github.io/ExtremeConformal/)), which is the recommended tool to apply the methodology to new problems. 
The package is published [on CRAN](https://CRAN.R-project.org/package=ExtremeConformal), and its latest release can be installed from R with the command:

``` R
install.packages("ExtremeConformal")
```

Part of its implementation heavily relies on the `ExtremeCI` package, which is also available in open access ([source code](https://github.com/opasche/ExtremeCI), [documentation](https://opasche.github.io/ExtremeCI/), [CRAN](https://CRAN.R-project.org/package=ExtremeCI)).


## Reproducibility

On the other hand, this supplementary material repository, [`Reprod_ExtremeConformalPred`](https://github.com/opasche/Reprod_ExtremeConformalPred), provides the code and instructions to reproduce the experiments and results presented in the paper. 

The scripts in this repository have been run with R version 4.4.0, running under Windows 11 x64 (build 22631), to obtain the paper's results.
For better reproducibility, using version 0.2.1 of the `ExtremeCI` package, and version 0.2.2 of the `ExtremeConformal` package is recommended, which can be installed from GitHub with the following command:

``` R
remotes::install_github("opasche/ExtremeCI", ref = "v0.2.1")
remotes::install_github("opasche/ExtremeConformal", ref = "v0.2.2")
```

A local copy of the main functions from the `ExtremeConformal` package is also included in this repository, in the `./R/ExtremeConformal_localcopy.R` file, for convenience.
For the other R packages used in the scripts, please refer to `./R/SessionInfo.txt` for the exact versions used for the paper's results.



## Contents of this Repository

- The `./R/` folder contains all helper functions and methods wrappers, necessary for running the main scripts. 
For exact reproducibility, one can refer to `./R/SessionInfo.txt` for the exact software dependencies, including R package versions.
- The `./main/` folder contains the R scripts used to obtain the results discussed in the paper, including:
	- the simulation study in `./main/Simulations/`, and
	- the analysis and application to forecasting river floods in Switzerland in `./main/Application/`.
	- The `./main/parameters/` folder contains the respective (hyper) parameters for each analysis.
- The `./Results/` folder will contain the results output when running each script in `./main/`, including saved figures and tables.
- The `./data/` folder should contain the discharge and precipitation data used in the paper case study application (see the data statement below for obtaining the data). It also contains interactive maps, made by the authors, to help visualize the studied river basins and the locations of the stations used in the analysis.
- The `./saves/` folder contains intermediate checkpoints, that help significantly speed up computations when reproducing intermediate steps, and pretrained model saves.


## Observational Data Availability

In the case study application, we use river discharge and precipitation data recorded in Switzerland between 1930 and 2014, in the Rhine and Aare basins. The precipitation records can be ordered online for free from [MeteoSwiss](https://opendatadocs.meteoswiss.ch/) and the discharge records from the [Swiss Federal Office for the Environment (FOEN)](https://www.hydrodaten.admin.ch/), for academic research or teaching purposes.

The complete postprocessed version of the data used in the paper will be made available as a Zenodo release, after some clarification about copyright details with the relevant authorities. In the meantime, we provide below instructions to obtain the data from the original sources.

### River Discharge Data

For convenience in reproducing our results, the FOEN has allowed us to share our processed version of the data. 
It will be made available in the future as a Zenodo release.
In the meantime, it is available for download on [the 'EQRN_Results' repository](https://github.com/opasche/EQRN_Results/tree/main/data/data_wrangled). 
Both the stations' metadata and average daily discharge records are expected in `./data/Switzerland/data_CH/`. The metadata include additional information gathered by the authors. 

If you decide to use this version of the dataset, **please cite both the published article about this work (Pasche et al., 2026) and the FOEN source clearly**.

### Precipitation Data

The Swiss precipitation records are available for free to academics and teachers, from the [MeteoSwiss opendata portal](https://opendatadocs.meteoswiss.ch/). 
For reproducibility, the data needed are at least the daily total precipitation at stations 'BEP', 'GHS', 'THU', 'LTB', 'BRZ' and 'MER' between 1930 and 2014, in a CSV table format. It needs to be placed in `./data/Switzerland/data_CH/precip.csv`, with the stations identifiers as column names. Optionally, the station metadata used for secondary results (such as the interactive exploration map) can be placed in `./data/Switzerland/data_CH/precip_info.csv`.

Our post-processed version of the precipitation data is expected to be released soon, after some clarification about copyright details.

### Original Sources

- Source for precipitation data: **MeteoSwiss**  
(<https://opendatadocs.meteoswiss.ch/>). 
- Source for river discharge data: **Swiss Federal Office for the Environment (FOEN)**  
(<https://www.hydrodaten.admin.ch/>).


____

By Olivier C. PASCHE  
Research Institute for Statistics and Information Science,  
University of Geneva (CH), 2025.  
Supported by the Swiss National Science Foundation.  

