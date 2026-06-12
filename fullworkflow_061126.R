# fullworkflow.R
# Eric Slessarev
# 6/11/26

# This script runs the full modeling workflow for "Calcium promotes carbon-rich grassland soils"

#===============================================================================
# Step 0: set up

# script_dir is the local directory where model scripts are stored 
script_dir = ".../scripts/model_code/V061126/"

# data_dir holds the input data (e.g., NATSGO)
# these are large files available from public websites and are not redistributed with this code
# warning: the directory structure for storing these data and the file names are coded inflexibly
# running the workflow requires subdirectories that match those referenced in the subscripts called below  
data_dir = ".../datasets/"

# load packages
library(terra)
library(sf)
library(effectsize)
library(CHNOSZ)
library(deSolve)
library(rootSolve)
library(FME)
library(gstat)
library(ncdf4)
library(lubridate)

# set working directory
setwd(script_dir)

# get version stamp for model run
run_date = as.character(Sys.Date())
date_stamp = paste(substr(run_date,6,7),substr(run_date,9,10),substr(run_date,3,4),sep="")
version_stamp = substr(script_dir,nchar(script_dir)-6,nchar(script_dir)-1)

# retained_objects: objects that are saved from one step to the next
retained_objects = c("script_dir","data_dir","date_stamp","version_stamp","retained_objects")

#===============================================================================
# Step 1: calibrate model using observed soil pH

# 1.1 create calibration / validation data frame (called "nc_rs", National Cooperative, random sample) 
source(paste("read_NCSS_",version_stamp,".R",sep=""))

# 1.2 attach environmental parameters to calibration / validation data (nc_rs) 
source(paste("attach_parameters_",version_stamp,".R",sep=""))
nc_rs = attach_parameters(run_pts = nc_rs,yes_gapfill = F)
setwd(script_dir)

# 1.3 run calibration and validation routine
source(paste("run_ions_",version_stamp,".R",sep=""))
setwd(script_dir)

#===============================================================================
# Step 2: scenario modeling

# 2.1 create CONUS grid and combined A-horizon SOC stock data
source(paste("read_USA_grid_",version_stamp,".R",sep=""))

# 2.2 attach parameters to combined A-horizon SOC stock data
USA_ped = attach_parameters(run_pts = USA_ped,yes_gapfill = F)

# 2.3 attach parameters to CONUS grid
grid10km = attach_parameters(run_pts = grid10km,yes_gapfill = T)

# run counterfactual scenarios and save output
setwd(script_dir)
source(paste("get_counterfactuals_",version_stamp,".R",sep=""))


#===============================================================================
# Step 3: statistical analysis

# 3.1 run statistical analyses
setwd(script_dir)
source(paste("ions_carbon_analysis_",version_stamp,".R",sep=""))

# 3.1 run alternate statistical analyses (corrected CEC)
setwd(script_dir)
source(paste("alternate_ions_carbon_analysis_",version_stamp,".R",sep=""))

# 3.3 liming stats
source(paste("lime_stats_",version_stamp,".R",sep=""))