# Mollisol contributions
# 11/18/25
# script to calculate area, SOC storage, and production statistics for Mollisols
# Mollisols approximated as Chernozems, Kastanozems, and Phaozems

# load libraries
library(terra)
library(sf)

# set data directory
data_dir = "C:/Users/ews38/Documents/Research/pH_model/datasets/"
setwd(data_dir)

# load GFSAD croplands mask
cm = rast("GFSAD/GFSAD1KCM.2010.001.2016348142550.tif")

# load HWSD (raster)
hwsd = rast("HWSD2.0/HWSD2_RASTER/HWSD2.bil")

# regrid GFSAD to match HWSD
cm = resample(cm,hwsd)

# get cell size raster (units = ha)
area = cellSize(hwsd)/10000 #cell areas in ha

# turn HWSD raster into a vector (speeds up calculations)
hwsd_v = c(as.matrix(hwsd))

# create binary land use map (croplands = T)
cl = cm %in% 1:5

# turn GFSAD binary and area rasters into vectors
area_v = c(as.matrix(area))
cl_v = c(as.matrix(cl))

# throw out cells with no data (oceans)
missing = is.na(hwsd_v) | is.na(cl_v)
hwsd_v = hwsd_v[!missing]
cl_v = cl_v[!missing]
area_v = area_v[!missing]

# get HWSD tabular data
hwsd_lyr = read.csv("HWSD2.0/HWSD2_DB/HWSD2_LAYERS.csv")

# stock calculations
hwsd_lyr = hwsd_lyr[hwsd_lyr$COARSE >= 0,]
hwsd_lyr$vol = (hwsd_lyr$BOTDEP - hwsd_lyr$TOPDEP)*(1-hwsd_lyr$COARSE/100)*10000*10000 # cubic cm per hectare in layer
hwsd_lyr$FSM = hwsd_lyr$BULK*hwsd_lyr$vol*1e-6 # Mg ha-1 fine soil in layer
hwsd_lyr$SOC = (hwsd_lyr$ORG_CARBON/100)*hwsd_lyr$FSM # Mg ha-1 OC in layer

# only consider the dominant soil type in each SMU, only consider top 100 cm
hwsd_lyr = hwsd_lyr[hwsd_lyr$TOPDEP<100,]
hwsd_lyr = hwsd_lyr[hwsd_lyr$SEQUENCE==1,]

# aggregate SOC depths for each map unit
hwsd_SUM = aggregate(hwsd_lyr$SOC,list(HWSD2_SMU_ID=hwsd_lyr$HWSD2_SMU_ID),sum)

# create table of dominant SMUs
hwsd_smu = read.csv("HWSD2.0/HWSD2_DB/HWSD2_SMU.csv")

# identify SMUs that are Chernozems, Kastanozems, or Phaozems
hwsd_smu$mol = hwsd_smu$WRB2 %in% c("CH","PH","KS")

# assign SOC values
hwsd_smu$SOC = hwsd_SUM$x[match(hwsd_smu$HWSD2_SMU_ID,hwsd_SUM$HWSD2_SMU_ID)] 

# create SOC vector
soc = hwsd_smu$SOC[match(hwsd_v,hwsd_smu$HWSD2_SMU_ID)] 

# create Mollisol vector (binary)
mol = hwsd_smu$mol[match(hwsd_v,hwsd_smu$HWSD2_SMU_ID)] 

# load crop production from SPAM database
# https://doi.org/10.5194/essd-12-3545-2020

setwd("C:/Users/ews38/Documents/Research/pH_model/datasets/dataverse_files/spam2010v2r0_global_prod.geotiff")

# load, disaggregate to 1km, convert to vector, and covert to petacalories
# value from FAO: 334 kcal / 100g
Pwheat = rast("spam2010V2r0_global_P_WHEA_A.tif")
Pwheat10 = disagg(Pwheat,10)/100
Pwheat_v = c(as.matrix(Pwheat10))
Pwheat_v = Pwheat_v[!missing]
Pcal_wheat = 334*10000*Pwheat_v*1e-12
Pcal_wheat[is.na(Pcal_wheat)] = 0

# load, disaggregate to 1km, convert to vector, and covert to petacalories
# value from FAO: 356 kcal / 100g
Pmaize = rast("spam2010V2r0_global_P_MAIZ_A.tif")
Pmaize10 = disagg(Pmaize,10)/100
Pmaize_v = c(as.matrix(Pmaize10))
Pmaize_v = Pmaize_v[!missing]
Pcal_maize = 356*10000*Pmaize_v*1e-12
Pcal_maize[is.na(Pcal_maize)] = 0

# load, disaggregate to 1km, convert to vector, and covert to petacalories
# value from FAO: 334 kcal / 100g
Psoyb = rast("spam2010V2r0_global_P_SOYB_A.tif")
Psoyb10 = disagg(Psoyb,10)/100
Psoyb_v = c(as.matrix(Psoyb10))
Psoyb_v = Psoyb_v[!missing]
Pcal_soy = 335*10000*Psoyb_v*1e-12
Pcal_soy[is.na(Pcal_soy)] = 0

# sum calories from wheat, maize, and corn
Pcal_tot = Pcal_wheat + Pcal_maize + Pcal_soy

# global cropland area from GFSAD
global_cl_area = sum(area_v*cl_v)*1e-6 # Mha

# global ice free area
global_ice_free_area = sum(area_v)*1e-6 # Mha

# global Mollisol area
global_mol_area = sum(area_v*mol)*1e-6 # Mha

# global Mollisol cropland area
global_mol_cl_area = sum(area_v*mol*cl_v)*1e-6 # Mha

# SOC stock in each grid cell
soc_stocks = soc*area_v # Pg

# global SOC stock
global_SOC = sum(soc_stocks,na.rm=T)*1e-9 # Pg

# cropland SOC stock
cl_SOC = sum(soc_stocks*cl_v,na.rm=T)*1e-9 # Pg

# Mollisol cropland SOC stock
mol_cl_SOC = sum(soc_stocks*cl_v*mol,na.rm=T)*1e-9 # Pg

# total Mollisol SOC stock
mol_SOC = sum(soc_stocks*mol,na.rm=T)*1e-9 # Pg

# global wheat production
global_Pwheat = sum(Pwheat_v,na.rm=T)*1e-6 # Mt

# Mollisol wheat production
mol_Pwheat = sum(mol*Pwheat_v,na.rm=T)*1e-6 # Mt

# global maize production
global_Pmaize = sum(Pmaize_v,na.rm=T)*1e-6 # Mt

# Mollisol maize production
mol_Pmaize = sum(mol*Pmaize_v,na.rm=T)*1e-6 # Mt

# global soybean production
global_Psoyb = sum(Psoyb_v,na.rm=T)*1e-6 # Mt

# Mollisol soybean production
mol_Psoyb = sum(mol*Psoyb_v,na.rm=T)*1e-6 # Mt

# global production of wheat, maize, and soy in Pcal
global_Pcal = sum(Pcal_tot)

# Mollisol production of wheat, maize, and soy in Pcal
mol_Pcal = sum(mol*Pcal_tot)

# percentage of ice free land area that is Mollisol (Chernozem, Phaeozem, Kastanozem)
pct_mol = 100*(global_mol_area/global_ice_free_area)

# percentage of croplands that are located on Mollisols
pct_cl_mol = 100*(global_mol_cl_area/global_cl_area)

# percentage of cropland SOC stock hosted by Mollisols
pct_SOC_cl_mol = 100*(mol_cl_SOC/cl_SOC)

# percentage of global SOC hosted by Mollisols
pct_glob_SOC_mol = 100*(mol_SOC/global_SOC)

# percentage of Mollisol area that is cropland
pct_mol_cl = 100*(global_mol_cl_area/global_mol_area)

# percentage of global wheat production on Mollisols
pct_mol_wheat = 100*(mol_Pwheat/global_Pwheat)

# percentage of global maize production on Mollisols
pct_mol_maize = 100*(mol_Pmaize/global_Pmaize)

# percentage of global soy production on Mollisols
pct_mol_soy = 100*(mol_Psoyb/global_Psoyb)

# percentage of total calories from wheat, maize, and soy on Mollisols
pct_cal_mol = 100*(mol_Pcal/global_Pcal)

