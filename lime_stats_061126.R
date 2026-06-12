# lime_stats.R
# Eric Slessarev
# 6/11/26

# This script calculates various statistics related to liming intensity
# estimates perturbations to the Ca cycle

# load data
load(paste("outputs/CF_maps_lowDE_",date_stamp,".Rdata",sep=""))
load(paste("outputs/MC_out_",date_stamp,".RData",sep=""))

# extract reference (modern) and preindustrial results from counterfactual grids
grid10km_ans_ref = grid10km_CF$ans_ref
grid10km_ans_PI = grid10km_CF$run_PI_con

# obtain CV for modern and preindustrial fluxes
CVs = apply(MC_est,2,sd,na.rm=T)/apply(MC_est,2,mean,na.rm=T)
CVs_PI = apply(MC_est_PI,2,sd,na.rm=T)/apply(MC_est_PI,2,mean,na.rm=T)

# convert from mol m-2 y-1 to kg Ca ha-1 y-1
convf_mol_kg = 10000*mass("Ca")/1000

# get soil order map
order = rast("ucd_soil_prop/soilorder_int.tif")

# get counties for historical lime data
counties = st_read("political/cb_2018_us_county_5m/cb_2018_us_county_5m.shp","cb_2018_us_county_5m")
counties$FIPS = paste(counties$STATEFP,counties$COUNTYFP,sep="")

# estimate Ca input from lime in 1987
CCE = 1 # calcium carbonate equivalents
CaCO3_frac = 0.8 # fraction that is CaCO3

# read ag census data
stats_1987 =  read.delim("USDA_AgCensus/DS0041/35206-0041-Data.tsv")
stats_1987 = stats_1987[,c("state","county","name","fips","statefip","counfip","level","item09009","item01014","item09008")]
colnames(stats_1987)[c(8,9,10)] = c("lime_tons_imp_1987","total_cropland_acres_1987","acres_limed_1987") 

# attach ag census data to county sf object / data frame
counties = cbind(counties,stats_1987[match(as.numeric(counties$FIPS),stats_1987$fips),c(8,9,10)])

# cropland area in hectares
counties$cropland_area_ha_1987 = counties$total_cropland_acres_1987*4046.86/10000

# limed area in hectares
counties$limed_area_ha_1987 = counties$acres_limed_1987*4046.86/10000

# lime, metric tons per hectare
counties$lime_tons_ha_1987 = (counties$lime_tons_imp_1987*2000*453.592/1e6)/counties$cropland_area_ha_1987
counties$lime_tons_ha_1987[is.na(counties$lime_tons_ha_1987 )] = 0

# CaCO3 and dolomite addition rates
counties$CaCO3_rate_1987 = counties$lime_tons_ha_1987*CaCO3_frac*CCE
counties$MgCaC2O6_rate_1987 = counties$lime_tons_ha_1987*(1-CaCO3_frac)*CCE

# Ca ad Mg addition from lime in moles
counties$Ca_lime_mol_m2_1987 = (counties$CaCO3_rate_1987/mass("CaCO3") + counties$MgCaC2O6_rate_1987/mass("MgCaC2O6"))*1e6/10000
counties$Mg_lime_mol_m2_1987 = counties$MgCaC2O6_rate_1987/mass("MgCaC2O6")*1e6/10000

# extract liming data to 10 km grid cell centers
county_dat = extract(vect(counties),vect(grid10km_ans_ref))
grid10km_ans_ref$Ca_lime_mol_m2_1987 = county_dat$Ca_lime_mol_m2_1987

# define logical vectors for summarizing/subsetting data

# preindustrial non Mollisol
PI_nonmoll = grid10km_ans_PI$mollisol==F & grid10km_ans_PI$cl==T

# preindustrial Mollisol
PI_moll = grid10km_ans_PI$mollisol==T & grid10km_ans_PI$cl==T

# postindustrial non Mollisol
ref_nonmoll = grid10km_ans_ref$mollisol==F & grid10km_ans_ref$cl==T

# postindustrial Mollisol
ref_moll = grid10km_ans_ref$mollisol==T & grid10km_ans_ref$cl==T

# mean preindustrial Mollisol Ca fluxes: deposition, silicate weathering, and carbonate weathering
PI_DE_moll = mean(grid10km_ans_PI$DE[PI_moll],na.rm=T)*convf_mol_kg
PI_SW_moll = mean(grid10km_ans_PI$SW[PI_moll],na.rm=T)*convf_mol_kg
PI_CW_moll = mean(grid10km_ans_PI$CW[PI_moll],na.rm=T)*convf_mol_kg

# mean preindustrial non-Mollisol Ca fluxes: deposition, silicate weathering, and carbonate weathering
PI_DE_nonmoll = mean(grid10km_ans_PI$DE[PI_nonmoll],na.rm=T)*convf_mol_kg
PI_SW_nonmoll = mean(grid10km_ans_PI$SW[PI_nonmoll],na.rm=T)*convf_mol_kg
PI_CW_nonmoll = mean(grid10km_ans_PI$CW[PI_nonmoll],na.rm=T)*convf_mol_kg

# mean postindustrial Mollisol Ca fluxes: deposition, silicate weathering, carbonate weathering, and ag-liming
ref_DE_moll = mean(grid10km_ans_ref$DE[ref_moll],na.rm=T)*convf_mol_kg
ref_SW_moll = mean(grid10km_ans_ref$SW[ref_moll],na.rm=T)*convf_mol_kg
ref_CW_moll = mean(grid10km_ans_ref$CW[ref_moll],na.rm=T)*convf_mol_kg
ref_AL_moll = mean(grid10km_ans_ref$AL[ref_moll],na.rm=T)*convf_mol_kg

# mean postindustrial non-Mollisol Ca fluxes: deposition, silicate weathering, carbonate weathering, and ag-liming
ref_DE_nonmoll = mean(grid10km_ans_ref$DE[ref_nonmoll],na.rm=T)*convf_mol_kg
ref_SW_nonmoll = mean(grid10km_ans_ref$SW[ref_nonmoll],na.rm=T)*convf_mol_kg
ref_CW_nonmoll = mean(grid10km_ans_ref$CW[ref_nonmoll],na.rm=T)*convf_mol_kg
ref_AL_nonmoll = mean(grid10km_ans_ref$AL[ref_nonmoll],na.rm=T)*convf_mol_kg

# observed 1987 liming Ca flux, Mollisols
obs1987_AL_moll = mean(grid10km_ans_ref$Ca_lime_mol_m2_1987[ref_moll],na.rm=T)*convf_mol_kg

# observed 1987 liming Ca flux, nonMollisols
obs1987_AL_nonmoll = mean(grid10km_ans_ref$Ca_lime_mol_m2_1987[ref_nonmoll],na.rm=T)*convf_mol_kg

# percent increase in CW, Mollisols and non-Mollisols
pct_CW_inc = (ref_CW_moll - PI_CW_moll)/PI_CW_moll*100
pct_CW_inc_nommoll = (ref_CW_nonmoll - PI_CW_nonmoll)/PI_CW_nonmoll*100

# fold increase in Ca inputs in Mollisols and non-Mollisols
foldinc_Moll = (ref_AL_moll)/(PI_DE_moll + PI_SW_moll + PI_CW_moll)
foldinc_nonmoll = (ref_AL_nonmoll)/(PI_DE_nonmoll + PI_SW_nonmoll + PI_CW_nonmoll)

# fold increase in Ca inputs in Mollisols and non-Mollisols, 1987 rates
foldinc_Moll_1987 = (obs1987_AL_moll)/(PI_DE_moll + PI_SW_moll + PI_CW_moll)
foldinc_nonmoll_1987 = (obs1987_AL_nonmoll)/(PI_DE_nonmoll + PI_SW_nonmoll + PI_CW_nonmoll)

# difference between modeled liming rate and 1987 rate
AL_diff_moll = obs1987_AL_moll - ref_AL_moll
AL_diff_nonmoll = obs1987_AL_nonmoll - ref_AL_nonmoll
