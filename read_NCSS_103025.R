# read_NCSS.R
# Eric Slessarev
# 10/30/25

# Script for loading and processing NCSS data

# Loading packages and scripts--------------------------------------------

library(sf)
library(CHNOSZ)

setwd(script_dir)
source(paste("depthweightavg_",version_stamp,".R",sep=""))
source(paste("apply_depthwtavg_",version_stamp,".R",sep=""))
setwd(data_dir)

# coordinate reference systems
wgs_latlon = st_crs(4326)


cat("\n\n========================================")
cat("\n========= Processing NCSS data =========\n")
cat("========================================\n\n")

# Geodatabase for all NCSS data
NCSS_geo = "NCSS/ncss_labdatafgdb/ncss_labdata.gdb"

# Load the data
NCSS_chem = st_read(NCSS_geo,"lab_chemical_properties")
NCSS_lyr = st_read(NCSS_geo,"lab_layer")
NCSS_site = st_read(NCSS_geo,"lab_site")

# Merging data-------------------------------------------------
# Merge data by sample ID (labsampnum)

# subset chemical data
extractvars = c("ph_h2o","ca_nh4_ph_7","mg_nh4_ph_7","na_nh4_ph_7","k_nh4_ph_7","aluminum_kcl_extractable","cec_nh4_ph_7","base_sat_nh4oac_ph_7")
nc = NCSS_chem[,c("labsampnum",extractvars)]

# Only use rows with valid pH data
nc = nc[!is.na(nc$ph_h2o) & nc$ph_h2o >3 & nc$ph_h2o < 10,]

# Merge horizon designations and depth information
nc$upper_depth = NCSS_lyr$hzn_top[match(nc$labsampnum,NCSS_lyr$labsampnum)]
nc$lower_depth = NCSS_lyr$hzn_bot[match(nc$labsampnum,NCSS_lyr$labsampnum)]
nc$hzn_desgn = NCSS_lyr$hzn_desgn[match(nc$labsampnum,NCSS_lyr$labsampnum)]

# Calculate derived field: thickness of horizon in cm
nc$thickness = nc$lower_depth - nc$upper_depth

# Merge profile and site ID information
nc$profile_id = NCSS_lyr$pedon_key[match(nc$labsampnum,NCSS_lyr$labsampnum)]
nc$site_key = NCSS_lyr$site_key[match(nc$labsampnum,NCSS_lyr$labsampnum)]

#-------------------------------------------------------------------------------
# Profile summary prep

# pre-allocate "target" for profile summary data
nc_pedons = data.frame(profile_id = unique(nc$profile_id))

# Merge in location data using the site ID 
# (The first match is OK because profiles are nested within site)
nc_pedons$site_key = NCSS_lyr$site_key[match(nc_pedons$profile_id,NCSS_lyr$pedon_key)]
nc_pedons$Lat = NCSS_site$latitude_std_decimal_degrees[match(nc_pedons$site_key,NCSS_site$site_key)]
nc_pedons$Lon = NCSS_site$longitude_std_decimal_degrees[match(nc_pedons$site_key,NCSS_site$site_key)]

# Exclude data with no coordinates, convert to sf object
nc_pedons = nc_pedons[!is.na(nc_pedons$Lon)&!is.na(nc_pedons$Lat),]
nc_pedons = st_as_sf(nc_pedons,coords =c("Lon","Lat"),crs=wgs_latlon,remove=F)

# load political boundaries of lower US 48 states
usa = st_read("political/cb_2016_us_nation_5m/cb_2016_us_nation_5m.shp","cb_2016_us_nation_5m")
usa = st_transform(usa,wgs_latlon)
usa = st_crop(usa,xmin=-125,ymin=20,xmax=-60,ymax=50)
usa = st_union(usa)

# exclude pedons outside the usa lower 48
nc_pedons = nc_pedons[st_intersects(nc_pedons,usa,sparse=F),]

#-------------------------------------------------------------------------------
# loop through profiles computing depth-weighted averages (store in new dataframe)

cat("\n\nComputing depth-weighted averages for the NCSS pedons\n\n")
nc_pedons_100cm = apply_depthwtavg(nc_pedons,nc,vars=extractvars,0,100)

# append new columns with DWA outputs
nc_pedons$pH100cm = nc_pedons_100cm$ph_h2o
nc_pedons$CaX100cm = nc_pedons_100cm$ca_nh4_ph_7
nc_pedons$MgX100cm = nc_pedons_100cm$mg_nh4_ph_7
nc_pedons$NaX100cm = nc_pedons_100cm$na_nh4_ph_7
nc_pedons$KX100cm = nc_pedons_100cm$k_nh4_ph_7
nc_pedons$AlX100cm = nc_pedons_100cm$aluminum_kcl_extractable
nc_pedons$CEC100cm = nc_pedons_100cm$cec_nh4_ph_7
nc_pedons$BS100cm = nc_pedons_100cm$base_sat_nh4oac_ph_7

# ECEC, sum of cations (cmolC kg-1)
nc_pedons$ECEC100cm = nc_pedons$CaX100cm + nc_pedons$MgX100cm + nc_pedons$NaX100cm + nc_pedons$KX100cm + nc_pedons$AlX100cm



# Profiles where pH could not be averaged have NA values and are excluded
nc_pedons = nc_pedons[!is.na(nc_pedons$pH100cm),]

#-------------------------------------------------------------------------------
# collect spatially random sample, based on binning into 1 DD cells

# lat/lon grid cell ID
nc_pedons$gc = paste(round(nc_pedons$Lat),round(nc_pedons$Lon),sep="")

# count in each grid cell
counts = as.data.frame(table(nc_pedons$gc))

# probability of sampling each point is inverse to count in grid cell
counts$weights = 1/counts$Freq

# add sampling weights column
nc_pedons$weights = counts$weights[match(nc_pedons$gc,counts$Var1)]

# take random sample with replacement (n = 6,000)
nc_rs = nc_pedons[sample(1:nrow(nc_pedons),6000,prob=nc_pedons$weights,replace=T),]

# clean workspace
rm(list=ls()[!ls()%in%c("nc_rs",retained_objects)])

# save output in data directory
save.image(paste("outputs/nc_rs_",date_stamp,".Rdata",sep=""))

setwd(script_dir)

