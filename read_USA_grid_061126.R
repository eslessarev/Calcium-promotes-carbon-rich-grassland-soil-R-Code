# read_USA_grid.R
# Eric Slessarev
# 6/11/26

# set-up for extracting parameters at RaCA sites and 10km grid

# set data directory (pre-specified by user)
setwd(data_dir)

#-------------------------------------------------------------------------------
# (1) read RaCA data

# pedons
RaCA_ped = read.csv("RaCA/RaCA_SOC_pedons.csv")

# locations
RaCA_loc = read.csv("RaCA/RaCA_general_location.csv")

# layers
RaCA_lyr = read.csv("RaCA/RaCA_samples.csv")

# inorganic carbon
RaCA_lyr$IC = RaCA_lyr$caco3*(mass("C")/mass("CaCO3"))

# set IC to zero where not quantified (RaCA was screened prior to measuring IC)
RaCA_lyr$IC[is.na(RaCA_lyr$IC)] = 0

# calculate organic C
RaCA_lyr$OC = RaCA_lyr$c_tot_ncs - RaCA_lyr$IC

# set OC to zero where IC exceeds OC
RaCA_lyr$OC[RaCA_lyr$OC< 0 ] = 0

# calculate thickness of each layer
RaCA_lyr$thick = RaCA_lyr$BOT-RaCA_lyr$TOP

# calculate mass of each layer (kg m-2)
RaCA_lyr$lyr_mass = (RaCA_lyr$thick/100)*RaCA_lyr$Bulkdensity*1000 # kg m-2

# calculate SOC stock in each layer (kg C m-2)
RaCA_lyr$lyr_SOC = RaCA_lyr$lyr_mass*(RaCA_lyr$OC/100)

# get all A horizons
RaCA_A = RaCA_lyr[substr(RaCA_lyr$hzname,1,1)%in%c("A"),]

# get A horizon SOC stock of each profile
RaCA_A_ped = aggregate(RaCA_A$lyr_SOC,list(upedon=RaCA_A$upedon),sum)

# append OC data to pedon table
RaCA_ped$SOCstockA = RaCA_A_ped$x[match(RaCA_ped$upedon,RaCA_A_ped$upedon)]

# eliminate points with no OC data
RaCA_ped = RaCA_ped[!is.na(RaCA_ped$SOCstockA),]

#-------------------------------------------------------------------------------
# geospatial setup for RaCA

# merge pedon table with site table to get coordinates
RaCA_ped = merge(RaCA_ped,RaCA_loc, by.x="rcasiteid",by.y="RaCA_Id")

# create an sf object where each point is a pedon
RaCA_ped = st_as_sf(RaCA_ped,coords=c("Gen_long","Gen_lat"))
st_crs(RaCA_ped) = st_crs(4326)

#-------------------------------------------------------------------------------
# (2) add NCSS data

# Geodatabase for all NCSS data
NCSS_geo = "NCSS/ncss_labdatafgdb/ncss_labdata.gdb"

# Load the data
NCSS_chem = st_read(NCSS_geo,"lab_chemical_properties")
NCSS_lyr = st_read(NCSS_geo,"lab_layer")
NCSS_site = st_read(NCSS_geo,"lab_site")
NCSS_phys = st_read(NCSS_geo,"lab_physical_properties")

# only consider A horizons
NCSS_lyr = NCSS_lyr[NCSS_lyr$hzn_master=="A",]

# set OC as "estimated organic carbon" field
NCSS_lyr$OC = NCSS_chem$estimated_organic_carbon[match(NCSS_lyr$labsampnum,NCSS_chem$labsampnum)]

# where "OC" is NA, use Walkley Black data
NCSS_lyr$OC_WB = NCSS_chem$organic_carbon_walkley_black[match(NCSS_lyr$labsampnum,NCSS_chem$labsampnum)]
NCSS_lyr$OC[is.na(NCSS_lyr$OC)] = NCSS_lyr$OC_WB[is.na(NCSS_lyr$OC)]

# bulk density
NCSS_lyr$Bulkdensity = NCSS_phys$bulk_density_oven_dry[match(NCSS_lyr$labsampnum,NCSS_phys$labsampnum)]

# rock fragment percentage
NCSS_lyr$frag_pct = NCSS_phys$total_frag_wt_pct_gt_2_mm_ws[match(NCSS_lyr$labsampnum,NCSS_phys$labsampnum)]

# assume no rock fragments where they were not reported
NCSS_lyr$frag_pct[is.na(NCSS_lyr$frag_pct)] = 0

# calculate thickness of each layer
NCSS_lyr$thick = NCSS_lyr$hzn_bot - NCSS_lyr$hzn_top

# rock volume (m3 kg-1 <2mm soil)
NCSS_lyr$frag_sp_vol = (1/2.65)*(NCSS_lyr$frag_pct/100)*1000*1e-6

# specific volume of 2mm soil (m3 kg-1 <2mm soil)
NCSS_lyr$soil_sp_vol = (1/NCSS_lyr$Bulkdensity)*1000*1e-6

# rock volume fraction
NCSS_lyr$frag_vfrac = NCSS_lyr$frag_sp_vol/(NCSS_lyr$frag_sp_vol + NCSS_lyr$soil_sp_vol)

# volume of 2mm soil in layer (m3)
NCSS_lyr$lyr_vol_2mm = (1-NCSS_lyr$frag_vfrac)*(NCSS_lyr$thick/100)

# calculate mass of 2mm soil in each layer (kg m-2)
NCSS_lyr$lyr_mass = NCSS_lyr$lyr_vol_2mm*NCSS_lyr$Bulkdensity*1000 # kg m-2

# calculate SOC stock in each layer (kg C m-2)
NCSS_lyr$SOCstockA = NCSS_lyr$lyr_mass*(NCSS_lyr$OC/100)

# sum all A horizons for each pedon
NCSS_ped = aggregate(NCSS_lyr$SOCstockA,list(NCSS_lyr$pedon_key),sum)
colnames(NCSS_ped) = c("site_key","SOCstockA")

# append coordinates
NCSS_ped$lat = NCSS_site$latitude_std_decimal_degrees[match(NCSS_ped$site_key,NCSS_site$site_key)]
NCSS_ped$lon = NCSS_site$longitude_std_decimal_degrees[match(NCSS_ped$site_key,NCSS_site$site_key)]

# exclude pedons without coordinates or SOC stock data
NCSS_ped = NCSS_ped[!is.na(NCSS_ped$SOCstockA),]
NCSS_ped = NCSS_ped[NCSS_ped$SOCstockA>0,] 
NCSS_ped = NCSS_ped[!is.na(NCSS_ped$lon) & !is.na(NCSS_ped$lat),] 

NCSS_ped = st_as_sf(NCSS_ped,coords=c("lon","lat"))
st_crs(NCSS_ped) = st_crs(4326)

# combine the RACA and NCSS data
NCSS_ped = NCSS_ped[c("SOCstockA","geometry")]
RaCA_ped = RaCA_ped[c("SOCstockA","geometry")]
USA_ped = rbind(RaCA_ped,NCSS_ped)

# crop out locations outside the study area
USA_ped = st_crop(USA_ped,ext(c(-130,-65,20,51)))


#-------------------------------------------------------------------------------
# create ~10 km grid for mapping outputs of model continuously

# set CRS of template
gcrs = st_crs(4326)

# set extent of template
etmp = c(-125,-67,25,50)

# get resolution of template
rtmp = 300/60/60

xvals = seq(etmp[1]+rtmp/2,etmp[2]-rtmp/2,by=rtmp)
yvals = seq(etmp[3]+rtmp/2,etmp[4]-rtmp/2,by=rtmp)

# get cell areas
grid10km_rast = rast(nrows=length(yvals),ncols=length(xvals),nlyrs=1,
                     xmin=etmp[1],xmax=etmp[2],ymin=etmp[3],ymax=etmp[4])
grid10km_areas = cellSize(grid10km_rast)

grid10km = data.frame(xyFromCell(grid10km_rast,cell=1:(length(xvals)*length(yvals))))
grid10km$area = c(as.matrix(grid10km_areas))

# create sf object with coordinates
grid10km = st_as_sf(grid10km,coords=c("x","y"))
st_crs(grid10km) = gcrs

# load political boundaries
usa = st_read("political/cb_2016_us_nation_5m/cb_2016_us_nation_5m.shp","cb_2016_us_nation_5m")
usa = st_transform(usa,st_crs(4326))
usa = st_crop(usa,xmin=-125,ymin=20,xmax=-60,ymax=50)
usa = st_union(usa)

# exclude points outside the USA lower 48 states
grid10km = grid10km[st_intersects(grid10km,usa,sparse=F),]

# remove extra stuff
rm(list=ls()[!ls()%in%c("USA_ped","grid10km",retained_objects,"attach_parameters")])

# save output
save.image(paste("outputs/USA_grid10km_",date_stamp,".Rdata",sep=""))
