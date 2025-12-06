# get_dep.R
# Eric Slessarev
# 5/12/25

# getdep()
# function to read and average deposition data from EPA NTN
# https://nadp.slh.wisc.edu/committees/tdep/#tdep-maps;  https://doi.org/10.5194/gmd-142867-2021
# https://doi.org/10.1016/j.atmosenv.2014.04.008

# inputs:
# el = element of interest
# ds = dataset of points to query (sf object / data frame)
# dir = directory where deposition data are stored (each element gets its own folder)
# ref_years = years to average

# outputs: 
# ds with dry dep (ddep) and wet dep (wdep) columns attached for specified element (mol m-2 y-1)

getdep=function(el,ds,dir,ref_years){
  olddir = getwd()
  setwd(paste(dir,el,sep=""))
  ell = casefold(el)
  
  dep_ref = rep(0,nrow(ds))
  for(year in ref_years){
    dep_y = extract(rast(paste(ell,"_tw-",year,".tif",sep="")),ds,ID=F) # extract data
    dep_y = dep_y*1000/mass(el)/10000 # convert from kg ha-1 y-1 to mol m-2 y-1
    dep_ref = dep_ref + dep_y/length(ref_years)
  }
  
  
  ddep_ref = rep(0,nrow(ds))
  for(year in ref_years){
    ddep_y = extract(rast(paste(ell,"_dw-",year,".tif",sep="")),ds,ID=F) # extract data
    ddep_y = dep_y*1000/mass(el)/10000 # convert from kg ha-1 y-1 to mol m-2 y-1
    ddep_ref = ddep_ref + ddep_y/length(ref_years)
  }
  
  ds[,paste(el,"_ddep_ref",sep="")] = ddep_ref
  
  ds[,paste(el,"_wdep_ref",sep="")] = dep_ref - ddep_ref
  
  ds = st_transform(ds,st_crs(4326))
  setwd(olddir)
  return(ds)
}