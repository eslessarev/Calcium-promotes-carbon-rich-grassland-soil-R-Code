# SLP_IDW
# Eric Slessarev
# 5/12/25

# SLP_IDW()
# function to perform inverse distance weighting
# interpolate an arbitrary number of variables observed at from_points
# return interpolated values at to_points
# option to exclude numeric variables listed in exclude_cols (otherwise run by default)
# can specify neighborhood size in km (50 by default)

# inputs: 
# ds = data set to be interpolated to (locations of query)
# SLP = north american soil geochemical landscapes project sample points
# neighsize = neighborhood size (km)

SLP_IDW = function(ds,SLP,neighsize=50){
  
  # subset data set to only include points with neighbors

  # Don't perform weighting on coordinates or ID columns
  excludecols = c("Latitude","Longitude","SiteID","A_LabID")
  numcols = sapply(SLP,class)=="numeric" & !colnames(SLP)%in%excludecols
  varnames = colnames(SLP)[numcols]
  

  SLP_coords = st_as_sf(SLP,coords=c("Longitude","Latitude"),crs=st_crs(4326),remove=F)
  
  # loop through ds and calculate means of neighbors within radius neighsize
  # weights are 1/D^2
  cat("Obtaining mineralogy by inverse distance weighting\n\n")
  for(i in 1:length(varnames)){
    varname = varnames[i]
    
    cat("\r\tvariable: ",varname,"\n")
    # inverse distance weighting with parameter = 2 (weights are 1/D^2)
    
    idw_pred = idw(formula=as.formula(eval(parse(text=paste(varname,"~1",sep="")))),
                             locations=SLP_coords,newdata=ds,maxdist=neighsize,idp = 2)
    
    # append interpolated variable
    
    ds[,varname] = st_drop_geometry(idw_pred)[,"var1.pred"]

    # report progress
    pct = as.character(round(100*i/(length(varnames)),1))
    pct = paste(pct,paste(rep(" ",4-nchar(pct)),collapse=""),sep="")
    cat("\r\t",pct,"% complete\n")
  }
  
  return(ds)
}

