# apply_depthwtavg.R
# Eric Slessarev
# 05/12/25

# Function to apply depth weighted averages to a data frame of pedon layers

# inputs:
# ds_target is a data frame where each row corresponds to a pedon given by field pedon_id
# ds is a data frame of individual layers/samples that matches by pedon_id
# vars is a character vector with the variables to be averaged (must be column names of ds)
# mindepth is upper depth bound for computing depth weighted averages
# maxdepth is the maximum depth for computing depth weighted averages

# output: ds_target with depth weighted average and depth stats attached
# columns added to ds_target inherited from depthwtavg():
# columns with names taken from vars: depth weighted average(s)
# mindepth = the upper bound of the interval that was averaged (should equal input mindepth) (cm)
# maxdepth  = lower bound of the interval being averaged (could be less than maxdepth) (cm)
# pthick = thickness averaged (cm)


apply_depthwtavg = function(ds_target,ds,vars,mindepth,maxdepth){
  
  # list and count profiles
  profs = unique(ds_target$profile_id)
  nprof = length(profs)
  
  # pre-allocate data frame
  ds_target$maxdepth = rep(NA,nrow(ds_target))
  ds_target$mindepth = rep(NA,nrow(ds_target))
  ds_target$pthick = rep(NA,nrow(ds_target))
  for(var in vars){
    ds_target[,var] = rep(NA,nrow(ds_target))
  }

  # loop through pedons computing depth weighted averages
  for(j in 1:nprof){
    
    # do depth weighted averaging
    dwa = depthwtavg(profs[j],vars,ds=ds,min_depth=mindepth,max_depth=maxdepth)
    
    # store results
    ds_target[j,vars] = dwa$dwa
    ds_target$maxdepth[j] = dwa$maxdepth
    ds_target$mindepth[j] = dwa$mindepth
    ds_target$pthick[j] = dwa$pthick
    
    # report progress
    pct = as.character(round(100*j/(nprof),1))
    pct = paste(pct,paste(rep(" ",4-nchar(pct)),collapse=""),sep="")
    cat("\r\t",pct,"% complete\n\b")
  }
  return(ds_target)
}



