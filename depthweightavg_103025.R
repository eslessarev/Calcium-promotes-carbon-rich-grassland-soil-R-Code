# depthwtavg.R
# Eric Slessarev
# 05/12/25

# script creates depthwtavg() function
# function calculates depth weighted average of a soil property on a profile
# inputs:
# profID = profile ID (string)
# vars = names of variables to be averaged (character vector)
# ds = soil profile data set (data frame, each row is a layer)
# min_depth = top of depth interval to be averaged
# max depth = maximum depth to be averaged (numeric, cm)

# output:
# a list with the following elements:
# dwa = depth weighted average(s)
# mindepth = the upper bound of the interval that was averaged (should equal input mindepth) (cm)
# maxdepth  = lower bound of the interval being averaged (could be less than maxdepth) (cm)
# pthick = thickness averaged (cm)

depthwtavg = function(profID,vars,ds,min_depth=0, max_depth = 100){
  
  # Identify profile
  prof = ds[ds$profile_id == profID,]
  
  # Set NA output in case the profile fails
  NA_output = list(dwa=NA,maxdepth=NA,mindepth=NA,pthick=NA)
  
  
  #-----------------------------------------------------------------------------
  # Exclude horizons with zero or negative thickness
  prof = prof[!is.na(prof$thickness) & prof$thickness > 0,]
  
  # if no horizons remain, return NA
  if(nrow(prof)==0){
    return(NA_output)
  } 
  
  #-----------------------------------------------------------------------------
  # Exclude O horizons (identified by nomenclature), fail if no horizons remain
  prof = prof[!grepl("O",prof$hzn_desgn),]
  
  # if no horizons remain, return NA
  if(nrow(prof)==0){
    return(NA_output)
  }  
  
  #-----------------------------------------------------------------------------
  # Exclude horizons that have one or more boundary that is not shared, fail if no horizons remain
  
  # determine whether horizons share boundaries with other horizons (lower depths must match upper depths)
  prof$contig = prof$upper_depth %in% c(prof$lower_depth,min(prof$upper_depth)) &
    prof$lower_depth %in% c(prof$upper_depth,max(prof$lower_depth))
  
  # remove horizons that do not share boundaries with other horizons
  prof = prof[prof$contig,]
  
  # if no horizons remain, return NA
  if(nrow(prof)==0){
    return(NA_output)
  } 
  
  #-----------------------------------------------------------------------------
  # Average duplicated horizons (horizons sharing top and bottom boundaries)
  
  # create unique depth interval code
  prof$udepthcode = paste(prof$upper_depth,prof$lower_depth,sep="_") 

  # get indices of numeric columns
  numcols = sapply(prof,class)=="numeric" 
  
  # aggregate numeric columns by unique depth ID
  prof_ag = aggregate(prof[,numcols],list(udepthcode=prof$udepthcode),mean,na.rm=T)
  
  # replace numeric columns with averaged numeric columns
  prof = cbind(prof[match(prof_ag$udepthcode,prof$udepthcode),!numcols],prof_ag)
    
  #-----------------------------------------------------------------------------
  # Only non-overlapping profiles
  is_non_overlap = sum(prof$thickness) == (max(prof$lower_depth) - min(prof$upper_depth))
    
  # if not non-overlapping, return NA
  if(!is_non_overlap){
    return(NA_output)
  } 
  
  #-----------------------------------------------------------------------------
  # Only include profiles that meet depth criterion or terminate in a C or R horizon
  
  # does the profile terminate in a C or R?
  terminate_early = grepl("C",prof$hzn_desgn[which.max(prof$lower_depth)]) |
    grepl("R",prof$hzn_desgn[which.max(prof$lower_depth)])
  
  # is the profile deep enough?
  is_deep = (sum(prof$thickness) >= max_depth) | (terminate_early & (sum(prof$thickness) >= min_depth))
    
  # if not deep enough, return NA
  if(!is_deep){
    return(NA_output)
  }
      
  #-----------------------------------------------------------------------------
  # shift depths to accommodate excluded O horizons
  prof$upper_depth_shift = prof$upper_depth - min(prof$upper_depth)
  prof$lower_depth_shift = prof$lower_depth - min(prof$upper_depth)
      
  # remove horizons that fall outside max and min depth
  prof = prof[prof$upper_depth_shift < max_depth & prof$lower_depth_shift > min_depth,]
  
  # if no horizons remain, return NA
  if(nrow(prof)==0){
    return(NA_output)
  } 
  
  # reset bounds of truncated horizons
  prof$lower_depth_shift[prof$lower_depth_shift>max_depth] = max_depth
  prof$upper_depth_shift[prof$upper_depth_shift<min_depth] = min_depth
  
  # recalculate thickness given truncation
  prof$thickness_trunc = prof$lower_depth_shift - prof$upper_depth_shift
      
  # obtain weights based on truncated thicknesses
  wts = prof$thickness_trunc/sum(prof$thickness_trunc)
      
  # obtain depth-weighted average
  if(length(vars)==1){
    dwa =  sum(wts*prof[,vars])
  }else{
    dwa = apply(wts*prof[,vars],2,sum)
  }
  
  # obtain max depth and min depth stats (original depth coordinates)
  maxdepth = max(prof$lower_depth)
  mindepth = min(prof$upper_depth)
  
  # obtain total profile thickness
  pthick = max(prof$lower_depth_shift) - min(prof$upper_depth_shift)

  return(list(dwa=dwa,maxdepth=maxdepth,mindepth=mindepth,pthick=pthick))
}
