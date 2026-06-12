# alternate_ions_carbon_analysis.R
# Eric Slessarev
# 6/11/25

# This script runs statistical analyses to link Ca with A-horizon SOC
# requires that counterfactual scenarios have been run 
# in this alternate version CEC is corrected for OM contribution (CECc is substituted)

setwd(data_dir)

# define attach_add_stats()
# function for calculating additional environmental/soil variables upstream of regression
attach_add_stats = function(ds){
  
  # calculate silt + clay
  ds$slcl =  100 - ds$sand_natsgo 
  
  # total exchangeable Ca and non-Ca exchange pool (use CECc, which has been corrected for OM contribution)
  ds$eCa = ds$bCa*ds$CECc_natsgo
  ds$nCa = (1-ds$bCa)*ds$CECc_natsgo
  
  # base saturation
  ds$Bsat = 100*(1 - ds$bAl - ds$bH)
  
  # NPP
  ds$NPP = ds$MOD17
  ds$logNPP = log10(ds$MOD17)
  
  # append lat/lon as columns
  ds = cbind(ds,st_coordinates(ds))
  ds = st_drop_geometry(ds)
  ds = ds[,!grepl("geom",colnames(ds))]
  
  if("SOCstockA"%in%colnames(ds)){
   ds$logSOCstockA = log10(ds$SOCstockA)
  }
  
  return(ds)
}


# function for BCA confidence intervals
# (copied from package "coxed", which is no longer supported)

bca = function(theta, conf.level = 0.95){
  low = (1 - conf.level)/2
  high = 1 - low
  sims = length(theta)
  z.inv = length(theta[theta < mean(theta)])/sims
  z = qnorm(z.inv)
  U = (sims - 1) * (mean(theta, na.rm=TRUE) - theta)
  top = sum(U^3)
  under = 6 * (sum(U^2))^{3/2}
  a = top / under
  lower.inv =  pnorm(z + (z + qnorm(low))/(1 - a * (z + qnorm(low))))
  lower = quantile(theta, lower.inv, names=FALSE)
  upper.inv =  pnorm(z + (z + qnorm(high))/(1 - a * (z + qnorm(high))))
  upper = quantile(theta, upper.inv, names=FALSE)
  return(c(lower, upper))
}



#===============================================================================
# (1) MOLLISOLS
#===============================================================================

# setup
run_PI_con = attach_add_stats(grid10km_CF$run_PI_con)
run_PI_mCW = attach_add_stats(grid10km_CF$run_PI_mCW)
run_PI_mSW = attach_add_stats(grid10km_CF$run_PI_mSW)
run_PI_mW = attach_add_stats(grid10km_CF$run_PI_mW)
run_PI_mDE = attach_add_stats(grid10km_CF$run_PI_mDE)
run_PI_mGL = attach_add_stats(grid10km_CF$run_PI_con)
run_PI_mGL$gl = rep(F,nrow(run_PI_mGL))

run_ref_con = attach_add_stats(grid10km_CF$ans_ref)



#===============================================================================
# (2) SOC
#===============================================================================
# setup
SOC_PI_con = attach_add_stats(SOC_CF$run_PI_con)
SOC_PI_mCW = attach_add_stats(SOC_CF$run_PI_mCW)
SOC_PI_mSW = attach_add_stats(SOC_CF$run_PI_mSW)
SOC_PI_mW = attach_add_stats(SOC_CF$run_PI_mW)
SOC_PI_mDE = attach_add_stats(SOC_CF$run_PI_mDE)
SOC_PI_mGL = attach_add_stats(SOC_CF$run_PI_con)
SOC_PI_mGL$gl = rep(0,nrow(SOC_PI_mGL))
SOC_ref_con = attach_add_stats(SOC_CF$ans_ref)


#-------------------------------------------------------------------------------
# run statistics 
SOC_formula = formula("logSOCstockA ~ gl + eCa + nCa + MAT + slcl + DC + logNPP + MAP + pH")

# fit model with scaled coefficients
SOC_model0_full = lm(SOC_formula,data=standardize(SOC_ref_con,two_sd=T))
SOCm_summary = summary(SOC_model0_full)
coef_std_SOC0_full = SOC_model0_full$coefficients[2:10]

# fit unscaled model
SOC_model1_full = lm(SOC_formula,data=SOC_ref_con)

# fit random forest as prediction accuracy benchmark ("upper limit" on R2)
SOC_RF_full = ranger(SOC_formula,data=SOC_ref_con)
LM_r2 = summary(SOC_model1_full)$r.squared
RF_r2 = cor(SOC_ref_con$logSOCstockA,SOC_RF_full$predictions)^2

# predict to CONUS (kg C m-2)
run_PI_con$soc_pred_con = 10^predict(SOC_model1_full,newdata=run_PI_con)
run_PI_con$soc_pred_mCW = 10^predict(SOC_model1_full,newdata=run_PI_mCW) 
run_PI_con$soc_pred_mSW = 10^predict(SOC_model1_full,newdata=run_PI_mSW)
run_PI_con$soc_pred_mDE = 10^predict(SOC_model1_full,newdata=run_PI_mDE)
run_PI_con$soc_pred_mW = 10^predict(SOC_model1_full,newdata=run_PI_mW)
run_PI_con$soc_pred_mGL = 10^predict(SOC_model1_full,newdata=run_PI_mGL)


# compute total non-Mollisol A horizon stocks, in Pg
stocks_full_nonmoll = c(sum((run_PI_con$area*run_PI_con$soc_pred_con)[!run_PI_con$mollisol],na.rm=T),
                     sum((run_PI_con$area*run_PI_con$soc_pred_mCW)[!run_PI_con$mollisol],na.rm=T),
                     sum((run_PI_con$area*run_PI_con$soc_pred_mSW)[!run_PI_con$mollisol],na.rm=T),
                     sum((run_PI_con$area*run_PI_con$soc_pred_mW)[!run_PI_con$mollisol],na.rm=T),
                     sum((run_PI_con$area*run_PI_con$soc_pred_mDE)[!run_PI_con$mollisol],na.rm=T),
                     sum((run_PI_con$area*run_PI_con$soc_pred_mGL)[!run_PI_con$mollisol],na.rm=T))*1e-12

# get change in non-Mollisol stocks relative to control (%)
Dstocks_full_nonmoll = data.frame(mCW = 100*(stocks_full_nonmoll[2]-stocks_full_nonmoll[1])/stocks_full_nonmoll[1],
                               mSW = 100*(stocks_full_nonmoll[3]-stocks_full_nonmoll[1])/stocks_full_nonmoll[1],
                               mW = 100*(stocks_full_nonmoll[4]-stocks_full_nonmoll[1])/stocks_full_nonmoll[1],
                               mDE = 100*(stocks_full_nonmoll[5]-stocks_full_nonmoll[1])/stocks_full_nonmoll[1],
                               mGL = 100*(stocks_full_nonmoll[6]-stocks_full_nonmoll[1])/stocks_full_nonmoll[1])

# compute total Mollisol A horizon stocks, in Pg
stocks_full_moll = c(sum((run_PI_con$area*run_PI_con$soc_pred_con)[run_PI_con$mollisol],na.rm=T),
                     sum((run_PI_con$area*run_PI_con$soc_pred_mCW)[run_PI_con$mollisol],na.rm=T),
                     sum((run_PI_con$area*run_PI_con$soc_pred_mSW)[run_PI_con$mollisol],na.rm=T),
                     sum((run_PI_con$area*run_PI_con$soc_pred_mW)[run_PI_con$mollisol],na.rm=T),
                     sum((run_PI_con$area*run_PI_con$soc_pred_mDE)[run_PI_con$mollisol],na.rm=T),
                     sum((run_PI_con$area*run_PI_con$soc_pred_mGL)[run_PI_con$mollisol],na.rm=T))*1e-12

# get change in stocks relative to control (%)
Dstocks_full_moll = data.frame(mCW = 100*(stocks_full_moll[2]-stocks_full_moll[1])/stocks_full_moll[1],
                          mSW = 100*(stocks_full_moll[3]-stocks_full_moll[1])/stocks_full_moll[1],
                          mW = 100*(stocks_full_moll[4]-stocks_full_moll[1])/stocks_full_moll[1],
                          mDE = 100*(stocks_full_moll[5]-stocks_full_moll[1])/stocks_full_moll[1],
                          mGL = 100*(stocks_full_moll[6]-stocks_full_moll[1])/stocks_full_moll[1])


#-------------------------------------------------------------------------------
# blocked bootstrap for SOC

# set up blocks for bootstrapping
blocks = paste(round(SOC_PI_con$X/2),round(SOC_PI_con$Y/2),sep="_")
block_IDs = unique(blocks)

# set number of bootstrap replicates
nboot = 1000

coef_std = matrix(NA,nboot,10)
stocks_nonmoll = matrix(NA,nboot,6)
stocks_moll = matrix(NA,nboot,6)

for(i in 1:nboot){
  cat("bootstrapping SOC",100*i/nboot,"% complete\n\n")
  
  # random sample of blocks with replacement
  rs = sample(block_IDs,replace=T)
  block_count = as.data.frame(table(rs))
  block_rep = block_count$Freq[match(blocks,block_count$rs)]
  block_rep[is.na(block_rep)] = 0
  indices = rep(1:nrow(SOC_ref_con),times=block_rep) 
  
  SOC_ref_con_boot = SOC_ref_con[indices,]

  # fit model with scaled coefficients
  mollisol_model0 = lm(SOC_formula,data=standardize(SOC_ref_con_boot,two_sd=T))
  coef_std[i,] = mollisol_model0$coefficients[1:10]
  
  # fit model with unscaled coefficients
  mollisol_model1 = lm(SOC_formula,data=SOC_ref_con_boot)
  
  # predict to CONUS
  pred_con_i = 10^predict(mollisol_model1,newdata=run_PI_con)
  pred_mCW_i = 10^predict(mollisol_model1,newdata=run_PI_mCW)
  pred_mSW_i = 10^predict(mollisol_model1,newdata=run_PI_mSW)
  pred_mW_i = 10^predict(mollisol_model1,newdata=run_PI_mW)
  pred_mDE_i = 10^predict(mollisol_model1,newdata=run_PI_mDE)
  pred_mGL_i = 10^predict(mollisol_model1,newdata=run_PI_mGL)
  
  # compute stocks for CONUS
  stocks_nonmoll[i,] = c(sum((run_PI_con$area*pred_con_i)[!run_PI_con$mollisol],na.rm=T),
                 sum((run_PI_mCW$area*pred_mCW_i)[!run_PI_con$mollisol],na.rm=T),
                 sum((run_PI_mSW$area*pred_mSW_i)[!run_PI_con$mollisol],na.rm=T),
                 sum((run_PI_mW$area*pred_mW_i)[!run_PI_con$mollisol],na.rm=T),
                 sum((run_PI_mDE$area*pred_mDE_i)[!run_PI_con$mollisol],na.rm=T),
                 sum((run_PI_mGL$area*pred_mGL_i)[!run_PI_con$mollisol],na.rm=T))*1e-12
  
  # predict stocks for Mollisol sub-area of CONUS
  stocks_moll[i,] = c(sum((run_PI_con$area*pred_con_i)[run_PI_con$mollisol],na.rm=T),
                 sum((run_PI_mCW$area*pred_mCW_i)[run_PI_mCW$mollisol],na.rm=T),
                 sum((run_PI_mSW$area*pred_mSW_i)[run_PI_mSW$mollisol],na.rm=T),
                 sum((run_PI_mW$area*pred_mW_i)[run_PI_mW$mollisol],na.rm=T),
                 sum((run_PI_mDE$area*pred_mDE_i)[run_PI_mDE$mollisol],na.rm=T),
                 sum((run_PI_mGL$area*pred_mGL_i)[run_PI_mGL$mollisol],na.rm=T))*1e-12
}

# get change in stocks relative to control (%), CONUS
Dstocks = data.frame(mCW = 100*(stocks_nonmoll[,2]-stocks_nonmoll[,1])/stocks_nonmoll[,1],
                     mSW = 100*(stocks_nonmoll[,3]-stocks_nonmoll[,1])/stocks_nonmoll[,1],
                     mW = 100*(stocks_nonmoll[,4]-stocks_nonmoll[,1])/stocks_nonmoll[,1],
                     mDE = 100*(stocks_nonmoll[,5]-stocks_nonmoll[,1])/stocks_nonmoll[,1],
                     mgl = 100*(stocks_nonmoll[,6]-stocks_nonmoll[,1])/stocks_nonmoll[,1])

# get change in stocks relative to control (%), Mollisols
Dstocks_moll = data.frame(mCW = 100*(stocks_moll[,2]-stocks_moll[,1])/stocks_moll[,1],
                     mSW = 100*(stocks_moll[,3]-stocks_moll[,1])/stocks_moll[,1],
                     mW = 100*(stocks_moll[,4]-stocks_moll[,1])/stocks_moll[,1],
                     mDE = 100*(stocks_moll[,5]-stocks_moll[,1])/stocks_moll[,1],
                     mgl = 100*(stocks_moll[,6]-stocks_moll[,1])/stocks_moll[,1])

# compute BCA CIs for regression coefficients and stock changes
coef_CIs = apply(coef_std,2,bca)
Dstocks_nonmoll_CIs = apply(Dstocks,2,bca)
Dstocks_moll_CIs = apply(Dstocks_moll,2,bca)

Dstocks_diff = Dstocks_full_moll-Dstocks_full_nonmoll
Dstocks_diff_CIs = apply(Dstocks_moll-Dstocks,2,bca)



# save results
save.image(paste("outputs/alternate_stats_out_",date_stamp,".Rdata",sep=""))
setwd(script_dir)

