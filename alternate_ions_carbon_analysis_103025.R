# alternate ions carbon analysis
# uses SOC-corrected CEC
# Eric Slessarev
# 10/30/25

# This script runs statistical analyses to link Ca with Mollisols and A-horizon SOC
# requires that counterfactuals have been run 

setwd(data_dir)

# define attach_add_stats()
# function for calculating additional environmental/soil variables
attach_add_stats = function(ds){
  
  # calculate silt + clay
  ds$slcl =  100 - ds$sand_natsgo 
  
  # total exchangeable Ca and non-Ca exchange pool
  ds$eCa = ds$bCa*ds$CECc_natsgo
  ds$nCa = (1-ds$bCa)*ds$CECc_natsgo
  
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




#===============================================================================
# (1) SOC
#===============================================================================
# setup
run_PI_con = attach_add_stats(grid10km_CF$run_PI_con)
run_PI_mCW = attach_add_stats(grid10km_CF$run_PI_mCW)
run_PI_mSW = attach_add_stats(grid10km_CF$run_PI_mSW)
run_PI_mW = attach_add_stats(grid10km_CF$run_PI_mW)
run_PI_mDE = attach_add_stats(grid10km_CF$run_PI_mDE)
run_PI_mGL = attach_add_stats(grid10km_CF$run_PI_con)
run_PI_mGL$gl = rep(F,nrow(run_PI_mGL))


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
SOC_formula = formula("logSOCstockA ~ gl + eCa + nCa + MAT + slcl + DC + logNPP + MAP")

# fit model with scaled coefficients
SOC_model0_full = lm(SOC_formula,data=standardize(SOC_ref_con,two_sd=T))
SOCm_summary = summary(SOC_model0_full)
coef_std_SOC0_full = SOC_model0_full$coefficients[2:9]

# fit unscaled model
SOC_model1_full = lm(SOC_formula,data=SOC_ref_con)

# predict to CONUS (kg C m-2)
run_PI_con$soc_pred_con = 10^predict(SOC_model1_full,newdata=run_PI_con)
run_PI_con$soc_pred_mCW = 10^predict(SOC_model1_full,newdata=run_PI_mCW) 
run_PI_con$soc_pred_mSW = 10^predict(SOC_model1_full,newdata=run_PI_mSW)
run_PI_con$soc_pred_mDE = 10^predict(SOC_model1_full,newdata=run_PI_mDE)
run_PI_con$soc_pred_mW = 10^predict(SOC_model1_full,newdata=run_PI_mW)
run_PI_con$soc_pred_mGL = 10^predict(SOC_model1_full,newdata=run_PI_mGL)

# compute total A horizon stocks, in Pg C
stocks_full = c(sum(run_PI_con$area*run_PI_con$soc_pred_con,na.rm=T),
                sum(run_PI_con$area*run_PI_con$soc_pred_mCW,na.rm=T),
                sum(run_PI_con$area*run_PI_con$soc_pred_mSW,na.rm=T),
                sum(run_PI_con$area*run_PI_con$soc_pred_mW,na.rm=T),
                sum(run_PI_con$area*run_PI_con$soc_pred_mDE,na.rm=T),
                sum(run_PI_con$area*run_PI_con$soc_pred_mGL,na.rm=T))*1e-12

# get change in stocks relative to control (%)
Dstocks_full = data.frame(mCW = 100*(stocks_full[2]-stocks_full[1])/stocks_full[1],
                          mSW = 100*(stocks_full[3]-stocks_full[1])/stocks_full[1],
                          mW = 100*(stocks_full[4]-stocks_full[1])/stocks_full[1],
                          mDE = 100*(stocks_full[5]-stocks_full[1])/stocks_full[1],
                          mGL = 100*(stocks_full[6]-stocks_full[1])/stocks_full[1])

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
# blocked bootstrap for Mollisols

# set up blocks for bootstrapping
blocks = paste(round(SOC_PI_con$X/2),round(SOC_PI_con$Y/2),sep="_")
block_IDs = unique(blocks)

# set number of bootstrap replicates
nboot = 1000

coef_std = matrix(NA,nboot,9)
stocks = matrix(NA,nboot,6)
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
  coef_std[i,] = mollisol_model0$coefficients[1:9]
  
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
  stocks[i,] = c(sum(run_PI_con$area*pred_con_i,na.rm=T),
                 sum(run_PI_mCW$area*pred_mCW_i,na.rm=T),
                 sum(run_PI_mSW$area*pred_mSW_i,na.rm=T),
                 sum(run_PI_mW$area*pred_mW_i,na.rm=T),
                 sum(run_PI_mDE$area*pred_mDE_i,na.rm=T),
                 sum(run_PI_mGL$area*pred_mGL_i,na.rm=T))*1e-12
  
  # predict stocks for Mollisol sub-area of CONUS
  stocks_moll[i,] = c(sum((run_PI_con$area*pred_con_i)[run_PI_con$mollisol],na.rm=T),
                      sum((run_PI_mCW$area*pred_mCW_i)[run_PI_mCW$mollisol],na.rm=T),
                      sum((run_PI_mSW$area*pred_mSW_i)[run_PI_mSW$mollisol],na.rm=T),
                      sum((run_PI_mW$area*pred_mW_i)[run_PI_mW$mollisol],na.rm=T),
                      sum((run_PI_mDE$area*pred_mDE_i)[run_PI_mDE$mollisol],na.rm=T),
                      sum((run_PI_mGL$area*pred_mGL_i)[run_PI_mGL$mollisol],na.rm=T))*1e-12
  
  
}

# get change in stocks relative to control (%), CONUS
Dstocks = data.frame(mCW = 100*(stocks[,2]-stocks[,1])/stocks[,1],
                     mSW = 100*(stocks[,3]-stocks[,1])/stocks[,1],
                     mW = 100*(stocks[,4]-stocks[,1])/stocks[,1],
                     mDE = 100*(stocks[,5]-stocks[,1])/stocks[,1],
                     mgl = 100*(stocks[,6]-stocks[,1])/stocks[,1])

# get change in stocks relative to control (%), Mollisols
Dstocks_moll = data.frame(mCW = 100*(stocks_moll[,2]-stocks_moll[,1])/stocks_moll[,1],
                          mSW = 100*(stocks_moll[,3]-stocks_moll[,1])/stocks_moll[,1],
                          mW = 100*(stocks_moll[,4]-stocks_moll[,1])/stocks_moll[,1],
                          mDE = 100*(stocks_moll[,5]-stocks_moll[,1])/stocks_moll[,1],
                          mgl = 100*(stocks_moll[,6]-stocks_moll[,1])/stocks_moll[,1])

# compute BCA CIs for regression coefficients and stock changes
coef_CIs = apply(coef_std,2,bca)
Dstocks_CIs = apply(Dstocks,2,bca)
Dstocks_moll_CIs = apply(Dstocks_moll,2,bca)

# save results
save.image(paste("outputs/alternate_stats_out_",date_stamp,".Rdata",sep=""))
setwd(script_dir)
