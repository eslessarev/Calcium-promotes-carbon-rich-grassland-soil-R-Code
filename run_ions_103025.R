# run_ions.R
# Eric Slessarev
# 10/30/25

# this script runs the ions steady state model on calibration / validation points
# (1) the model is run across the whole USA with manually calibrated surface area parameters 
# (2) calibration is performed on a subset of the data with manual starting parameters
# (3) parameter uncertainty of 20% is propagated onto the Ca flux estimates

# source subscripts
setwd(script_dir)
source(paste("calc_parameters_",version_stamp,".R",sep=""))
source(paste("ss_ions_",version_stamp,".R",sep=""))
source(paste("reequilibrate_",version_stamp,".R",sep=""))
source(paste("thermodynamics_",version_stamp,".R",sep=""))
source(paste("ions_post_process_",version_stamp,".R",sep=""))
setwd(data_dir)


# function for normalizing observed exchange pools and getting H-exch.
set_Xobs = function(ds){
  
  AlX_zeroed = ifelse(is.na(ds$AlX100cm)& ds$pH100cm>6.5,0,ds$AlX100cm)
  
  ECEC = ds$CaX100cm + ds$MgX100cm+ ds$NaX100cm + ds$KX100cm + AlX_zeroed
  CEC = ds$CEC100cm
  
  ds$bCa_obs = ds$CaX100cm/ifelse(CEC >= ECEC, CEC, ECEC)
  ds$bMg_obs = ds$MgX100cm/ifelse(CEC >= ECEC, CEC, ECEC)
  ds$bNa_obs = ds$NaX100cm/ifelse(CEC >= ECEC, CEC, ECEC)
  ds$bK_obs = ds$KX100cm/ifelse(CEC >= ECEC, CEC, ECEC)
  ds$bAl_obs = AlX_zeroed/ifelse(CEC >= ECEC, CEC, ECEC)
  ds$bH_obs = 1 - ds$bAl_obs - ds$bK_obs - ds$bNa_obs - ds$bMg_obs - ds$bCa_obs
  
  return(ds)
}

# obtain normalized exchange pools
nc_rs = set_Xobs(nc_rs)


#-------------------------------------------------------------------------------
# initial manually calibrated model run

# manually adjusted starting parameters
init_ps = 10^c(r2=-6.8,r3=-6)

outvars = c("pH","cNO3","cCa","cMg","cNa","cK","cSO4","cCl","cDOC",
            "bAl","bK","bCa","bMg","bNa","bH","lpH",
            "Pl_dis","Cl_dis","Hb_dis","Ks_dis","Il_dis","Mo_dis","Py_dis",
            "Cc_dis_net","Do_dis_net","Ca_lime","Mg_lime","tot_lime")

pframe_ref = calc_parameters(nc_rs,"recent",thermo_parms)
run_ref = run_ss_ions_all(pframe_ref,init_ps,outvars)
ans_ref = cbind(nc_rs,run_ref)
QC_ions(ans_ref)
ans_ref = Ca_budget(ans_ref)


#-------------------------------------------------------------------------------
# (2) calibration

# (2a) calibrate weathering parameters

# calibrate using random sample of 2000 points

calib = sample(nrow(nc_rs),2000)
run_pts_calib = nc_rs[calib,]
pframe_calib = pframe_ref[calib,]

cost_ions = function(fitps,pframe_fit,ds,logp){
  cat("pars:",round(fitps,2),"; model fitting: ",count,"function calls \n")
  allps <<- rbind(allps,fitps)
  fitps[logp] = 10^fitps[logp]
  run = run_ss_ions_all(pframe_fit,fitps,outvars=c("lpH","pH","bCa","Pl_dis"))
  run = cbind(run,ds,pframe_fit)
  count <<- count + 1
  P = run$lpH
  P[P>9] = 9
  P[P<4] = 4
  O = run$pH100cm
  cost = P-O
  allcosts <<- c(allcosts,sum(cost^2))
  #cat(pars)
  # plot proposals
  dev.off()
  layout(matrix(1:4,2,2))
  plot(allps[,1],type="l",ylim=c(-8,-4))
  plot(allps[,2],type="l",ylim=c(-8,-4))
  #plot(allps[,3],type="l",ylim=c(-8,-4))
  plot(allcosts,type="l")
  return(cost)
}

# run calibration algorithm

ans_ref$resid = ans_ref$lpH - ans_ref$pH100cm

# obtain initial variance from manual fit residuals
init_var = mean(ans_ref$resid^2,na.rm=T)

# run MCMC calibration routine

count = 0
allcosts = as.numeric(rep(NA,0))
allps = data.frame(r2=rep(NA,0),r3=rep(NA,0))
plot(1:10)
start_time = Sys.time()
init_pars = c(r2=-7,r3=-6)

ions_MCMC = modMCMC(cost_ions,init_pars,jump=NULL,
                    lower=c(-11,-10),upper=c(-3,-2),
                    var0=init_var,niter = 2000, ntrydr = 2,updatecov = 50, burninlength = 1000,
                    ds=run_pts_calib,pframe_fit=pframe_calib,logp=c(1:2),verbose=10)
pairs(ions_MCMC)

layout(matrix(1:4,2,2))
plot(ions_MCMC$pars[,1],type="l",ylim=c(-8,-4))
plot(ions_MCMC$pars[,2],type="l",ylim=c(-8,-4))
#plot(ions_MCMC$pars[,3],type="l",ylim=c(-8,-4))
plot(ions_MCMC$SS,type="l",ylim=c(min(ions_MCMC$SS),max(ions_MCMC$SS)))

MCMC_pars = ions_MCMC$pars
fitted_ps = apply(MCMC_pars,2,median)

fitted_ps = 10^fitted_ps
run_fitted = run_ss_ions_all(pframe_ref,fitted_ps,outvars)
ans_fitted = cbind(nc_rs,pframe_ref,run_fitted)
QC_ions(ans_fitted)
ans_fitted = Ca_budget(ans_fitted)

# obtain validation statistics
valid = !ans_fitted$profile_id %in% run_pts_calib$profile_id

# regression, observed~predicted
pH_R2 = summary(lm(pH100cm~lpH,ans_fitted[valid,]))$r.squared

# calculate RMSE
ans_fitted$resid = ans_fitted$lpH - ans_fitted$pH100cm
resid = ans_fitted$resid[valid]
pH_RMSE = sqrt(mean(resid^2))

# get R2 and RMSE for each cation
Ca_R2 = summary(lm(bCa_obs~bCa,ans_fitted[valid,]))$r.squared
Ca_RMSE = sqrt(mean((ans_fitted$bCa[valid] - ans_fitted$bCa_obs[valid])^2,na.rm=T))

Mg_R2 = summary(lm(bMg_obs~bMg,ans_fitted[valid,]))$r.squared
Mg_RMSE = sqrt(mean((ans_fitted$bMg[valid] - ans_fitted$bMg_obs[valid])^2,na.rm=T))

Na_R2 = summary(lm(bNa_obs~bNa,ans_fitted[valid,]))$r.squared
Na_RMSE = sqrt(mean((ans_fitted$bNa[valid] - ans_fitted$bNa_obs[valid])^2,na.rm=T))

K_R2 = summary(lm(bK_obs~bK,ans_fitted[valid,]))$r.squared
K_RMSE = sqrt(mean((ans_fitted$bK[valid] - ans_fitted$bK_obs[valid])^2,na.rm=T))

Al_R2 = summary(lm(bAl_obs~bAl,ans_fitted[valid,]))$r.squared
Al_RMSE = sqrt(mean((ans_fitted$bAl[valid] - ans_fitted$bAl_obs[valid])^2,na.rm=T))

H_R2 = summary(lm(bH_obs~bH,ans_fitted[valid,]))$r.squared
H_RMSE = sqrt(mean((ans_fitted$bH[valid] - ans_fitted$bH_obs[valid])^2,na.rm=T))

# all cations together
all_pred = c(ans_fitted$bCa[valid],ans_fitted$bMg[valid],ans_fitted$bNa[valid],
             ans_fitted$bK[valid],ans_fitted$bAl[valid],ans_fitted$bH[valid])

all_obs = c(ans_fitted$bCa_obs[valid],ans_fitted$bMg_obs[valid],ans_fitted$bNa_obs[valid],
             ans_fitted$bK_obs[valid],ans_fitted$bAl_obs[valid],ans_fitted$bH_obs[valid])

All_R2 = summary(lm(all_obs~all_pred))$r.squared
All_RMSE = sqrt(mean((all_pred - all_obs)^2,na.rm=T))

cations_r2 = sprintf("%0.2f",c(Ca_R2,Mg_R2,Na_R2,K_R2,Al_R2,H_R2,All_R2))
cations_RMSE = sprintf("%0.2f",c(Ca_RMSE,Mg_RMSE,Na_RMSE,K_RMSE,Al_RMSE,H_RMSE,All_RMSE))

# create supplemental table
cations_summarytab = data.frame(R2=cations_r2,RMSE=cations_RMSE)
row.names(cations_summarytab) = c("Ca","Mg","Na","K","Al","H+","all")
write.csv(cations_summarytab,"cation_valid.csv")

setwd(data_dir)
save.image(paste("outputs/MCMC_",date_stamp,".RData",sep=""))
setwd(script_dir)


#-------------------------------------------------------------------------------
#(3) error propagation (propagate 20% uncertainty onto final results)

est_ions = function(fitps,pframe_fit,ds){

  run = run_ss_ions_all(pframe_fit,10^fitps,
                        outvars=c("lpH","pH","Pl_dis","Hb_dis","Py_dis",
                                  "Cc_dis_net","Do_dis_net","cCa","Ca_lime"))
  Ca_fluxes = Ca_budget(cbind(ds,pframe_fit,run))
  Moll_Ca_summary = apply(st_drop_geometry(Ca_fluxes[ds$mollisol==1,c("SW","CW","AL")]),2,mean)
  NonMoll_Ca_summary = apply(st_drop_geometry(Ca_fluxes[ds$mollisol==0,c("SW","CW","AL")]),2,mean)
  return(c(Moll_Ca_summary,NonMoll_Ca_summary))
}

MC_est = matrix(NA,1000,6)
MC_est_PI = matrix(NA,1000,6)

peturb_in = c("SM_GLEAM","FC","WP","RC_GSCD","MAT","MOD17",
              "Ca_ddep_ref","Mg_ddep_ref","Na_ddep_ref",
              "K_ddep_ref","S_ddep_ref","N_ddep_ref",
              "Cl_ddep_ref","Ca_wdep_ref","Mg_wdep_ref",
              "Na_wdep_ref","K_wdep_ref","N_wdep_ref",
              "S_wdep_ref","Cl_wdep_ref","N_man_swaney",
              "N_fix_swaney","N_fert_swaney","N_rem_swaney",
              "CEC_natsgo","sand_natsgo","silt_natsgo","BD_natsgo")

peturb_par = c("nH","Pl_area","Ks_area","Il_area",
               "Hb_area","Py_area","Cl_area","Cc_area","Do_area",
               "m","KOA1","KOA2","KOA3","KOAAl1","KOAAl2","KOAAl3",
               "rDOC","Q10","IDOC","DOM_CN","rNGL","K_Al_Ca","K_Al_Mg",
               "K_Al_Na","K_Al_K","K_Al_H")

peturbation = seq(0.8,1.2,0.01)

for(i in 1:nrow(MC_est)){
  
  peturb_inputs = run_pts_calib
  peturb_fact_in = matrix(sample(peturbation,length(peturb_in)),nrow(peturb_inputs),length(peturb_in),byrow=T)
  peturb_inputs[,peturb_in] =  st_drop_geometry(peturb_inputs)[,peturb_in]*peturb_fact_in
  
  peturb_pframe = calc_parameters(peturb_inputs,"recent",thermo_parms)
  peturb_fact_par = matrix(sample(peturbation,length(peturb_par)),nrow(peturb_pframe),length(peturb_par),byrow=T)
  peturb_pframe[,peturb_par] = peturb_pframe[,peturb_par]*peturb_fact_par
  
  peturb_pframe_PI = calc_parameters(peturb_inputs,"preindustrial",thermo_parms)
  peturb_pframe_PI[,peturb_par] = peturb_pframe_PI[,peturb_par]*peturb_fact_par
  
  estps = log10(fitted_ps)*sample(peturbation,length(fitted_ps))

  MC_est[i,] = est_ions(estps,peturb_pframe,peturb_inputs)
  MC_est_PI[i,] = est_ions(estps,peturb_pframe_PI,peturb_inputs)
  
  cat("\n",round(100*i/nrow(MC_est))," %")
}

rm(list=ls()[!ls()%in%c("ans_fitted","MCMC_pars","MC_est","MC_est_PI","ans_ref","mf","mf_all",
                        "ions_MCMC","run_pts_calib","fitted_ps","calib","pframe_calib","nc_rs",
                        retained_objects,"attach_parameters")])
setwd(data_dir)
save.image(paste("outputs/MC_out_",date_stamp,".RData",sep=""))
setwd(script_dir)





