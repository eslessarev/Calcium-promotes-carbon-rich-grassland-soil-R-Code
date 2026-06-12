# run_ions.R
# Eric Slessarev
# 6/11/26

# this script runs the ions steady state model on calibration / validation points
# (1) the model is run across the whole USA with manually calibrated surface area parameters 
# (2) calibration is performed on a subset of the data with manual starting parameters
# (3) parameter uncertainty of 20% is propagated onto the Ca flux estimates

# source subscripts
setwd(script_dir)

# function to attach derived parameters at model run locations
source(paste("calc_parameters_",version_stamp,".R",sep=""))

# functions for obtaining model steady state solution
source(paste("ss_ions_",version_stamp,".R",sep=""))

# functions for requilibrating field to lab pH
source(paste("reequilibrate_",version_stamp,".R",sep=""))

# code to populate thermodynamic parameters
source(paste("thermodynamics_",version_stamp,".R",sep=""))

# function to obtain calcium fluxes
source(paste("ions_post_process_",version_stamp,".R",sep=""))

setwd(data_dir)

# define function for normalizing observed exchange pools and getting H-exch.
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


#===============================================================================
# (1) initial manually calibrated model run

# manually adjusted starting parameters
init_ps = 10^c(r2=-6.8,r3=-6)

# requested outputs
outvars = c("pH","cNO3","cCa","cMg","cNa","cK","cSO4","cCl","cDOC",
            "bAl","bK","bCa","bMg","bNa","bH","lpH",
            "Pl_dis","Cl_dis","Hb_dis","Ks_dis","Il_dis","Mo_dis","Py_dis",
            "Cc_dis_net","Do_dis_net","Ca_lime","Mg_lime","tot_lime")

# get derived parameters at locations in nc_rs
pframe_ref = calc_parameters(nc_rs,"recent",thermo_parms)

# run model at all points in nc_rs
run_ref = run_ss_ions_all(pframe_ref,init_ps,outvars)

# append results
ans_ref = cbind(nc_rs,run_ref)

# plot results
QC_ions(ans_ref)

# obtain Ca budget from results
ans_ref = Ca_budget(ans_ref)


#===============================================================================
# (2) calibration

# calibrate using random sample of 2000 points

calib = sample(nrow(nc_rs),2000)
run_pts_calib = nc_rs[calib,]
pframe_calib = pframe_ref[calib,]

# define cost function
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
  dev.off()
  layout(matrix(1:4,2,2))
  plot(allps[,1],type="l",ylim=c(-8,-4))
  plot(allps[,2],type="l",ylim=c(-8,-4))
  plot(allcosts,type="l")
  return(cost)
}

# run MCMC calibration algorithm

# calculate residuals from manually calibrated run
ans_ref$resid = ans_ref$lpH - ans_ref$pH100cm

# obtain initial variance from manual fit residuals
init_var = mean(ans_ref$resid^2,na.rm=T)

# run MCMC calibration routine
count = 0
allcosts = as.numeric(rep(NA,0))
allps = data.frame(r2=rep(NA,0),r3=rep(NA,0))
plot(1:10)
start_time = Sys.time()

# initial parameter guesses
init_pars = c(r2=-7,r3=-6)

# set MCMC running
ions_MCMC = modMCMC(cost_ions,init_pars,jump=NULL,
                    lower=c(-11,-10),upper=c(-3,-2),
                    var0=init_var,niter = 2000, ntrydr = 2,updatecov = 50, burninlength = 1000,
                    ds=run_pts_calib,pframe_fit=pframe_calib,logp=c(1:2),verbose=10)

# pairs plot of result
pairs(ions_MCMC)

# plot MCMC chain
layout(matrix(1:4,2,2))
plot(ions_MCMC$pars[,1],type="l",ylim=c(-8,-4))
plot(ions_MCMC$pars[,2],type="l",ylim=c(-8,-4))
plot(ions_MCMC$SS,type="l",ylim=c(min(ions_MCMC$SS),max(ions_MCMC$SS)))

# extract the chain as a separate data frame
MCMC_pars = ions_MCMC$pars

# fitted values of medians of the MCMC distributions
fitted_ps = apply(MCMC_pars,2,median)

# run the model at all locations in nc_rs with the fitted parameters
fitted_ps = 10^fitted_ps
run_fitted = run_ss_ions_all(pframe_ref,fitted_ps,outvars)
ans_fitted = cbind(nc_rs,pframe_ref,run_fitted)
QC_ions(ans_fitted)
ans_fitted = Ca_budget(ans_fitted)

# obtain validation statistics on hold-out data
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

# create supplemental table for validation stats
cations_summarytab = data.frame(R2=cations_r2,RMSE=cations_RMSE)
row.names(cations_summarytab) = c("Ca","Mg","Na","K","Al","H+","all")
write.csv(cations_summarytab,"cation_valid.csv")

# save MCMC outputs
setwd(data_dir)
save.image(paste("outputs/MCMC_",date_stamp,".RData",sep=""))
setwd(script_dir)



#===============================================================================
#(3) Monte Carlo  analysis using approximated parameter uncertainty ranges

# set number of Monte Carlo runs
nsim = 1500

# function for obtaining Ca flux statistics across USA during MC run
est_ions = function(fitps,pframe_fit,ds){
  run = run_ss_ions_all(pframe_fit,10^fitps,
                        outvars=c("lpH","pH","Pl_dis","Hb_dis","Py_dis",
                                  "Cc_dis_net","Do_dis_net","cCa","Ca_lime"))
  resid = run$lpH - ds$pH100cm
  pH_RMSE = sqrt(mean(resid^2))
  Ca_fluxes = Ca_budget(cbind(ds,pframe_fit,run))
  Moll_Ca_summary = apply(st_drop_geometry(Ca_fluxes[ds$mollisol==1,c("SW","CW","AL")]),2,mean)
  NonMoll_Ca_summary = apply(st_drop_geometry(Ca_fluxes[ds$mollisol==0,c("SW","CW","AL")]),2,mean)
  return(c(Moll_Ca_summary,NonMoll_Ca_summary,pH_RMSE))
}

# store Monte Carlo runs, modern and preindustrial (PI)
MC_est = matrix(NA,nsim,7)
MC_est_PI = matrix(NA,nsim,7)

# select parameters to peturb
peturb_par = c("r1","nH","TF","rL","Pl_area","Ks_area","Il_area",
               "Hb_area","Py_area","Cl_area","Cc_area","Do_area",
               "m","KOA1","KOA2","KOA3","KOAAl1","KOAAl2","KOAAl3",
               "rDOC","Q10","IDOC","DOM_CN","rNGL","K_Al_Ca","K_Al_Mg",
               "K_Al_Na","K_Al_K","K_Al_H",
               "N_inputs_crop","N_inputs_nat","N_rem")

# designate parameters to log transform (high uncertainty)
# 0 = moderate uncertainty
# 1 = high uncertainty
peturb_par_log = c(1,0,0,0,0,0,0,
                   0,0,0,0,0,
                   0,1,1,1,1,1,1,
                   1,0,0,0,1,1,1,
                   1,1,1,
                   0,0,0)

# blank data frame for storing perturbed parameters
perturbations =  data.frame(matrix(NA,nrow(MC_est),length(peturb_par)+2))
colnames(perturbations) = c(peturb_par,names(fitted_ps))

# for loop for running MC simulations
for(i in 1:nrow(MC_est)){
  
  # obtain default (unperturbed) parameters
  peturb_inputs = run_pts_calib
  peturb_pframe = calc_parameters(peturb_inputs,"recent",thermo_parms)
  peturb_pframe_PI = calc_parameters(peturb_inputs,"preindustrial",thermo_parms)
  
  for(j in 1:length(peturb_par)){
    
    if(peturb_par_log[j]==1){
      # high uncertainty
      peturb_fact = runif(1,-0.5,0.5)
      peturb_pframe[,peturb_par[j]] =  10^(log10(st_drop_geometry(peturb_pframe)[,peturb_par[j]]) + peturb_fact)
      peturb_pframe_PI[,peturb_par[j]] =  10^(log10(st_drop_geometry(peturb_pframe_PI)[,peturb_par[j]]) + peturb_fact)
      
    }else{
      # moderate uncertainty
      peturb_fact = runif(1,0.5,1.5)
      peturb_pframe[,peturb_par[j]] =  st_drop_geometry(peturb_pframe)[,peturb_par[j]]*peturb_fact
      peturb_pframe_PI[,peturb_par[j]] =  st_drop_geometry(peturb_pframe_PI)[,peturb_par[j]]*peturb_fact
    }
    
    # save result
    perturbations[i,j] =  peturb_fact
  }
  
  # perturb fitted parameters
  fitted_perturbation = c(runif(1,-1,1), runif(1,-1,1))
  perturbations[i,(length(peturb_par)+1):(length(peturb_par)+2)] = fitted_perturbation
  estps = log10(fitted_ps) + fitted_perturbation
  
  # modern fluxes, perturbed parameters
  MC_est[i,] = est_ions(estps,peturb_pframe,peturb_inputs)
  
  # preindustrial fluxes, perturbed parameters
  MC_est_PI[i,] = est_ions(estps,peturb_pframe_PI,peturb_inputs)

  cat("\n",round(100*i/nrow(MC_est))," %")
}

# save results, including calibration and uncertainty analysis
rm(list=ls()[!ls()%in%c("ans_fitted","MCMC_pars","MC_est","MC_est_PI","ans_ref","mf","mf_all",
                        "ions_MCMC","run_pts_calib","fitted_ps","calib","pframe_calib","nc_rs",
                        retained_objects,"attach_parameters")])
setwd(data_dir)
save.image(paste("outputs/MC_out_",date_stamp,".RData",sep=""))
setwd(script_dir)





