# map_counterfactuals
# Eric Slessarev
# 10/30/25

# This script defines a function "get_counterfactuals"
# This function runs multiple model scenarios
# assumes model has been calibrated
# calibration results must be saved as an .Rdata file
# runs the function on the 10km CONUS grid and on the SOC obs

# (1) recent (2001-2010) control scenario
# (2) preindustrial control scenario
# (3) counterfactual: minus carbonate weathering -CW 
# (4) counterfactual: minus silicate weathering -SW
# (5) counterfactual: minus carbonate and silicate weathering
# (6) counterfactual: minus deposition

# source subscripts
source(paste("calc_parameters_",version_stamp,".R",sep=""))
source(paste("ss_ions_",version_stamp,".R",sep=""))
source(paste("reequilibrate_",version_stamp,".R",sep=""))
source(paste("thermodynamics_",version_stamp,".R",sep=""))
source(paste("ions_post_process_",version_stamp,".R",sep=""))

get_counterfactuals = function(run_pts,fitps,thermo_parms,outvars){

  #=============================================================================
  # control scenarios
  
  # reference (recent ~ 2001-2010) scenario
  pframe_ref = calc_parameters(run_pts,"recent",thermo_parms)
  cat("running recent simulation\n")
  run_ref = run_ss_ions_all(pframe_ref,fitps,outvars)
  ans_ref = cbind(run_pts,run_ref)
  ans_ref = Ca_budget(ans_ref)
  
  # preindustrial (~1850) scenario
  pframe_PI = calc_parameters(run_pts,"preindustrial",thermo_parms)
  cat("running control simulation\n")
  run_PI = run_ss_ions_all(pframe_PI,fitps,outvars)
  ans_PI = cbind(run_pts,run_PI)
  ans_PI = Ca_budget(ans_PI)
  
  #=============================================================================
  # create counterfactual scenarios
  
  #-----------------------------------------------------------------------------
  # create counterfactual parameters without carbonate Ca
  pframe_PI_mCW = pframe_PI
  
  # set carbonates to zero where they are net dissolving
  pframe_PI_mCW$Cc_area = 0
  pframe_PI_mCW$Do_area = 0
  
  #-----------------------------------------------------------------------------
  # create counterfactual parameters without silicate Ca
  pframe_PI_mSW = pframe_PI
  
  # set silicate areas to zero
  pframe_PI_mSW$Pl_area = 0
  pframe_PI_mSW$Hb_area = 0
  pframe_PI_mSW$Py_area = 0
  pframe_PI_mSW$Cl_area = 0
  pframe_PI_mSW$Il_area = 0
  pframe_PI_mSW$Ks_area = 0
  
  #-----------------------------------------------------------------------------
  # create counterfactual parameters without any weathering
  pframe_PI_mW = pframe_PI
  
  # set all mineral Ca sources to zero
  pframe_PI_mW$Pl_area = 0
  pframe_PI_mW$Hb_area = 0
  pframe_PI_mW$Py_area = 0
  pframe_PI_mW$Cl_area = 0
  pframe_PI_mW$Il_area = 0
  pframe_PI_mW$Ks_area = 0
  pframe_PI_mW$Cc_area = 0
  pframe_PI_mW$Do_area = 0

  #-----------------------------------------------------------------------------
  # create counterfactual parameters without BC deposition
  pframe_PI_mDE = pframe_PI
  
  # set BC deposition to zero
  pframe_PI_mDE$Ca_dep = 0
  pframe_PI_mDE$Mg_dep = 0
  pframe_PI_mDE$K_dep = 0
  pframe_PI_mDE$Na_dep = 0
  
  #=============================================================================
  # run counterfactual scenarios
  
  # run counterfactual simulations
  cat("running -CW simulation\n")
  run_PI_mCW = run_ss_ions_all(pframe_PI_mCW,fitps,outvars)
  run_PI_mCW = cbind(run_pts,run_PI_mCW)
  run_PI_mCW = Ca_budget(cbind(run_pts,run_PI_mCW))
    
  cat("running -SW simulation\n")
  run_PI_mSW = run_ss_ions_all(pframe_PI_mSW,fitps,outvars)
  run_PI_mSW = cbind(run_pts,run_PI_mSW)
  run_PI_mSW = Ca_budget(cbind(run_pts,run_PI_mSW))
  
  cat("running -W simulation\n")
  run_PI_mW = run_ss_ions_all(pframe_PI_mW,fitps,outvars)
  run_PI_mW = cbind(run_pts,run_PI_mW)
  run_PI_mW = Ca_budget(cbind(run_pts,run_PI_mW))
  
  cat("running -DE simulation\n")
  run_PI_mDE = run_ss_ions_all(pframe_PI_mDE,fitps,outvars)
  run_PI_mDE = cbind(run_pts,run_PI_mDE)
  run_PI_mDE = Ca_budget(cbind(run_pts,run_PI_mDE))
  
  return(list(ans_ref=ans_ref,
              run_PI_con=ans_PI,
              run_PI_mCW=run_PI_mCW,
              run_PI_mSW=run_PI_mSW,
              run_PI_mW=run_PI_mW,
              run_PI_mDE=run_PI_mDE))
}

# load calibrated parameters
setwd(data_dir)
load(paste("outputs/MC_out_",date_stamp,".RData",sep=""))

# specify output variables
outvars = c("pH","cNO3","cCa","cMg","cNa","cK","cSO4","cCl","cDOC",
            "bAl","bK","bCa","bMg","bNa","bH","lpH",
            "Pl_dis","Cl_dis","Hb_dis","Ks_dis","Il_dis","Mo_dis","Py_dis",
            "Cc_dis_net","Do_dis_net","Ca_lime","Mg_lime")

# SOC points
SOC_CF = get_counterfactuals(USA_ped,fitted_ps,thermo_parms,outvars)

# 10 km grid
grid10km_CF = get_counterfactuals(grid10km,fitted_ps,thermo_parms,outvars)

# clear and save
rm(list=ls()[!ls()%in%c("SOC_CF","grid10km_CF",retained_objects)])
save.image(paste("outputs/CF_maps_lowDE_",date_stamp,".Rdata",sep=""))
setwd(script_dir)

