# calc_parameters.R
# Eric Slessarev
# 05/12/25

# this script creates a function that appends derived parameters to a data set
# can be applied to any set of points that already has raw environmental data attached

# inputs:
# ds = dataset (data frame) 
# era = era for obtaining parameters. "preindustrial" or "recent"
# thermo_parms = named vector of thermodynamic parameters

# output: 
# a data frame with a column for each parameter and a row for each observation 

calc_parameters = function(ds,era,thermo_parms){
  
  #======================================================
  # load parameters from external sources
  #======================================================
  
  #------------------------------------------------------
  # climate and hydrology
  
  # Ref: https://crudata.uea.ac.uk/cru/data/hrg/cru_ts_4.08/
  Ts = ds$MAT # air/soil temperature

  # Ref: https://www.gloh2o.org/gscd/
  RC = ds$RC_GSCD # recharge mm y-1

  # Ref: https://www.gleam.eu/
  Vrz = ds$SM_GLEAM # soil moisture mm m^-3
  FC = ds$FC # field capacity mm m^-3
  WP = ds$WP # wilting point mm m^-3
  
  #------------------------------------------------------
  # net primary productivity
  
  # Ref: https://modis.gsfc.nasa.gov/data/dataprod/mod17.php
  NPP = ds$MOD17*1000 # gC m-2 y-1

  #------------------------------------------------------
  # land use and agricultural N budget
  
  # https://lpdaac.usgs.gov/products/gfsad1kcmv001/
  is_cropland = ds$cl == 1 
  if(era == "preindustrial"){
    is_cropland = 0
  }
  
  # in croplands assume 43% of NPP is exported
  # doi:10.5194/bg-8-2037-2011
  NPP[is_cropland] = 0.57*NPP[is_cropland]
  
  # Ref: https://doi.org/10.1016/j.scitotenv.2018.04.027
  N_fert = ds$N_fert_swaney
  N_fix_crop = ds$N_fix_swaney
  N_manure = ds$N_man_swaney
  N_manure = N_manure*0.2 # assume 20% of manure is applied to croplands (rough guess: https://www.nrcs.usda.gov/sites/default/files/2022-10/manure_nutrients_report_2000.pdf)
  N_manure[N_manure > 2] = 2 # cap manure input at 2 mol N m-2 y-1
  N_rem = ds$N_rem_swaney
  
  # add C input from manure
  CN_manure = 10 # molar C:N of manure is assumed to be 10
  NPP[is_cropland] = NPP[is_cropland] + (CN_manure*N_manure/mass("C"))[is_cropland]
  
  #------------------------------------------------------
  # deposition
  
  # Ref: https://nadp.slh.wisc.edu/committees/tdep/#tdep-maps; 
  Na_wdep = ds$Na_wdep_ref
  K_wdep = ds$K_wdep_ref 
  Ca_wdep = ds$Ca_wdep_ref 
  Mg_wdep = ds$Mg_wdep_ref 
  S_wdep = ds$S_wdep_ref 
  N_wdep = ds$N_wdep_ref 
  Cl_wdep = ds$Cl_wdep_ref 
  Na_ddep = ds$Na_ddep_ref
  K_ddep = ds$K_ddep_ref 
  Ca_ddep = ds$Ca_ddep_ref 
  Mg_ddep = ds$Mg_ddep_ref 
  S_ddep = ds$S_ddep_ref 
  N_ddep = ds$N_ddep_ref 
  Cl_ddep = ds$Cl_ddep_ref 

  # 1850 deposition data from ACCMIP
  # https://doi.org/10.5194/acp-13-7997-2013
  N_wdep_1850 = ds$N_wdep_1850
  N_ddep_1850 = ds$N_ddep_1850
  S_wdep_1850 = ds$S_wdep_1850
  S_ddep_1850 = ds$S_ddep_1850
  

  #------------------------------------------------------
  # mineralogy
  
  # Ref: Smith 2013 NASGLP
  Pl_pct = ds$Pl_pct # plagioclase % in A and C horizon
  Ks_pct = ds$Ks_pct # K-spar % in A and C horizon
  Na_pct = ds$Na_pct # Na % in A and C horizon
  K_pct = ds$K_pct # K % in A and C horizon
  Mg_pct = ds$Mg_pct # Mg % in A and C horizon
  Hb_pct = ds$Hb_pct # hornblende % in A and C horizon
  Py_pct = ds$Py_pct # pyroxene % in A and C horizon
  Cc_pct = ds$Cc_pct # calcite % in A and C horizon
  Do_pct = ds$Do_pct # dolomite % in A and C horizon
  CaCO3_eq_stock = ds$Cc_natsgo # CaCO3 (equiv) stock from NATSGO to 1 m or less
  
  #------------------------------------------------------
  # Other soil properties
  
  # Ref: Soil Survey Staff. Gridded National Soil Survey Geographic (gNATSGO) 
  # Database for the Conterminous United States. United States Department of Agriculture, 
  # Natural Resources Conservation Service. Available online at https://nrcs.app.box.com/v/soils. 
  # December 19, 2023 (FY2024 official release).
  CEC = ds$CEC_natsgo # CEC, cmolc/kg to 1 m or less 
  sand = ds$sand_natsgo # sand % to 1 m or less 
  silt = ds$silt_natsgo # silt % to 1 m or less 
  rho_soil = ds$BD_natsgo # soil bulk density g / cm^3 to 1 m or less 
  h_soil = ds$TH_natsgo*10 # soil thickness (mm)
  
  # set minima for sand and silt (otherwise no basis for surface area calcs)
  sand[sand==0] = 1
  silt[silt==0] = 1
  
  #============================================================
  # All fixed, internally calculated, and assumed parameters
  #------------------------------------------------------------
  # soil physical and hydrologic properties
  #------------------------------------------------------------
  RC[RC<1] = 1 # set minimum recharge equal to 1 mm
  V = Vrz*(h_soil/1000) # volume of water in the soil thickness being considered
  FC[FC==0] = 300 # gap fill field capacity where FC = 0
  WP[WP==0] = 75 # gap fill wilting point where WP = 0
  Vfc = FC*(h_soil/1000) # soil water storage at field capacity (mm)
  Vwp = WP*(h_soil/1000) # soil water storage at wilting point (immobile water, mm)
  V[V>Vfc] = Vfc[V>Vfc] - 10 # force average soil water content so that it cannot exceed field capacity (rare cases)
  V[V<Vwp] = Vwp[V<Vwp] + 10 # force average soil water content so that it must exceed wilting point (rare cases)
  fm = (V - Vwp)/V # average fraction of soil water that is in the mobile zone
  Vm = Vfc - Vwp # volume of mobile water during recharge events
  theta = V/h_soil # soil volumetric water content (m3/m3)
  rL = RC*fm/Vm # leaching rate coefficient (y-1)
  
  tCEC = CEC*rho_soil*h_soil/100 # CEC, total moles of charge
  
  #------------------------------------------------------------
  # deposition
  #------------------------------------------------------------
  
  if(era == "recent"){
    Ca_dep = Ca_ddep + Ca_wdep
    Mg_dep = Mg_ddep + Mg_wdep
    Na_dep = Na_ddep + Na_wdep
    K_dep = K_ddep + K_wdep
    N_dep = N_ddep + N_wdep
    S_dep = S_ddep + S_wdep
    Cl_dep = Cl_ddep + Cl_wdep
  }else if(era == "preindustrial"){
    Ca_dep = (Ca_ddep + Ca_wdep)/5
    Mg_dep = (Mg_ddep + Mg_wdep)/5
    Na_dep = Na_ddep + Na_wdep
    K_dep = (K_ddep + K_wdep)/5
    N_dep = N_ddep_1850 + N_wdep_1850
    S_dep = S_ddep_1850 + S_wdep_1850
    Cl_dep = Cl_ddep + Cl_wdep
  }
  
  
  #------------------------------------------------------------
  # mineral stocks
  #------------------------------------------------------------
  
  # mineral formula weights (g/mole); 
  # Ref: mindat.org or http://dx.doi.org/10.1016/j.apgeochem.2013.04.018
  Ab_FW = mass("NaAlSi3O8") # albite
  An_FW = mass("CaAl2Si2O8") # anorthite
  Ks_FW = mass("KAlSi3O8") # K-spar
  Cl_FW = mass("Mg5Al2Si3O18H8") # chlorite (100% clinochlore)
  Il_FW = mass("K(Al2)(Si3Al1)O10(OH)2") # illite (muscovite)
  Hb_FW = mass("Ca2(Mg2Fe2Al)Si7AlO22(OH)2") # 50/50 magnesio/ferro hornblende
  Py_FW = mass("MgCa(SiO3)2") # pyroxene (diopside)
  Cc_FW = mass("CaCO3") # calcite
  Do_FW = mass("CaMg(CO3)2") #dolomite
  
  # molar cation contents for each mineral (mole cation / mole mineral)
  Hb_Ca = 2
  Hb_Mg = 5
  Cl_Mg = 5
  Py_Mg = 1
  Py_Ca = 1
  Ks_K = 1
  Il_K = 1
  Cc_Ca = 1
  Do_Ca = 1
  Do_Mg = 1
  
  # Albite % from Na-equivalents
  Ab_pct = Na_pct/mass("Na")*Ab_FW
  
  # Where albite from Na-equiv > 80% of total plag, set equal to 80% of total plag
  Ab_pct[Ab_pct>(Pl_pct*0.8)] = 0.8*Pl_pct[Ab_pct>(Pl_pct*0.8)]
  
  # Set anorthite as the remainder
  An_pct = Pl_pct - Ab_pct
  
  # get plagioclase formula weight given Ab and An
  fAn = (An_pct/An_FW)/(An_pct/An_FW + Ab_pct/Ab_FW)
  fAn[Pl_pct == 0] = 0.2
  Pl_FW = fAn*An_FW + (1-fAn)*Ab_FW # plagioclase
  Pl_Na = 1-fAn
  Pl_Ca = fAn
  
  # assign residual K to illite
  residual_K = K_pct/mass("K") - Ks_pct/Ks_FW*Ks_K
  residual_K[residual_K<0] = 0.001
  Il_pct = residual_K/Il_K*Il_FW
  
  # assign residual Mg to vermiculite and chlorite (10/90 molar blend, which is roughly a 50/50 weight blend)
  residual_Mg = Mg_pct/mass("Mg") - Hb_pct/Hb_FW*Hb_Mg - Py_pct/Py_FW*Py_Mg - Do_pct/Do_FW*Do_Mg
  residual_Mg[residual_Mg<0] = 0.001
  Cl_pct = residual_Mg/Cl_Mg*Cl_FW
  
  # total mineral stocks (total moles in soil)
  Pl_stock = (Pl_pct/100)*(rho_soil*h_soil)*1000/Pl_FW 
  Ks_stock = (Ks_pct/100)*(rho_soil*h_soil)*1000/Ks_FW 
  Cl_stock = (Cl_pct/100)*(rho_soil*h_soil)*1000/Cl_FW 
  Il_stock = (Il_pct/100)*(rho_soil*h_soil)*1000/Il_FW 
  Hb_stock = (Hb_pct/100)*(rho_soil*h_soil)*1000/Hb_FW 
  Py_stock = (Py_pct/100)*(rho_soil*h_soil)*1000/Py_FW 

  # get calcite and dolomite fractions from NASGLP
  Cc_frac = Cc_pct/(Do_pct + Cc_pct)
  Cc_frac[is.na(Cc_frac)] = 1  
  
  # get stocks from NATSGO (higher resolution)
  Cc_stock = Cc_frac*CaCO3_eq_stock*1000/Cc_FW #*(CaCO3_stock_eq > 10) 
  Do_stock = (1 - Cc_frac)*CaCO3_eq_stock*1000/Do_FW #*(CaCO3_stock_eq > 10) 
  
  # densities (mole/m^3) data from mindat.org (midpoint of reported ranges)
  Pl_rho = 1e6*(fAn*2.75 + (1-fAn)*2.625)/Pl_FW 
  Ks_rho = 1e6*2.59/Ks_FW
  Cl_rho = 1e6*2.915/Cl_FW 
  Il_rho = 1e6*2.795/Il_FW
  Hb_rho = 1e6*3.1735/Hb_FW
  Py_rho = 1e6*3.3/Py_FW
  Cc_rho = 1e6*2.7102/Cc_FW
  Do_rho = 1e6*2.85/Cc_FW
  
  # total volume in soil (m^3) 
  Pl_vol = Pl_stock/Pl_rho
  Ks_vol = Ks_stock/Ks_rho
  Il_vol = Il_stock/Il_rho
  Cl_vol = Cl_stock/Cl_rho
  Hb_vol = Hb_stock/Hb_rho
  Py_vol = Py_stock/Py_rho
  Cc_vol = Cc_stock/Cc_rho
  Do_vol = Do_stock/Do_rho
  
  # assumed particle diameters (m); for sand and silt use geometric mean of size class (Swoboda Coberg and Drever 1993)
  sand_d = exp(mean(log(50:2000)))*1e-6
  silt_d = exp(mean(log(2:50)))*1e-6
  clay_d = 1e-6

  # geometric surface area to volume ratio (m2/m3)
  
  # coarse particle sand fraction
  sandf = sand/(silt+sand)
  
  # sand surface area to volume ratio
  sand_savr = (4*pi*(sand_d/2)^2)/((4/3)*pi*(sand_d/2)^3)
  
  # sand surface area to volume ratio
  silt_savr = (4*pi*(silt_d/2)^2)/((4/3)*pi*(silt_d/2)^3)
  
  # non-clay surface area to volume ratio
  nonclay_savr = sandf*sand_savr + (1-sandf)*silt_savr
  
  # clay surface area to volume ratio
  clay_savr = ((clay_d/10*2*pi*clay_d/2) + (2*pi*(clay_d/2)^2))/((clay_d/10)*(pi*(clay_d/2)^2))
  
  # total surface area (m2) of each mineral in the soil volume
  Pl_area = nonclay_savr*Pl_vol
  Ks_area = nonclay_savr*Ks_vol
  Hb_area = nonclay_savr*Hb_vol
  Py_area = nonclay_savr*Py_vol
  Cl_area = clay_savr*Cl_vol
  Il_area = clay_savr*Il_vol
  Cc_area = nonclay_savr*Cc_vol 
  Do_area = nonclay_savr*Do_vol 
  
  
  #------------------------------------------------------------
  # weathering kinetics
  #------------------------------------------------------------
  R = 8.314462e-3 # gas constant
  az = 273.15 # absolute zero
  spy = 60*60*24*365.25 # seconds per year
  
  # generalized silicate weathering parameters
  Ea_sil = 74 # activation energy https://doi.org/10.1016/j.epsl.2005.03.020
  TF = exp(-Ea_sil/R*(1/(Ts + az) - 1/(25 + az))) # temperature factor
  Hr = 1e-5 # reference [H+] parameter
  nH = 2/3 # reaction order for silicate weathering with respect to H+ (roughly inferred from Maher 2010)
  r1 = 10^-4.3 # plagioclase weathering rate at Href
  
  # relative reaction rates
  # https://doi.org/10.1016/B978-0-08-095975-7.00504-0
  Ks_RRR = 0.63
  Hb_RRR = 0.25
  Py_RRR = 1

  # calcite (Ref: Palandri and Kharaka 2004)
  # https://pubs.usgs.gov/of/2004/1068/pdf/OFR_2004_1068.pdf
  
  # acid mechanism
  Cc_lK_a = -0.3
  Cc_E_a = 14.4
  Cc_RFE_a = spy*(10^Cc_lK_a)*exp(-Cc_E_a/R*(1/(Ts + az) - 1/(25 + az)))
  Cc_n_a = 1
  
  # neutral mechanism  
  Cc_lK_n = -5.81
  Cc_E_n = 23.5 
  Cc_RFE_n = spy*(10^Cc_lK_n)*exp(-Cc_E_n/R*(1/(Ts + az) - 1/(25 + az)))
  
  # carbonate mechanism  
  Cc_lK_c = -3.48
  Cc_E_c = 35.4 
  Cc_RFE_c = spy*(10^Cc_lK_c)*exp(-Cc_E_c/R*(1/(Ts + az) - 1/(25 + az)))
  Cc_n_c = 1
  
  # dolomite
  # acid mechanism
  Do_lK_a = -3.19
  Do_E_a = 36.1
  Do_RFE_a = spy*(10^Do_lK_a)*exp(-Do_E_a/R*(1/(Ts + az) - 1/(25 + az)))
  Do_n_a = 0.5
  
  # neutral mechanism  
  Do_lK_n = -7.53
  Do_E_n = 52.2 
  Do_RFE_n = spy*(10^Do_lK_n)*exp(-Do_E_n/R*(1/(Ts + az) - 1/(25 + az)))
  
  # carbonate mechanism  
  Do_lK_c = -5.11
  Do_E_c = 34.8 
  Do_RFE_c = spy*(10^Do_lK_c)*exp(-Do_E_c/R*(1/(Ts + az) - 1/(25 + az)))
  Do_n_c = 0.5
  

  
  #------------------------------------------------------------
  # Equilibrium constants
  #------------------------------------------------------------
  
  # calculate from delta H and Delta S (assume these are temperature independent)
  kH = as.numeric(exp(thermo_parms["S_kH"]/R - thermo_parms["H_kH"]/(R*(Ts+az))))
  K1 = as.numeric(exp(thermo_parms["S_K1"]/R - thermo_parms["H_K1"]/(R*(Ts+az))))
  K2 = as.numeric(exp(thermo_parms["S_K2"]/R - thermo_parms["H_K2"]/(R*(Ts+az))))
  Kw = as.numeric(exp(thermo_parms["S_Kw"]/R - thermo_parms["H_Kw"]/(R*(Ts+az))))
  KsCc = as.numeric(exp(thermo_parms["S_Cc"]/R - thermo_parms["H_Cc"]/(R*(Ts+az))))  
  KsDo = as.numeric(exp(thermo_parms["S_Do"]/R - thermo_parms["H_Do"]/(R*(Ts+az))))
  KAl0 = as.numeric(exp(thermo_parms["S_KAl0"]/R - thermo_parms["H_KAl0"]/(R*(Ts+az))))
  KAl1 = as.numeric(exp(thermo_parms["S_KAl1"]/R - thermo_parms["H_KAl1"]/(R*(Ts+az))))
  KAl2 = as.numeric(exp(thermo_parms["S_KAl2"]/R - thermo_parms["H_KAl2"]/(R*(Ts+az))))
  KAl3 = as.numeric(exp(thermo_parms["S_KAl3"]/R - thermo_parms["H_KAl3"]/(R*(Ts+az))))
  KAl4 = as.numeric(exp(thermo_parms["S_KAl4"]/R - thermo_parms["H_KAl4"]/(R*(Ts+az))))
  KsIl = as.numeric(exp(thermo_parms["S_Il"]/R - thermo_parms["H_Il"]/(R*(Ts+az))))
  KsCl = as.numeric(exp(thermo_parms["S_Cl"]/R - thermo_parms["H_Cl"]/(R*(Ts+az))))
  KsSi = as.numeric(exp(thermo_parms["S_Si"]/R - thermo_parms["H_Si"]/(R*(Ts+az))))
  
  # solubility modifier for Al(OH)
  # https://doi.org/10.1029/WR023i004p00525
  Gb_sol = 1 # assume amorphous Al(OH)3 [10x more soluble]
  KAl0 = KAl0*Gb_sol
  
  # cation exchange equilibrium constants
  # Vries and Posch 2003 https://library.wur.nl/WebQuery/wurpubs/349403
  # K_Al_Ca = (sand/100)*10^2.026 + (silt/100)*10^1.195 + (1 - (sand+silt)/100)*10^0.106
  # K_Al_Mg = (sand/100)*10^2.811 + (silt/100)*10^1.244 + (1 - (sand+silt)/100)*10^0.599
  # K_Al_Na = (sand/100)*10^1.811 + (silt/100)*10^0.646 + (1 - (sand+silt)/100)*10^1.045
  # K_Al_K = (sand/100)*10^-0.917 + (silt/100)*10^-2.413 + (1 - (sand+silt)/100)*10^-3.561
  # K_Al_H = (sand/100)*10^-6.924 + (silt/100)*10^-7.532 + (1 - (sand+silt)/100)*10^-9.923
  
  K_Al_Ca = 10^((sand/100)*2.026 + (silt/100)*1.195 + (1 - (sand+silt)/100)*0.106)
  K_Al_Mg = 10^((sand/100)*2.811 + (silt/100)*1.244 + (1 - (sand+silt)/100)*0.599)
  K_Al_Na = 10^((sand/100)*1.811 + (silt/100)*0.646 + (1 - (sand+silt)/100)*1.045)
  K_Al_K = 10^((sand/100)*-0.917 + (silt/100)*-2.413 + (1 - (sand+silt)/100)*-3.561)
  K_Al_H = 10^((sand/100)*-6.924 + (silt/100)*-7.532 + (1 - (sand+silt)/100)*-9.923)
  
  
  # DOC equilibrium constants from Fakhraei and Driscoll 2015
  # http://dx.doi.org/10.1021/es504024u
  # mean of both lake surveys and Hubbard Brook streams + soils
  KOA1 = 10^mean(c(-2.54,-2.22,-3.20)) # first pKa, triprotic model
  KOA2 = 10^mean(c(-6.19,-6.45,-6.06)) # second pKa, triprotic model
  KOA3 = 10^mean(c(-7.52,-6.56,-8.32)) # third pKa, triprotic model
  KOAAl1 = 10^mean(c(-4.00,-5.31,-5.58)) # first equilibrium reaction DOC<->Al
  KOAAl2 = 10^mean(c(-3.93,-4.18,-4.01)) # second equilibrium reaction DOC<->Al
  KOAAl3 = 10^mean(c(-9.48,-8.10,-12.48)) # third equilibrium reaction DOC<->Al
  
  # KOA1 = mean(10^c(-2.54,-2.22,-3.20)) # first pKa, triprotic model
  # KOA2 = mean(10^c(-6.19,-6.45,-6.06)) # second pKa, triprotic model
  # KOA3 = mean(10^c(-7.52,-6.56,-8.32)) # third pKa, triprotic model
  # KOAAl1 = mean(10^c(-4.00,-5.31,-5.58)) # first equilibrium reaction DOC<->Al
  # KOAAl2 = mean(10^c(-3.93,-4.18,-4.01)) # second equilibrium reaction DOC<->Al
  # KOAAl3 = mean(10^c(-9.48,-8.10,-12.48)) # third equilibrium reaction DOC<->Al

  
  
  
  #------------------------------------------------------------
  # Organic C
  #------------------------------------------------------------
  
  # Organic carbon 
  # moles charge per mole DOC from Fakhraei and Driscoll 2015
  # http://dx.doi.org/10.1021/es504024u
  m = mean(c(0.045,0.054,0.048)) 
  
  # Q10 for DOC decomposition
  # https://doi.org/10.1061/(ASCE)0733-9372(2003)129:12(1149)
  Q10 = 2

  # decay constant for DOC (y-1)
  # fast DOC = 0.77 d-1; https://doi.org/10.5194/gmd-11-937-2018
  # slow DOC = 0.02 d-1; https://doi.org/10.5194/gmd-11-937-2018
  # use geometric mean: 0.12 d-1
  rDOC = 365*0.12
  
  # DOC inputs (mol y-1)
  IDOC = NPP/mass("C")
  
  # DOC concentration (mol l-1)
  #cDOC = iDOC/(rL + rDOC*Q10^((Ts - 20)/10))/V
  
  #------------------------------------------------------------
  # Soil pCO2
  #------------------------------------------------------------
  
  # atmospheric pCO2
  # https://gml.noaa.gov/webdata/ccgg/trends/co2/co2_annmean_gl.txt
  # average is 380 ppm 2001-2010 
  # https://doi.org/10.1029/95JD03410
  # preindustrial is 280 ppm
  if(era == "preindustrial"){
    pCO2_atm = 0.00028
  }else if(era == "recent"){
    pCO2_atm = 0.00038
  }

  # soil respiration from NPP, https://doi.org/10.1034/j.1600-0889.1992.t01-1-00001.x
  # Raich and Schlesinger 1992
  Rs = 1.24*NPP + 24.5 # g m-2 y-1
  
  # adapted from Gaillardet et al. 2019
  # https://doi.org/10.1016/j.chemgeo.2018.05.009
  A = 1.03e6
  pCO2 = pCO2_atm + A*Rs*1e-6/(Ts + 273.15)^2
  
  
  #------------------------------------------------------------
  # Nitrogen budget and steady state nitrate concentration
  #------------------------------------------------------------

  # N fixation in natural systems
  # equation from Wieder et al 2014 DOI 10.1088/1748-9326/10/4/044016
  N_fix_nat = 1.8*(1-exp(-0.003*NPP))/mass("N")
  
  #  molar C:N ratio of DOM
  #  https://doi.org/10.1029/2021GB006953
  DOM_CN = 20
  
  # DON export
  # in croplands: https://doi.org/10.1139/er-2020-0059, https://doi.org/10.2134/jeq2008.0277
  # as fraction of total N export: https://doi.org/10.1029/2021GB006953
  # DON_exp = (1/DOM_CN)*cDOC*(V/Vm)*fm*RC
  
  # agronomic N budget
  
  # free living N fixers in croplands
  # https://doi.org/10.1007/s11104-008-9668-3
  # https://doi.org/10.1029/1999GB900015
  N_fix_free_crop = 5000/10000/mass("N")
  
  N_inputs_crop = N_fert + N_fix_crop + N_manure + N_dep + N_fix_free_crop
  # N_budget_crop = N_inputs_crop - N_rem - DON_exp
  
  # force  the cropland N budget to be at least 0.1 mol N m-2 y-1
  # this ensures a reasonable nitrate level in croplands
  # N_budget_crop[N_budget_crop < 0.1] = 0.1
  
  # natural N budget
  N_inputs_nat = N_fix_nat + N_dep
  #N_budget_nat = N_inputs_nat - DON_exp
  
  # force natural N budget to be positive (could be negative with high DON export)
  # N_budget_nat[N_budget_nat < 0] = 0
  
  # N inputs
  # N_inputs = N_budget_crop*is_cropland + N_budget_nat*(1 - is_cropland)
  
  # gaseous loss rate (denitrification, NOx emission, NH3 volatilization)
  # calibrated so that the fraction of agricultural N inputs that leach is 0.3
  # based on IPCC emission factors
  # www.ipcc-nggip.iges.or.jp/public/2006gl/pdf/4_Volume4/V4_11_Ch11_N2O&CO2.pdf

  
  
  # nitrate target for natural ecosystems:
  # https://onlinelibrary.wiley.com/doi/full/10.1111/j.1365-2486.2008.01625.x
  
  rNGL = 0.3
  
  # steady state nitrate concentrations for reference
  # Reference NO3 in croplands:
  #  https://doi.org/10.2134/jeq1990.00472425001900020008x (36-295 kg NO3-N ha-1 to 120 cm, 135, 115)
  #  = 0.96, 0.82 mol N m-2 to 120 cm
  #  = 0.8, 0.7 rescaled to 100 cm
  
  #  https://doi.org/10.2134/agronj1989.00021962008100060025x (25 mg kg-1 in top 30 cm)
  #  https://doi.org/10.4141/cjps2011-086 (non-limiting N to 90 cm: 167, 112, 68 kg NO3-N ha-1)
  #   = 1.2, 0.8, 0.48 mol m-2 to 90 cm
  #   = 1.3, 0.9, 0.5 rescaled to 100 cm
  
  #  https://doi.org/10.2134/agronj1992.00021962008400010012x (16-19 mg kg-1 in top 60 cm)
  # = 0.96, 1.4 mol m-2 to 60 cm assuming BD of 1.4
  # = 1.6, 2.3 rescaled
  
  #  https://doi.org/10.2134/jeq1993.00472425002200010018x (8.7 mg kg-1 over top 210 cm)
  
  # NO3_crop = (N_inputs_crop)/(rL + rNGL)
  # plot(ds$Lon,NO3_crop,pch=19,col="gray",ylim=c(0,5))
  # abline(h=c(0.5,2.3))
  # 
  # N_leach = (cNO3*V*rL + DON_exp)/(N_fert + N_manure + N_fix_crop)
  # N_gas = (cNO3*V*rNGL)/(N_fert + N_manure + N_fix_crop)
  
  # cat("\nleaching loss / temperate cropland N inputs:\n")
  # print(median(N_leach[is_cropland & ds$Lon > -90 & ds$Lat > 35]))
  # 
  # cat("\ngaseous loss / temperate cropland N inputs:\n")
  # print(median(N_gas[is_cropland & ds$Lon > -90 & ds$Lat > 35]))
  
  #------------------------------------------------------------
  # Aglime 
  #------------------------------------------------------------
  
  # based on ag census county level analysis (see separate calibration script)
  #lp1 =  0.25
  #lp2 =  10^-6.07
  #lp3 =  1.12
  

  lp1 =  4.24e-01
  lp2 =  1.42e-07
  lp3 =  1.31 
  lp4 =  10^-6.5
  lp5 =  20  
  pH_c1 = 0
  pH_c2 = 1
  
  #------------------------------------------------------------
  # base cation removal / addition in croplands
  #------------------------------------------------------------
  
  # fertilizer forms
  # https://doi.org/10.5194/essd-9-149-2017
  
  # Manure: https://doi.org/10.1007/978-94-017-8807-6_1
  # average dairy solids, swine solids, and poultry
  # Ca: (mean(c(1.6,2.0,3.7))/mass("Ca"))/(mean(c(2.3,1.8,4.1))/mass("N")) = 0.31
  # Mg: (mean(c(0.7,0.5,0.6))/mass("Mg"))/(mean(c(2.3,1.8,4.1))/mass("N")) = 0.13

  Ca_N_manure = 0.31
  Mg_N_manure = 0.13
  
  # Energy Farm data:
  # http://dx.doi.org/10.1016/j.agee.2015.09.016
  # corn Ca: (3.175/mass("Ca"))/(21.84/mass("N")) = 0.05
  # corn Mg: (2.389/mass("Mg"))/(21.84/mass("N")) = 0.06
  # soy Ca: (0.837/mass("Ca"))/(5.4/mass("N")) = 0.05
  # soy Mg: (0.559/mass("Mg"))/(5.4/mass("N")) = 0.06
  
  # these numbers compare reasonably well with data from China: 
  # https://doi.org/10.1016/j.scitotenv.2017.09.289
  
  Ca_N_rem = 0.05
  Mg_N_rem = 0.06
    
  Ca_crop = (N_manure*Ca_N_manure - N_rem*Ca_N_rem)*is_cropland
  Mg_crop = (N_manure*Mg_N_manure - N_rem*Mg_N_rem)*is_cropland
  K_crop = 0 # assume K in = K out (reasonable based on NuGIS, https://nugis.tfi.org/)
  S_crop = 0 # assume S in = S out (zeros out S from sulfate based fertilizers)
  
  # dolomite required to meet Mg demand
  Do_req_tons_ha = -Mg_crop*(Mg_crop<0)*Do_FW*1e-6*10000 
  
  #------------------------------------------------------------
  # package minimum set of parameters required for driving system of DAEs
  parameters = quote(list(Ts,RC,V,theta, # (hydro)climate
                          h_soil,rho_soil,Vm,fm,rL, # soil physical parameters
                          pCO2, # soil pCO2
                          kH,K1,K2,Kw, # carbonic acid system parameters
                          KAl0,KAl1,KAl2,KAl3,KAl4,Gb_sol, # aluminum hydrolysis parameters
                          TF,Hr,nH,r1, # generalized silicate weathering rate parameters
                          Pl_stock,Pl_area,fAn,Pl_Ca,Pl_Na, # plagioclase stock, anorthite fraction, kinetic parameters, cation contents
                          Ks_stock,Ks_area,Ks_RRR,Ks_K, # orthoclase stock, kinetic parameters, cation contents
                          Cl_stock,Cl_area,Cl_Mg, # chlorite stock, kinetic parameters, cation contents
                          Il_stock,Il_area,Il_K, # illite stock, kinetic parameters, cation contents
                          Hb_stock,Hb_area,Hb_RRR,Hb_Ca,Hb_Mg, # hornblende stock, kinetic parameters, cation contents
                          Py_stock,Py_area,Py_RRR,Py_Ca,Py_Mg, # pyroxene stock, kinetic parameters, cation contents
                          Cc_stock,Cc_area,Cc_RFE_a,Cc_RFE_n,Cc_RFE_c,Cc_n_a,Cc_n_c,Cc_Ca,Cc_FW, # calcite stock, kinetic parameters, cation content
                          Do_stock,Do_area,Do_RFE_a,Do_RFE_n,Do_RFE_c,Do_n_a,Do_n_c,Do_Ca,Do_Mg,Do_FW, # dolomite stock, kinetic parameters, cation content
                          KsCc,KsDo, # calcite and dolomite equilibrium constants
                          KsIl,KsCl,KsSi, # silicate solubility constants
                          m,KOA1,KOA2,KOA3,KOAAl1,KOAAl2,KOAAl3, # organic acid parameters
                          Na_dep,K_dep,Ca_dep,Mg_dep,S_dep,Cl_dep,N_dep, # deposition inputs
                          rDOC,Q10,IDOC,# steady state anion concentrations
                          N_inputs_crop,N_inputs_nat,N_rem,DOM_CN,N_fert,N_fix_crop,N_manure,rNGL,
                          lp1,lp2,lp3,lp4,lp5,pH_c1,pH_c2,# liming parameters
                          is_cropland,Ca_crop,Mg_crop,Do_req_tons_ha,
                          CEC,tCEC,K_Al_Ca,K_Al_Mg,K_Al_Na,K_Al_K,K_Al_H)) # cation exchange
  parameters = setNames(eval(parameters),all.names(parameters,functions = F))
  parameters[lapply(parameters,length)==1] = lapply(parameters[lapply(parameters,length)==1],rep,each=nrow(ds))
  parameters = data.frame(parameters)
  
  return(parameters)
}

