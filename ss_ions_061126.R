# ss_ions.R
# Eric Slessarev
# 06/11/26

# several functions for solving the model at steady state

# HfunSS()
# function obtains steady-state soil pH given 'average' environmental conditions
# exchange reactions are ignored at steady state (they only matter under transient conditions)
# exchange pools are solved later after pH is obtained

Hfun_ss = function(pH,parms){
  with(as.list(parms),{
    
    H = 10^-pH
    
    # (1) equilibrium expressions for non-conserved ions
    
    # carbonate species
    HCO3 = (K1*kH*pCO2)/H
    CO3 = K1*K2*kH*pCO2/H^2
    
    # self ionization of water
    OH = Kw/H
    
    # Al species
    AlOH3 = KAl0
    Al = KAl0*KAl1*H^3
    AlOH = KAl0*KAl2*H^2
    AlOH2 = KAl0*KAl3*H
    AlOH4 = KAl0*KAl4/H
    
    # dissolved Si
    H4SiO4 = KsSi
    
    # (2) steady state concentrations
    
    # endogenous input: silicate dissolution rates
    Pl_dis = r1*TF*theta*Pl_area*(H/Hr)^nH
    Ks_dis = r1*TF*theta*Ks_RRR*Ks_area*(H/Hr)^nH
    Hb_dis = r1*TF*theta*Hb_RRR*Hb_area*(H/Hr)^nH
    Py_dis = r1*TF*theta*Py_RRR*Py_area*(H/Hr)^nH
    Il_dis = r2*TF*theta*Il_area*(H/Hr)^nH
    Cl_dis = r2*TF*theta*Cl_area*(H/Hr)^nH
    
    # (gross) calcite and dolomite dissolution
    Cc_dis = r3*theta*Cc_area*(Cc_RFE_a*H^Cc_n_a + Cc_RFE_n + Cc_RFE_c*pCO2^Cc_n_c)
    Do_dis = r3*theta*Do_area*(Do_RFE_a*H^Do_n_a + Do_RFE_n + Do_RFE_c*pCO2^Do_n_c)
    
    # pH dependent input: liming (ton ha-1 y-1)
    
    # approximate lab pH from in situ field pH (linear regression)
    lpH_approx = pH_c2*log10(1/H) + pH_c1
    lH_approx = 10^-lpH_approx 
    
    # liming rate is based on field pH
    lime_max = lp1*(1-exp(-(lH_approx/lp2)^lp3))
    liming = is_cropland*lime_max*(1-exp(-(lH_approx/lp4)^lp5))

    # dolomite in lime is set by Mg demand or by liming rate
    Do_lime = min(Do_req_tons_ha,liming)
    
    # calcite in lime is residual
    Cc_lime = liming - Do_lime
    
    Mg_lime = is_cropland*Do_lime*1e6/10000/Do_FW*Do_Mg
    Ca_lime = is_cropland*(Cc_lime*1e6/10000/Cc_FW*Cc_Ca + Do_lime*1e6/10000/Do_FW*Do_Ca)
    
    # net Ca and Mg removal in biomass
    Ca_crop = is_cropland*Ca_crop
    Mg_crop = is_cropland*Mg_crop
    
    # DOC concentration
    cDOC = IDOC/(rL + rDOC*Q10^((Ts - 20)/10))/V
    
    # N budget
    DON_exp = (1/DOM_CN)*cDOC*V*rL
    N_budget_crop = N_inputs_crop - N_rem - DON_exp
    N_budget_nat = N_inputs_nat - DON_exp
    N_budget_crop[N_budget_crop < 0.1] = 0.1
    N_budget_nat[N_budget_nat < 0] = 0
    N_inputs = N_budget_crop*is_cropland + N_budget_nat*(1 - is_cropland)
    
    # sum inputs
    Ca_in = Ca_dep + Cc_dis*Cc_Ca + Do_dis*Do_Ca + Pl_dis*Pl_Ca + Hb_dis*Hb_Ca + Py_dis*Py_Ca + Ca_crop + Ca_lime
    Mg_in = Mg_dep + Do_dis*Do_Mg + Hb_dis*Hb_Mg + Py_dis*Py_Mg + Cl_dis*Cl_Mg + Mg_crop + Mg_lime
    Na_in = Na_dep + Pl_dis*Pl_Na
    K_in = K_dep + Ks_dis*Ks_K + Il_dis*Il_K
    N_in = N_inputs
    S_in = S_dep
    Cl_in = Cl_dep    
    
    Ca_in = Ca_in*(Ca_in>0)
    Mg_in = Mg_in*(Mg_in>0)
    
    # combined losses, including gross precipitation of secondary calcite, phyllosilicates
    Ca_l = rL + Cc_dis/(V*KsCc/CO3)*Cc_Ca
    Mg_l = rL + Cl_dis*(AlOH3^(2/5)*H4SiO4^(3/5))/(V*KsCl*H^2)*Cl_Mg
    Na_l = rL
    K_l = rL + Il_dis*(AlOH3^(3)*H4SiO4^(3))/(V*KsCl*H)*Il_K
    S_l = rL 
    Cl_l = rL
    N_l = rL + rNGL/N_inputs_nat*(1-is_cropland) + rNGL/N_inputs_crop*is_cropland
    
    # steady state ion concentrations: Ca and Mg
    # these are quadratics when calcite or dolomite are present (the system becomes second order)
    # when no carbonates are present the stock is just inputs/losses
    
    if(Do_area > 0){
      alpha = (Do_dis*CO3^2)/(V^2*KsDo)

      # quadratic for Ca
      Ca_t1 = Ca_l
      Ca_t2 = (Mg_in - Ca_in) + Mg_l*Ca_l/alpha
      Ca_t3 = -Ca_in*Mg_l/alpha
      cCa = ((-Ca_t2 + sqrt(Ca_t2^2 - 4*Ca_t1*Ca_t3))/(2*Ca_t1))/V

      # quadratic for Mg
      Mg_t1 = Mg_l
      Mg_t2 = (Ca_in - Mg_in) + Mg_l*Ca_l/alpha
      Mg_t3 = -Mg_in*Ca_l/alpha
      cMg = ((-Mg_t2 + sqrt(Mg_t2^2 - 4*Mg_t1*Mg_t3))/(2*Mg_t1))/V

    }else{
      # concentrations when carbonates are not present
      cCa = (Ca_in/Ca_l)/V
      cMg = (Mg_in/Mg_l)/V
    }

    # steady state ion concentrations: Na, K, Cl, DOC, NO3, SO4
    cNO3 = (N_in/N_l)/V
    cSO4 = (S_in/S_l)/V
    cCl = (Cl_in/Cl_l)/V
    cNa = (Na_in/Na_l)/V
    cK = (K_in/K_l)/V
    
    # (1) equilibrium expressions for DOC-Al complexation
    
    # organic acid and organo-Al complexes, triprotic model
    
    # A3 is an algebraic term, specified here to make the solutions for RCOO and AlRCOO compact
    A3 = 1/(H^3/(KOA1*KOA2*KOA3) + H^2/(KOA2*KOA3) + H/(KOA3) + 1 + Al/KOAAl3 + H*Al/(KOAAl3*KOAAl2) + H^2*Al/(KOAAl1*KOAAl2*KOAAl3))
    
    # organic anions
    RCOO = cDOC*m*A3*(1/3)*(H^2/(KOA2*KOA3) + 2*H/(KOA3) + 3)
    
    # al-organic ion pairs
    AlRCOO = cDOC*m*A3*(1/3)*(H*Al/(KOAAl3*KOAAl2) + 2*H^2*Al/(KOAAl1*KOAAl2*KOAAl3)) 
    
    # final charge balance expression
    anions = OH + HCO3 + 2*CO3 + RCOO + AlOH4 + 2*cSO4 + cNO3 + cCl
    cations = cK + cNa + 2*cCa + 2*cMg + 3*Al + 2*AlOH + AlOH2 + AlRCOO + H

    # specify outputs
    
    # charge balance (the objective quantity: this must equal zero)
    f = anions - cations
    
    # net dissolution of calcite and dolomite
    Cc_dis_net = Cc_dis*(1 - cCa*CO3/KsCc)
    Do_dis_net = Do_dis*(1 - cMg*cCa*CO3^2/KsDo)
    
    # concentrations
    conc = c(cCa=cCa,cMg=cMg,cNa=cNa,cK=cK,cNO3=cNO3,cSO4=cSO4,cCl=cCl,cDOC=cDOC)
    
    # dissolution rates
    dis = c(Pl_dis = Pl_dis,Il_dis = Il_dis,Cl_dis = Cl_dis,
            Ks_dis = Ks_dis,Hb_dis = Hb_dis,Py_dis = Py_dis,
            Cc_dis_net = Cc_dis_net,
            Do_dis_net = Do_dis_net)
    
    # liming rates
    lime = c(Ca_lime=Ca_lime,Mg_lime=Mg_lime,tot_lime=liming)
    
    
    return(list(f=f,conc=conc,dis=dis,lime=lime))  
  })
  
}

# solve_Hfun_ss()
# wrapper for Hfun_ss
solve_Hfun_ss = function(pH,parms){
  with(as.list(parms),{
    f = Hfun_ss(pH,parms)$f
    return(f)
  })
}


# ss_ions_sys()
# function to solve for exchange pools at steady state
# function only of model parameters

ss_ions_sys = function(parms){

    # solve for H given parameters
    pH = uniroot(solve_Hfun_ss,interval=c(3,10),parms=c(parms),extendInt="yes")$root
    
    # obtain other outputs
    sol = Hfun_ss(pH,parms)
    conc = sol$conc
    dis = sol$dis
    lime=sol$lime
    H = 10^-pH
    
    # do exchange calculations
    with(as.list(c(parms,conc)),{
    
      # coefficients of polynomial for finding Al ratio (n)
      # n is the ratio of dissolved Al to exchangeable Al
      # this is the (arbitrary) unknown used to solved the exchange equations
      # once n is known all else follows
      
      pa = KAl0*KAl1*H^3
      pb = cCa/K_Al_Ca^(1/3) + cMg/K_Al_Mg^(1/3)
      pc = cNa/K_Al_Na^(1/3) + cK/K_Al_K^(1/3) + H/K_Al_H^(1/3)
      pd = -1
  
      roots = polyroot(c(pd,pc,pb,pa))
      x = Re(roots[abs(Arg(roots)) < 1e-10])
      n = x^3
      
      # get exchange fractions (relative abundance of each ion's charge on the complex)
      bCa = (n^2*cCa^3/K_Al_Ca)^(1/3)
      bMg = (n^2*cMg^3/K_Al_Mg)^(1/3)
      bNa = (n*cNa^3/K_Al_Na)^(1/3)
      bK = (n*cK^3/K_Al_K)^(1/3)
      bAl = n*KAl0*KAl1*H^3
      bH = ((n*H^3)/K_Al_H)^(1/3)
      
      # get totals stocks in mol m-3, exchangeable plus dissolved 
      Ca = cCa*V + bCa*tCEC/2
      Mg = cMg*V + bMg*tCEC/2
      Na = cNa*V + bNa*tCEC
      K = cK*V + bK*tCEC
      NO3 = cNO3*V
      SO4 = cSO4*V
      Cl = cCl*V

      # outputs
      y = c(Ca=Ca,Mg=Mg,Na=Na,K=K,NO3=NO3,SO4=SO4,Cl=Cl,ln=log10(n),pH=pH)
      xfrac = c(bCa=bCa,bMg=bMg,bNa=bNa,bK=bK,bAl=bAl,bH=bH)
      return(list(y=y,conc=conc,xfrac=xfrac,dis=dis,lime=lime))
  })
}


# ss_ions()
# function determines field and lab pH given parms

ss_ions = function(parms){
  with(as.list(c(parms)),{
    
    # solve for field conditions using ss_ions_sys()
    sol_nc = ss_ions_sys(parms)
 
    # field pools, exchangeable plus dissolved (mol m-3)
    fps = sol_nc$y
    
    # field concentrations, mol l-1
    conc = sol_nc$conc
    
    # field exchange fractions
    xfrac = sol_nc$xfrac
    
    # disolution rates
    dis = sol_nc$dis
    
    # liming rates
    lime = sol_nc$lime
    
    # field [H+]
    H = 10^-fps["pH"]
    
    # field carbonate ion concentration
    CO3 = K1*K2*kH*pCO2/H^2
    
    # field saturation state
    omega_field = conc["cCa"]*CO3/KsCc 
    
    # if carbonates are present, reequilibrate holding omega constant
    # otherwise simply reequilibrate
  
    if(Cc_area > 0){
      lEQ = reequilibrate(parms,fps,omega=omega_field)$pH
    }else{
      lEQ = reequilibrate(parms,fps,omega=NA)$pH
    }
    
    return(c(fps,conc,xfrac,dis,lpH=as.numeric(lEQ),lime))
  })
}

# run_ss_ions()
# function solves model for field and lab pH, all other outputs
# takes parameters from a "pframe" (parameter data frame)
# each row in the pframe is an instance / location with unique parameters
# row index is input "i"
# fitps are unknown / fitted parameters (not supplied in pframe)

run_ss_ions = function(i,pframe,fitps){
  fparms = unlist(pframe[i,])
  fparms = fparms[!names(fparms)%in%names(fitps)]
  parms = c(fitps,fparms)
  ans = ss_ions(parms)
  return(ans)
}


# run_ss_ions_all()
# function solves model for whole pframe
# iterates over the rows in pframe
# manages liming by running without agriculture first to get pH_target
# then calculates lime required to meet pH_target

run_ss_ions_all = function(pframe,fitps,outvars){
  pframe$seq = 1:nrow(pframe)
  
  # preallocate data frame for storing predictions
  predictions = data.frame(matrix(NA,nrow(pframe),length(outvars)))
  colnames(predictions) = outvars

  # initial pframe has no croplands
  pframe_init = pframe
  pframe_init$is_cropland = F
  
  # run non cropland first
  for(i in 1:nrow(pframe)){
    run = run_ss_ions(i,pframe_init,fitps)
    predictions[i,] = run[match(outvars,names(run),)]
  }

  # get approximation converting field to lab pH for non-calcareous soils
  pHconv_NC = lm(lpH~pH,predictions[pframe$Cc_area==0,])

  if(sum(pframe$Cc_area>0)>0){
    # if there are carbonates in the pframe
    # get approximation converting field to lab pH for calcareous soils
    pHconv_C = lm(lpH~pH,predictions[pframe$Cc_area>0,])
    
    # populate c1 and c2 parameters for converting field to lab pH
    pframe$pH_c1 = ifelse(pframe$Cc_area==0,coef(pHconv_NC)[1],coef(pHconv_C)[1])
    pframe$pH_c2 = ifelse(pframe$Cc_area==0,coef(pHconv_NC)[2],coef(pHconv_C)[2])
  }else{
    
    # populate c1 and c2 parameters for converting field to lab pH
    pframe$pH_c1 = coef(pHconv_NC)[1]
    pframe$pH_c2 = coef(pHconv_NC)[2]
  }
  
  # set pH target (pH target is lp4)
  sub_index = pframe$is_cropland==1&!is.na(predictions$lpH)
  pframe$lp4[sub_index] = 10^-predictions$lpH[sub_index]
  
  # split data into cropland and non-cropland components
  if(sum(pframe$is_cropland)>0){
    pframe_cl = pframe[pframe$is_cropland==1,]

    # run cropland with updated parameters for converting to lpH
    for(i in 1:nrow(pframe_cl)){
      run = run_ss_ions(i,pframe_cl,fitps)
      predictions[pframe_cl$seq[i],] = run[match(outvars,names(run),)]
    }
  }
  
  # attach predictions to the prframe
  predictions = cbind(pframe,predictions)

  return(predictions)
}

