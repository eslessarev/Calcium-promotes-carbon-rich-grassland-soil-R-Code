# reequilibrate.R
# Eric Slessarev
# 6/11/25

# Defines functions to obtain equilibrium given total pools for Ca, Mg, Na, and K (dissolved + exchange)
# used to estimate pH under laboratory conditions

# equilibrium_calcs specifies the system
# x, vector with:
# (1) pH
# (2) n, the coefficient for exchangeable Al3+ (unknown for solving the exchange system)

# parms, geochemical and environmental parameters

# pools, total (dissolved + exchange) pools for major ions, mol m-3 soil

# omega, saturation state for calcite from the field

equilibrium_calcs = function(x,parms,pools,omega){
  with(as.list(c(parms,pools)),{
    
    H = 10^-x[1]
    n = 10^x[2]
    
    # carbonate species
    HCO3 = (K1*kH*pCO2)/H
    CO3 = K1*K2*kH*pCO2/H^2
    
    # self ionization of water
    OH = Kw/H
    
    # Al species
    AlOH3 = KAl0
    Al = (AlOH3*KAl1*H^3)
    AlOH = (AlOH3*KAl2*H^2)
    AlOH2 = (AlOH3*KAl3*H)
    AlOH4 = (AlOH3*KAl4/H)
    
    # organic acids
    cDOC = cDOC*V/labV
    A3 = 1/(H^3/(KOA1*KOA2*KOA3) + H^2/(KOA2*KOA3) + H/(KOA3) + 1 + Al/KOAAl3 + H*Al/(KOAAl3*KOAAl2) + H^2*Al/(KOAAl1*KOAAl2*KOAAl3))
    RCOO = cDOC*m*A3*(1/3)*(H^2/(KOA2*KOA3) + 2*H/(KOA3) + 3)
    AlRCOO = cDOC*m*A3*(1/3)*(H*Al/(KOAAl3*KOAAl2) + 2*H^2*Al/(KOAAl1*KOAAl2*KOAAl3)) 
    
    if(!is.na(omega)){
      # equilibrium concentration for Ca if calcite is present
      cCa = omega*KsCc/CO3
      
      # equilibrium exchange fraction for Ca if calcite is present
      bCa = (n^2*cCa^3/K_Al_Ca)^(1/3)
      
    }else{
      # equilibrium exchange fractions for Ca without calcite
      bCa = Ca*(1/labV)*(n^2/K_Al_Ca)^(1/3)/(1+(n^2/K_Al_Ca)^(1/3)*(tCEC/2)*(1/labV))
      
      # steady state Ca concentration without calcite
      cCa = (Ca - bCa*tCEC/2)/labV
    }
    
    # cation exchange for remaining ions
    bAl = Al*n
    bMg = Mg*(1/labV)*(n^2/K_Al_Mg)^(1/3)/(1+(n^2/K_Al_Mg)^(1/3)*(tCEC/2)*(1/labV))
    bNa = Na*(1/labV)*(n/K_Al_Na)^(1/3)/(1+(n/K_Al_Na)^(1/3)*(tCEC)*(1/labV))
    bK = K*(1/labV)*(n/K_Al_K)^(1/3)/(1+(n/K_Al_K)^(1/3)*(tCEC)*(1/labV))
    bH = ((n*H^3)/K_Al_H)^(1/3)
    
    # ion state variable concentrations
    cMg = (Mg - bMg*tCEC/2)/labV
    cNa = (Na - bNa*tCEC)/labV
    cK = (K - bK*tCEC)/labV
    cNO3 = NO3/labV
    cSO4 = SO4/labV
    cCl = Cl/labV
    
    # charge balance expression
    anions = OH + HCO3 + 2*CO3 + RCOO + AlOH4 + 2*cSO4 + cNO3 + cCl
    cations = cK + cNa + 2*cCa + 2*cMg + 3*Al + 2*AlOH + AlOH2 + AlRCOO + H
    
    # constraints
    f1 = 1 - bAl - bK - bNa - bCa - bMg - bH
    f2 = anions - cations
    
    chem = c(pH=-log10(H),n=n,
             cCa=cCa,cMg=cMg,cNa=cNa,cK=cK,cNO3=cNO3,cSO4=cSO4,cCl=cCl,
             bCa=bCa,bMg=bMg,bNa=bNa,bK=bK,bAl=bAl,bH=bH)
    return(list(fvals = c(f2,f1),chem = chem))
  })
}

# wrapper function 
reequilibrate_fun = function(x,parms,pools,omega){
  calcs = equilibrium_calcs(x,parms,pools,omega)
  return(calcs$fvals)
}


# Function to solve for equilibrium given total pools for Ca, Mg, Na, and K (dissolved + exchange)
# used to estimate pH under laboratory conditions

reequilibrate =  function(parms,chem0,omega){
  with(as.list(c(parms,chem0)),{
    
    R = 8.314462e-3 # gas constant
    az = 273.15 # absolute zero
    Tlab = 20 # reference temperature
    pCO2_lab = 0.0004 # laboratory pCO2
    labV = as.numeric(parms["h_soil"]*parms["rho_soil"]) # laboratory water volume (assumes 1:1 mass ratio soil:water)
    
    # update parameters
    parms["cDOC"] = IDOC/(rL + rDOC*Q10^((Ts - 20)/10))/V
    parms["labV"] = labV
    parms["Ts"] = Tlab
    parms["pCO2"] = pCO2_lab 
    parms["kH"] = as.numeric(exp(thermo_parms["S_kH"]/R - thermo_parms["H_kH"]/(R*(Tlab+az))))
    parms["K1"] = as.numeric(exp(thermo_parms["S_K1"]/R - thermo_parms["H_K1"]/(R*(Tlab+az))))
    parms["K2"] = as.numeric(exp(thermo_parms["S_K2"]/R - thermo_parms["H_K2"]/(R*(Tlab+az))))
    parms["Kw"] = as.numeric(exp(thermo_parms["S_Kw"]/R - thermo_parms["H_Kw"]/(R*(Tlab+az))))
    parms["KsCc"] = as.numeric(exp(thermo_parms["S_Cc"]/R - thermo_parms["H_Cc"]/(R*(Tlab+az))))
    parms["KAl0"] = Gb_sol*as.numeric(exp(thermo_parms["S_KAl0"]/R - thermo_parms["H_KAl0"]/(R*(Tlab+az))))
    parms["KAl1"] = as.numeric(exp(thermo_parms["S_KAl1"]/R - thermo_parms["H_KAl1"]/(R*(Tlab+az))))
    parms["KAl2"] = as.numeric(exp(thermo_parms["S_KAl2"]/R - thermo_parms["H_KAl2"]/(R*(Tlab+az))))
    parms["KAl3"] = as.numeric(exp(thermo_parms["S_KAl3"]/R - thermo_parms["H_KAl3"]/(R*(Tlab+az))))
    parms["KAl4"] = as.numeric(exp(thermo_parms["S_KAl4"]/R - thermo_parms["H_KAl4"]/(R*(Tlab+az))))

    
    pools = chem0[!names(chem0)%in%c("pH","ln")]
    pH0 = chem0["pH"]
    ln0 = chem0["ln"]
      
    root = multiroot(reequilibrate_fun,start=c(pH0+0.1,ln0+0.1),
                     parms=c(parms),atol=1e-9,pools=pools,omega=omega)$root
    
    
    x = c(pH = root[[1]], ln = root[[2]])
    
    eq_chem = equilibrium_calcs(x,parms,pools,omega=omega)
    
    return(c(pH=as.numeric(root[[1]]),n=as.numeric(10^root[[2]]),eq_chem))
  })
}




