# thermodynamics.R
# Eric Slessarev
# 6/11/25

# queries thermodynamic data loaded with CHNOSZ 
# creates a vector "themro_parms" with thermodynamic parameters

# set energy units to J
E.units("J")

add.OBIGT("SUPCRT92","amorphous silica")

Tref = 25 # reference temperature is 25 C
ISref = 0 # assume ideal solution: IS is apparently typically 0.01 or less so this is generally not a huge effect

# calcite
thermo_Cc = subcrt(c("CaCO3","Ca+2","CO3-2"),c(-1,1,1),c("cr","aq","aq"),T=Tref,IS=ISref)$out

# dolomite
thermo_Do = subcrt(c("dolomite","Ca+2","Mg+2","CO3-2"),c(-1,1,1,2),c("cr","aq","aq","aq"),T=Tref,IS=ISref)$out

# Henry's constant for CO2
thermo_kH = subcrt(c("CO2","CO2"),c(-1,1),c("g","aq"),T=Tref,IS=ISref)$out

# K1 for carbonic acid system
thermo_K1 = subcrt(c("CO2","H2O","HCO3-","H+"),c(-1,-1,1,1),c("aq","liq","aq","aq"),T=Tref,IS=ISref)$out

# K2 for carbonic acid system
thermo_K2 = subcrt(c("HCO3-","CO3-2","H+"),c(-1,1,1),c("aq","aq","aq"),T=Tref,IS=ISref)$out

# dissociation constant for water
thermo_Kw = subcrt(c("H2O","OH-","H+"),c(-1,1,1),c("liq","aq","aq"),T=Tref,IS=ISref)$out

# gibbsite solubility
thermo_KAl0 = subcrt(c("gibbsite","Al(OH)3"),c(-1,1),c("cr","aq"),T=Tref,IS=ISref)$out

# Al hydrolysis 1
thermo_KAl1 = subcrt(c("Al(OH)3","H+","Al+3","H2O"),c(-1,-3,1,3),c("aq","aq","aq","liq"),T=Tref,IS=ISref)$out

# Al hydrolysis 2
thermo_KAl2 = subcrt(c("Al(OH)3","H+","AlOH+2","H2O"),c(-1,-2,1,2),c("aq","aq","aq","liq"),T=Tref,IS=ISref)$out

# Al hydrolysis 3
thermo_KAl3 = subcrt(c("Al(OH)3","H+","Al(OH)2+","H2O"),c(-1,-1,1,1),c("aq","aq","aq","liq"),T=Tref,IS=ISref)$out

# Al hydrolysis 4
thermo_KAl4 = subcrt(c("Al(OH)3","H2O","Al(OH)4-","H+"),c(-1,-1,1,1),c("aq","aq","aq","aq"),T=Tref,IS=ISref)$out

# clinochlore
thermo_Cl = subcrt(species = c("clinochlore","H+","Mg+2","Al(OH)3","SiO2","H2O"),
                   coef = c(-1,-10,5,2,3,6)/5,
                   state = c("cr","aq","aq","aq","aq","liq"),
                   T=Tref,IS=ISref)$out

# illite / muscovite
thermo_Il = subcrt(species = c("muscovite","H+","H2O","K+","Al(OH)3","SiO2"),
                   coef = c(-1,-1,-3,1,3,3),
                   state = c("cr","aq","liq","aq","aq","aq"),
                   T=Tref,IS=ISref)$out

# amorphous silica
thermo_Si = subcrt(species=c("amorphous silica","SiO2"),
                   coef=c(-1,1),
                   state = c("cr","aq"),
                   T=Tref,IS=ISref)$out 

# create named vector with thermodynamic parameters (standard enthalpies and entropies)
thermo_parms = c(H_Cc = thermo_Cc$H, S_Cc = thermo_Cc$S,
                 H_Do = thermo_Do$H, S_Do = thermo_Do$S,
                 H_kH = thermo_kH$H, S_kH = thermo_kH$S,
                 H_K1 = thermo_K1$H, S_K1 = thermo_K1$S,
                 H_K2 = thermo_K2$H, S_K2 = thermo_K2$S,
                 H_Kw = thermo_Kw$H, S_Kw = thermo_Kw$S,
                 H_KAl0 = thermo_KAl0$H, S_KAl0 = thermo_KAl0$S,
                 H_KAl1 = thermo_KAl1$H, S_KAl1 = thermo_KAl1$S,
                 H_KAl2 = thermo_KAl2$H, S_KAl2 = thermo_KAl2$S,
                 H_KAl3 = thermo_KAl3$H, S_KAl3 = thermo_KAl3$S,
                 H_KAl4 = thermo_KAl4$H, S_KAl4 = thermo_KAl4$S,
                 H_Il = thermo_Il$H, S_Il = thermo_Il$S,
                 H_Cl = thermo_Cl$H, S_Cl = thermo_Cl$S,
                 H_Si = thermo_Si$H, S_Si = thermo_Si$S)

thermo_parms = thermo_parms/1000 # convert to kJ
                 