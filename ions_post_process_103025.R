# ions_post_process.R
# Eric Slessarev
# 05/12/25

# this script creates two functions for post-processing on ions model output
# QC_ions() makes diagnostic plots for a run at validation points across the USA
# Ca_budget() does some after-the-fact calculations of Ca budget components

# QC_ions()
# inputs: ds, the dataset to be plotted
# outputs: plots

QC_ions =  function(ds){
  layout(matrix(1:4,2,2,byrow=T))
  
  # pH versus ratio of exchangeable bases to Al
  plot(log10((1-ds$bAl)/ds$bAl),ds$lpH,ylim=c(3,9),xlim=c(-3,4),pch=19,col="gray",
       xlab="log(BC-X/Al-X)",ylab="predicted pH, 0-30 cm")
  abline(5,0.33,col="red")
  
  # assign colors:
  # blue = cropland
  # orange = non-cropland
  # purple = calcareous cropland
  # red = calcareous non-cropland
  cp = ifelse(ds$cl == 1,"blue","orange")
  cp[ds$cl == 1 & (ds$Cc_area + ds$Do_area)>0] = "purple"
  cp[ds$cl == 0 & (ds$Cc_area + ds$Do_area)>0] = "red"
  
  # predicted pH versus observed pH of top 100 cm of soil
  plot(ds$lpH,ds$pH100cm,col=cp,xlim=c(3,10),ylim=c(3,10),pch=19,cex=0.5,
       xlab="predicted pH, 0-30 cm",ylab="observed pH, 0-30 cm")
  abline(0,1,col="blue")
  
  # observed pH versus longitude
  plot(ds$Lon,ds$pH100cm,pch=19,cex=0.5,ylim=c(3,10),col=cp,
       xlab="longitude",ylab="observed pH, 0-30 cm")
  abline(h=5,col="red")
  abline(h=8.2,col="red")
  
  # predicted pH versus longitude
  plot(ds$Lon,ds$lpH,pch=19,cex=0.5,ylim=c(3,10),col=cp,
       xlab="longitude",ylab="predicted pH, 0-30 cm")
  abline(h=5,col="red")
  abline(h=8.2,col="red")
}



# Ca_budget()
# inputs: ds, the dataset which will have its Ca budget computed
# outputs: ds with appended columns

Ca_budget = function(ds){
  
  # silicate weathering Ca release (plagioclase, hornblende, pyroxene) (mol m-2 y-1)
  ds$SW = ds$Pl_Ca*ds$Pl_dis + ds$Hb_Ca*ds$Hb_dis + ds$Py_Ca*ds$Py_dis
  
  # deposition (mol m-2 y-1)
  ds$DE = ds$Ca_dep
  
  # agricultural liming (mol m-2 y-1)
  ds$AL = ds$Ca_lime
  
  # calcium carbonate weathering (zero if net precipitation occurs) (mol m-2 y-1)
  ds$Cc_W = ds$Cc_Ca*ifelse(ds$Cc_dis_net>0,ds$Cc_dis_net,0)
  
  # dolomite weathering (zero if net precipitation occurs) (mol m-2 y-1)
  ds$Do_W = ds$Do_Ca*ifelse(ds$Do_dis_net>0,ds$Do_dis_net,0)
  
  # total carbonate weathering (mol m-2 y-1)
  ds$CW = ds$Cc_W + ds$Do_W
  
  # total inputs of Ca (mol m-2 y-1)
  ds$TI = ds$DE + ds$SW + ds$CW + ds$AL
  
  # fractional contributions of each component (unitless)
  ds$fSW =ds$SW/ds$TI
  ds$fDE =ds$DE/ds$TI
  ds$fAL =ds$AL/ds$TI
  ds$fCW = ds$CW/ds$TI
  return(ds)
}







# BC_budget()
# inputs: ds, the dataset which will have its Ca budget computed
# outputs: ds with appended columns

BC_budget = function(ds){
  
  # silicate weathering Ca release (plagioclase, hornblende, pyroxene) (mol m-2 y-1)
  ds$Ca_SW = ds$Pl_Ca*ds$Pl_dis + ds$Hb_Ca*ds$Hb_dis + ds$Py_Ca*ds$Py_dis
  
  # deposition (mol m-2 y-1)
  ds$Ca_DE =  ds$Ca_dep
  
  # agricultural liming (mol m-2 y-1)
  ds$Ca_AL = ds$Ca_dep
  
  # calcium carbonate weathering (zero if net precipitation occurs) (mol m-2 y-1)
  ds$Ca_Cc_W = ds$Cc_Ca*ifelse(ds$Cc_dis_net>0,ds$Cc_dis_net,0)
  
  # dolomite weathering (zero if net precipitation occurs) (mol m-2 y-1)
  ds$Ca_Do_W = ds$Do_Ca*ifelse(ds$Do_dis_net>0,ds$Do_dis_net,0)
  
  # total carbonate weathering (mol m-2 y-1)
  ds$Ca_CW = ds$Ca_Cc_W + ds$Ca_Do_W
  
  # total inputs of Ca (mol m-2 y-1)
  ds$Ca_TI = ds$Ca_DE + ds$Ca_SW + ds$Ca_CW + ds$Ca_AL
  
  # fractional contributions of each component (unitless)
  ds$Ca_fSW =ds$Ca_SW/ds$Ca_TI
  ds$Ca_fDE =ds$Ca_DE/ds$Ca_TI
  ds$Ca_fAL =ds$Ca_AL/ds$Ca_TI
  ds$Ca_fCW = ds$Ca_CW/ds$Ca_TI

  # silicate weathering Mg release (chlorite, hornblende, pyroxene) (mol m-2 y-1)
  ds$Mg_SW = ds$Hb_Mg*ds$Hb_dis + ds$Py_Mg*ds$Py_dis + ds$Cl_Mg*ds$Cl_dis
  
  # deposition (mol m-2 y-1)
  ds$Mg_DE =  ds$Mg_dep
  
  # agricultural liming (mol m-2 y-1)
  ds$Mg_AL = ds$Ca_dep
  
  # dolomite weathering (zero if net precipitation occurs) (mol m-2 y-1)
  ds$Mg_Do_W = ds$Do_Mg*ifelse(ds$Do_dis_net>0,ds$Do_dis_net,0)
  
  # total carbonate weathering (mol m-2 y-1)
  ds$Mg_CW = ds$Mg_Do_W
  
  # total inputs of Mg (mol m-2 y-1)
  ds$Mg_TI = ds$Mg_DE + ds$Mg_SW + ds$Mg_CW + ds$Mg_AL
  
  # fractional contributions of each component (unitless)
  ds$Mg_fSW =ds$Mg_SW/ds$Mg_TI
  ds$Mg_fDE =ds$Mg_DE/ds$Mg_TI
  ds$Mg_fAL =ds$Mg_AL/ds$Mg_TI
  ds$Mg_fCW = ds$Mg_CW/ds$Mg_TI
  
  
  # silicate weathering Na release (plagioclase) (mol m-2 y-1)
  ds$Na_SW = ds$Pl_Na*ds$Pl_dis
  
  # deposition (mol m-2 y-1)
  ds$Na_DE =  ds$Na_dep
  
  # total inputs of Na (mol m-2 y-1)
  ds$Na_TI = ds$Na_DE + ds$Na_SW
  
  # fractional contributions of each component (unitless)
  ds$Na_fSW =ds$Na_SW/ds$Na_TI
  ds$Na_fDE =ds$Na_DE/ds$Na_TI

  
  
  # silicate weathering K release (plagioclase) (mol m-2 y-1)
  ds$K_SW = ds$Ks_K*ds$Ks_dis + ds$Il_K*ds$Il_dis
  
  # deposition (mol m-2 y-1)
  ds$K_DE =  ds$K_dep
  
  # total inputs of K (mol m-2 y-1)
  ds$K_TI = ds$K_DE + ds$K_SW
  
  # fractional contributions of each component (unitless)
  ds$K_fSW =ds$K_SW/ds$K_TI
  ds$K_fDE =ds$K_DE/ds$K_TI
  
  return(ds)
}



