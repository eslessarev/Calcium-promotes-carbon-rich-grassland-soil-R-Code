# attach_parameters.R
# Eric Slessarev
# 06/11/26

# Script for attaching environmental parameters at a set of coordinates
# data extraction at locations given by run_pts
# optional gap filling via inverse distance weighting (used for national scale grid)

attach_parameters = function(run_pts,yes_gapfill){
  
  # neighborhood for inverse distance weighting and calculating spatial weights (km)
  neighborhood_size = 75
  
  # time frame for averaging climate, deposition, and fertilizer inputs
  ref_years = 2001:2010
  
  # Loading packages--------------------------------------------
  init_size = ncol(run_pts)
  
  setwd(script_dir)
  
  # inverse distance weighting function
  source(paste("SLP_IDW_",version_stamp,".R",sep=""))
  
  # function for collating deposition data
  source(paste("get_dep_",version_stamp,".R",sep=""))
  setwd(data_dir)
  
  # Merge environmental data------------------------------------------ 
  
  # ---------------------------------------------------------------------------------------
  # GLEAM 3.8a
  # GLEAM soil moisture, root zone
  # https://doi.org/10.5194/gmd-10-1903-2017, 2017
  
  SM_GLEAM = rast("GLEAM/SMroot_1980-2022_GLEAM_v3.8a_YR.nc")
  SM_GLEAMm = app(SM_GLEAM[[year(time(SM_GLEAM)) %in% ref_years]],fun=mean,na.rm=T)
  run_pts$SM_GLEAM = extract(SM_GLEAMm,run_pts)$mean*1000 # in mm H2O per m^3
  
  # GLEAM root zone field capacity and wilting point
  fc = rast("GLEAM/fieldcap.dat")
  wp = rast("GLEAM/wiltpoint.dat")
  
  run_pts$FC = extract(fc,st_transform(run_pts,st_crs(fc)))$fieldcap
  run_pts$WP = extract(wp,st_transform(run_pts,st_crs(wp)))$wiltpoint
  
  # ---------------------------------------------------------------------------------------
  # Global streamflow characteristics dataset
  # https://www.gloh2o.org/gscd/
  # https://doi.org/10.1175/JHM-D-14-0155.1
  # alternative data driven recharge product
  GSCD = nc_open("GSCD_v2.0/GSCD_v2.0.nc")
  Q_GSCD = rast(ncvar_get(GSCD,"QMEAN"))
  ext(Q_GSCD) = c(-180,180,-90,90)
  crs(Q_GSCD) = crs("EPSG:4326")
  run_pts$Q_GSCD = extract(Q_GSCD,st_transform(run_pts,st_crs(Q_GSCD)),ID=F)[,1]
  
  # use the first BFI definition
  BFI_GSCD = rast(ncvar_get(GSCD,"BFI1"))
  ext(BFI_GSCD) = c(-180,180,-90,90)
  crs(BFI_GSCD) = crs("EPSG:4326")
  run_pts$BFI_GSCD = extract(BFI_GSCD,st_transform(run_pts,st_crs(BFI_GSCD)),ID=F)[,1]
  run_pts$RC_GSCD = run_pts$Q_GSCD*run_pts$BFI_GSCD
  
  # ---------------------------------------------------------------------------------------
  # mean annual soil temperature, 5-15cm
  # https://doi.org/10.1111/gcb.16060
  # https://doi.org/10.5281/zenodo.4558732
  
  ST5_15 = rast("Lembrechts_soilT/SBIO1_Annual_Mean_Temperature_5_15cm.tif")
  run_pts$MAT = extract(ST5_15,st_transform(run_pts,st_crs(ST5_15)),ID=F)[,1]
  
  # ---------------------------------------------------------------------------------------
  # monthly precipitation record from Prism (1991-2020 normal)
  # https://prism.oregonstate.edu/terms/
  
  map = rast("prism_ppt_us_30s_2020_avg_30y/prism_ppt_us_30s_2020_avg_30y.tif")
  run_pts$MAP = extract(map,st_transform(run_pts,st_crs(map)),ID=F)[,1]
  
  # grassland or savanna from ISLSCP
  # doi:10.3334/ORNLDAAC/961; https://daac.ornl.gov/ISLSCP_II/guides/potential_veg_xdeg.html  
  pv_islscp = rast("potential_veg_xdeg_961/data/potential_veg_hd.asc")
  run_pts$pv_islscp = extract(pv_islscp,run_pts)[,2]
  run_pts$gl = run_pts$pv_islscp %in% c(9,10)
  
  # ---------------------------------------------------------------------------------------
  # extract MOD 17 NPP
  # Ref: http://dx.doi.org/10.1016/j.rse.2004.12.011
  # Ref: https://modis.gsfc.nasa.gov/data/dataprod/mod17.php
  setwd(data_dir)
  
  # data are tiled, loop through tiles
  if(!"modis_multi.tif"%in%list.files()){
  
    sin_grid = st_read("MOD17/modis_grid/modis_sinusoidal_grid_world.shp","modis_sinusoidal_grid_world")
    sin_data = extract(vect(sin_grid),vect(st_transform(run_pts,st_crs(sin_grid))))
    sin_data$tile = paste("h",sprintf("%02d",sin_data$h),"v",sprintf("%02d",sin_data$v),sep="")
    run_pts$tile = sin_data$tile
    run_pts$MOD17 = rep(0,nrow(run_pts))
    alltiles = unique(sin_data$tile)
    
    for(y in 1:length(ref_years)){
      year = ref_years[y]
      setwd(paste(data_dir,"MOD17/",year,sep=""))
      for(i in 1:length(alltiles)){
        tile = alltiles[i]
        files = list.files()
        file = files[grepl(tile,files)& !grepl("xml",files)]
        if(length(file)>0){
          tiler = rast(file[length(file)])["Npp_500m"]
          tiler[tiler>3] = NA
          if(!exists("modis_mosaic")){
            modis_mosaic = tiler
          }else{
            modis_mosaic = terra::mosaic(modis_mosaic,tiler)
          }
        }
      }
      if(!exists("modis_multi")){
        modis_multi = rast(modis_mosaic,nlyrs=length(ref_years))
        modis_multi[[y]] = modis_mosaic[[1]]
      }else{
        modis_multi[[y]] = modis_mosaic[[1]]
      }
    
    }
  }else{
    modis_multi = rast("modis_multi.tif")
  }
  
  extd = extract(modis_multi,st_transform(run_pts,st_crs(modis_multi)),ID=F)
  run_pts$MOD17 = apply(extd,1,mean,na.rm=T)
  
  # ---------------------------------------------------------------------------------------
  # estimate mineralogy from USGS NASGLP
  # https://pubs.usgs.gov/of/2014/1082/pdf/ofr2014-1082.pdf
  # https://pubs.usgs.gov/ds/801/
  
  # Perform inverse distance weighting
  setwd(data_dir)
  
  A_us = read.csv("NASGLP/Appendix_3a_Ahorizon_18Sept2013.csv",na.strings = "<0.01")
  A_us = A_us[apply(A_us=="N.S.",1,sum,na.rm=T)==0,]
  A_us[,5:ncol(A_us)] = as.numeric(as.matrix(A_us[,5:ncol(A_us)]))
  A_us[is.na(A_us)] = 0
  
  # Read in C horizon samples and apply LLDs
  C_us = read.csv("NASGLP/Appendix_4a_Chorizon_18Sept2013.csv",na.strings = "<0.01")
  C_us = C_us[,!colnames(C_us) %in% c("Latitude","Longitude")]
  C_us = C_us[apply(C_us=="N.S.",1,sum,na.rm=T)==0,]
  C_us[,3:ncol(C_us)] = as.numeric(as.matrix(C_us[,3:ncol(C_us)]))
  C_us[is.na(C_us)] = 0
  
  # Merge A and C horizons
  SLP = merge(A_us,C_us,"SiteID")
  
  # manual averaging
  SLP$Pl_pct = (SLP$A_Tot_Plag + SLP$C_Tot_Plag)/2 
  SLP$Ks_pct = (SLP$A_Tot_K_fs + SLP$C_Tot_K_fs)/2 
  SLP$Hb_pct = (SLP$A_Hornbl + SLP$C_Hornbl)/2 
  SLP$Py_pct = (SLP$A_Pyroxene + SLP$C_Pyroxene)/2 
  SLP$Cc_pct = (SLP$A_Calcite + SLP$C_Calcite)/2 
  SLP$Do_pct = (SLP$A_Dolomite + SLP$C_Dolomite)/2 
  SLP$Na_pct = (SLP$A_Na + SLP$C_Na)/2 
  SLP$K_pct = (SLP$A_K + SLP$C_K)/2 
  SLP$Mg_pct = (SLP$A_Mg + SLP$C_Mg)/2 
  
  # Shrink the dataset (speeds up the rest of the code)
  SLP = SLP[,c("SiteID","A_LabID","Longitude","Latitude",
               "Pl_pct","Ks_pct","Hb_pct","Py_pct","Cc_pct","Do_pct",
               "Na_pct","K_pct","Mg_pct")]
  
  cat("\n\nMineralogy estimates for the NCSS pedons:\n\n")
  run_pts = SLP_IDW(run_pts,SLP,neighborhood_size)
  
  # ---------------------------------------------------------------------------------------
  # attach deposition data from EPA NTN
  # https://nadp.slh.wisc.edu/committees/tdep/#tdep-maps;  https://doi.org/10.5194/gmd-142867-2021
  # https://doi.org/10.1016/j.atmosenv.2014.04.008
  run_pts = getdep("Ca",run_pts,"deposition/",ref_years)
  run_pts = getdep("Na",run_pts,"deposition/",ref_years)
  run_pts = getdep("K",run_pts,"deposition/",ref_years)
  run_pts = getdep("Mg",run_pts,"deposition/",ref_years)
  run_pts = getdep("S",run_pts,"deposition/",ref_years)
  run_pts = getdep("N",run_pts,"deposition/",ref_years)
  run_pts = getdep("Cl",run_pts,"deposition/",ref_years)
  
  # ---------------------------------------------------------------------------------------
  # 1850 deposition data from ACCMIP
  # https://doi.org/10.5194/acp-13-7997-2013
  setwd("deposition/all_fields_062013")
  
  nhx_1850 = rotate(rast("accmip_nhx_acchist_1850.nc"))
  noy_1850 = rotate(rast("accmip_noy_acchist_1850.nc"))
  sox_1850 = rotate(rast("accmip_sox_acchist_1850.nc"))
  
  NAflag(nhx_1850) = -9999
  NAflag(noy_1850) = -9999
  NAflag(sox_1850) = -9999
  
  spy = 60*60*24*365.25 # seconds per year
  
  run_pts$N_ddep_1850 = 1e3/mass("N")*spy*(extract(noy_1850$drydep_noy,run_pts)[,2] + extract(nhx_1850$drydep_nhx,run_pts)[,2])
  run_pts$N_wdep_1850 = 1e3/mass("N")*spy*(extract(noy_1850$wetdep_noy,run_pts)[,2] + extract(nhx_1850$wetdep_nhx,run_pts)[,2])
  run_pts$S_ddep_1850 = 1e3/mass("S")*spy*extract(sox_1850$drydep_sox,run_pts)[,2]
  run_pts$S_wdep_1850 = 1e3/mass("S")*spy*extract(sox_1850$wetdep_sox,run_pts)[,2]
  
  setwd(data_dir)
  
  # ---------------------------------------------------------------------------------------
  # N budget from Swaney et al. 2018
  # https://doi.org/10.1016/j.scitotenv.2018.04.027
  
  swaney_dataset = read.csv("County_level_N_data/Swaney_Howarth_Hong/Swaney_SI.csv")
  
  # temporally interpolate N data (not yearly)
  interp_N = function(row,vname,years){
    options(warn=-1)
    dat = as.numeric(row[grepl(vname,names(row))])
    names = names(row)[grepl(vname,names(row))]
    year = as.numeric(substr(names,nchar(names)-3,nchar(names)))
    if(sum(is.na(dat))>1){
      out = mean(dat,na.rm=T)
    }else{
      ap = approx(year,dat,years)
      out = mean(ap$y)
      
    }
    options(warn=0)
    return(out)
  }
  
  # get average N fluxes for 2001-2010
  swaney_dataset$N_fert_2001_2010 = apply(swaney_dataset,1,FUN=interp_N,"AGNFERTdivCROPLANDAREA",ref_years)
  swaney_dataset$N_fix_2001_2010 = apply(swaney_dataset,1,FUN=interp_N,"NFIXdivCROPLANDAREA",ref_years)
  swaney_dataset$N_man_2001_2010 = apply(swaney_dataset,1,FUN=interp_N,"NEXCRdivCROPLANDAREA",ref_years)
  swaney_dataset$N_rem_2001_2010 = apply(swaney_dataset,1,FUN=interp_N,"Y_CROPNdivCROPLANDAREA",ref_years)
  
  # use county ID to associate N data with run_pts
  # https://www.census.gov/geographies/mapping-files/time-series/geo/carto-boundary-file.html
  counties = st_read("political/cb_2018_us_county_5m/cb_2018_us_county_5m.shp","cb_2018_us_county_5m")
  fips = extract(vect(counties),vect(st_transform(run_pts,crs(counties))))
  run_pts$FIPS = paste(fips$STATEFP,fips$COUNTYFP,sep="")
  run_pts$FIPS = as.numeric(run_pts$FIPS)
  run_pts$N_man_swaney = swaney_dataset$N_man_2001_2010[match(run_pts$FIPS,swaney_dataset$FIPS)]*1e-3/mass("N")
  run_pts$N_fix_swaney = swaney_dataset$N_fix_2001_2010[match(run_pts$FIPS,swaney_dataset$FIPS)]*1e-3/mass("N")
  run_pts$N_fert_swaney = swaney_dataset$N_fert_2001_2010[match(run_pts$FIPS,swaney_dataset$FIPS)]*1e-3/mass("N")
  run_pts$N_rem_swaney = swaney_dataset$N_rem_2001_2010[match(run_pts$FIPS,swaney_dataset$FIPS)]*1e-3/mass("N")
  
  # zero out n budget where no data exist (a few counties in the west)
  run_pts$N_man_swaney[is.na(run_pts$N_man_swaney)] = 0
  run_pts$N_fix_swaney[is.na(run_pts$N_fix_swaney)] = 0
  run_pts$N_fert_swaney[is.na(run_pts$N_fert_swaney)] = 0
  run_pts$N_rem_swaney[is.na(run_pts$N_rem_swaney)] = 0
  
  # ---------------------------------------------------------------------------------------
  # GFSAD cropland mask
  # https://lpdaac.usgs.gov/products/gfsad1kcmv001/
  # https://doi.org/10.3133/pp1868
  cm = rast("GFSAD/GFSAD1KCM.2010.001.2016348142550.tif")
  run_pts$cl = extract(cm,run_pts,ID=F)$GFSAD1KCM.2010.001.2016348142550 
  run_pts$cl[run_pts$cl%in%c(1:5)] = 1
  run_pts$cl[!run_pts$cl%in%c(1:5)] = 0
  
  # force no cropland where no N budget data exist
  run_pts$cl[run_pts$N_rem==0] = 0
  
  
  
  # ---------------------------------------------------------------------------------------
  # soil properties from NATSGO
  
  # Ref: Soil Survey Staff. Gridded National Soil Survey Geographic (gNATSGO) 
  # Database for the Conterminous United States. United States Department of Agriculture, 
  # Natural Resources Conservation Service. Available online at https://nrcs.app.box.com/v/soils. 
  # December 19, 2023 (FY2024 official release).
  
  if(!"mu.csv"%in%list.files()){
  
    # summarize natsgo data
    hor = st_read("NATSGO/gNATSGO_CONUS.gdb","chorizon")
    
    # depth weighted average
    
    # depth for summarizing
    sumd1 = 100
    
    # horizon thickness
    hor$TH = hor$hzdepb_r - hor$hzdept_r
    
    # truncated lower depth (if top depth < sumd1 and bottom depth > sumd1) or set to 0
    hor$LD1 = ifelse(hor$hzdepb_r < sumd1,hor$hzdepb_r,sumd1)*(hor$hzdept_r < sumd1) 
    
    # upper depth set to zero where > sumd1 
    hor$UD1 = hor$hzdept_r*(hor$hzdept_r < sumd1) 
    
    # truncated thickness (equals 0 if horizon is below sumd1, truncated if intersects sumd1)
    hor$TH1 = hor$LD1 - hor$UD1
    
    # mass of CaCO3 in each horizon included in summary
    hor$CaCO3_wt = (hor$caco3_r/100)*1000*hor$dbovendry_r*hor$TH1/100 # kg CaCO3 equivalents per m2
    
    # CEC corrected for organic matter 
    hor$CECc = hor$cec7_r - 200*(hor$om_r/100)
    hor$CECc[hor$CECc < 0.01] = 0.01
    
    # weighted variables for averaging
    hor$CEC_wt = hor$cec7_r*hor$TH1 
    hor$CECc_wt = hor$CECc*hor$TH1 
    hor$sand_wt = hor$sandtotal_r*hor$TH1 
    hor$silt_wt = hor$silttotal_r*hor$TH1 
    hor$pH_wt = hor$ph1to1h2o_r*hor$TH1
    hor$BD_wt = hor$dbovendry_r*hor$TH1 
    
    # thickness for normalization (varies due to NA values)
    hor$TH1_CEC_wt = as.numeric(!is.na(hor$cec7_r))*hor$TH1
    hor$TH1_CECc_wt = as.numeric(!is.na(hor$CECc))*hor$TH1 
    hor$TH1_sand_wt = as.numeric(!is.na(hor$sandtotal_r))*hor$TH1 
    hor$TH1_silt_wt = as.numeric(!is.na(hor$silttotal_r))*hor$TH1 
    hor$TH1_pH_wt = as.numeric(!is.na(hor$ph1to1h2o_r))*hor$TH1 
    hor$TH1_BD_wt = as.numeric(!is.na(hor$dbovendry_r))*hor$TH1
    
    # include thickness parameters
    hor$TH1_wt = hor$TH1
    hor$TH_wt = hor$TH
    
    # sum by "pedon" (component)
    ped = aggregate(hor[,grepl("_wt",colnames(hor))],list(cokey=hor$cokey),sum,na.rm=T)
    
    # exclude components with horizon overlap (only 1)
    ped=ped[ped$TH1_wt<=100,]
    
    # normalize variables to get depth weighted averages
    ped$CEC = ped$CEC_wt/ped$TH1_CEC_wt
    ped$CECc = ped$CECc_wt/ped$TH1_CECc_wt
    ped$sand = ped$sand_wt/ped$TH1_sand_wt
    ped$silt = ped$silt_wt/ped$TH1_silt_wt
    ped$pH = ped$pH_wt/ped$TH1_pH_wt
    ped$BD = ped$BD_wt/ped$TH1_BD_wt
    
    # read components table and merge w/ depth weighted averages
    co = st_read("NATSGO/gNATSGO_CONUS.gdb","component")
    
    # loop for summarizing dominant soil order and drainage class
    mukeys = unique(co$mukey)
    soilorder = rep(NA,length(mukeys))
    drainage = rep(NA,length(mukeys))
    
    for(i in 1:length(mukeys)){
      block = co[co$mukey==mukeys[i],]
      cat("\rsumarizing NATSGO: ",round(100*i/length(mukeys),2),"% complete\n")
      # take the dominant component of those components that have data (e.g., exclude beaches, outcrops)
      block = block[!is.na(block$taxorder)& !is.na(block$drainagecl)& !is.na(block$comppct_r),]
      if(nrow(block>0)){
        mu_order = block$taxorder
        mu_drain = block$drainagecl
        copct = block$comppct_r
        soilorder[i] = mu_order[which.max(copct)]
        drainage[i] = mu_drain[which.max(copct)]
  
      }
    }
    
    # make a merged component / pedon table
    co = merge(co[,c("mukey","cokey","comppct_r","compkind")],ped,"cokey",all=F)
    co = co[!is.na(co$comppct_r),]
    
    # weight all variables by component percentage
    co$CaCO3_wt = co$CaCO3_wt*co$comppct_r/100
    co$CEC_wt = co$CEC*co$comppct_r/100
    co$CECc_wt = co$CECc*co$comppct_r/100
    co$sand_wt = co$sand*co$comppct_r/100
    co$silt_wt = co$silt*co$comppct_r/100
    co$pH_wt = co$pH*co$comppct_r/100
    co$BD_wt = co$BD*co$comppct_r/100
    co$TH1_wt = co$TH1_wt*co$comppct_r/100
    
    # get percentages for normalization (accommodates NA values)
    co$cosum_CaCO3_wt = as.numeric(!is.na(co$CaCO3_wt))*co$comppct_r/100 
    co$cosum_CEC_wt = as.numeric(!is.na(co$CEC))*co$comppct_r/100 
    co$cosum_CECc_wt = as.numeric(!is.na(co$CECc))*co$comppct_r/100 
    co$cosum_sand_wt = as.numeric(!is.na(co$sand))*co$comppct_r/100 
    co$cosum_silt_wt = as.numeric(!is.na(co$silt))*co$comppct_r/100 
    co$cosum_pH_wt = as.numeric(!is.na(co$pH))*co$comppct_r/100 
    co$cosum_BD_wt = as.numeric(!is.na(co$BD_wt))*co$comppct_r/100 
    co$cosum_TH1_wt = as.numeric(!is.na(co$TH1_wt))*co$comppct_r/100 
    
    # aggregate to map unit
    mu = aggregate(co[,grepl("_wt",colnames(co))],list(mukey=co$mukey),sum,na.rm=T)
    
    # attach categorical variables (order and DC)
    mu$taxorder = soilorder[match(mu$mukey,mukeys)]
    mu$drainagecl = drainage[match(mu$mukey,mukeys)]
    
    # normalize to compute depth weighted averages
    mu$Cc_natsgo = mu$CaCO3_wt/mu$cosum_CaCO3_wt
    mu$CEC_natsgo = mu$CEC_wt/mu$cosum_CEC_wt
    mu$CECc_natsgo = mu$CECc_wt/mu$cosum_CECc_wt
    mu$sand_natsgo = mu$sand_wt/mu$cosum_sand_wt
    mu$silt_natsgo = mu$silt_wt/mu$cosum_silt_wt
    mu$pH_natsgo = mu$pH_wt/mu$cosum_pH_wt
    mu$BD_natsgo = mu$BD_wt/mu$cosum_BD_wt
    mu$TH_natsgo = mu$TH1_wt/mu$cosum_TH1_wt
    write.csv(mu,"mu.csv",row.names=F)
  }else{
    mu = read.csv("mu.csv")
  }
  
  # read map unit raster
  muid = rast("NATSGO/FY2024_gNATSGO_mukey_grid/FY2024_gNATSGO_mukey_grid.tif")
  
  # attach natsgo data
  run_pts$mukey = extract(muid,run_pts,ID=F)[,1]
  run_pts = merge(run_pts,mu[,!grepl("_wt",colnames(mu))],"mukey",all.x=T)
  
  run_pts$CEC_natsgo[is.na(run_pts$CEC_natsgo)] =  2
  run_pts$CECc_natsgo[is.na(run_pts$CECc_natsgo)] =  run_pts$CEC_natsgo[is.na(run_pts$CECc_natsgo)]
  
  # USDA soil order (response variable)
  run_pts$mollisol = as.numeric(run_pts$taxorder == "Mollisols")
  
  # drainage class
  DC_rescore = data.frame(code1=c("Excessively drained",
                                  "Somewhat excessively drained",
                                  "Well drained",
                                  "Moderately well drained", 
                                  "Somewhat poorly drained",
                                  "Poorly drained",
                                  "Very poorly drained "),
                          code2=c(1,2,3,4,5,6,7))
  run_pts$DC = DC_rescore$code2[match(run_pts$drainagecl,DC_rescore$code1)]
  
  gapfill = function(variable,run_pts,neighborhood_size){
    form = formula(eval(expr=parse(text=paste(variable,"~1",sep=""))))
    loc =  run_pts[!is.na(eval(expr=parse(text=paste("run_pts$",variable,sep="")))),]
    new =  run_pts[is.na(eval(expr=parse(text=paste("run_pts$",variable,sep="")))),]
    var_idw = idw(formula = form,locations=loc,
                    newdata=new,maxdist=neighborhood_size,idp = 2)
    run_pts[is.na(eval(expr=parse(text=paste("run_pts$",variable,sep="")))),variable] = var_idw$var1.pred
    return(run_pts)
  }
  
  if(yes_gapfill){
    run_pts = gapfill("TH_natsgo",run_pts,neighborhood_size)
    run_pts = gapfill("sand_natsgo",run_pts,neighborhood_size)
    run_pts = gapfill("silt_natsgo",run_pts,neighborhood_size)
    run_pts = gapfill("BD_natsgo",run_pts,neighborhood_size)
    run_pts = gapfill("Cc_natsgo",run_pts,neighborhood_size)
    run_pts = gapfill("pH_natsgo",run_pts,neighborhood_size)
    run_pts = gapfill("mollisol",run_pts,neighborhood_size)
    run_pts = gapfill("DC",run_pts,neighborhood_size)
    run_pts = gapfill("SM_GLEAM",run_pts,neighborhood_size)
    run_pts = gapfill("MOD17",run_pts,neighborhood_size)
  }
  # ---------------------------------------------------------------------------------------
  # save result
  
  run_pts$mollisol = run_pts$mollisol > 0.5
  run_pts$DC = round(run_pts$DC)
  run_pts$taxorder[is.na(run_pts$taxorder)] = "N/A"
  run_pts$drainagecl[is.na(run_pts$drainagecl)] = -999
  
  run_pts$TH_natsgo[run_pts$TH_natsgo<30] = 30
  run_pts = run_pts[!apply(is.na(run_pts[,(init_size+1):ncol(run_pts)]),1,any),]
  return(run_pts)
  
  setwd(script_dir)
  
}


