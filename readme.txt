Calcium promotes carbon rich grassland soils: the code
These scripts run the geochemical modeling workflow described in the manuscript “Calcium promotes carbon rich grassland soils”
========================================================================
Description
The code performs the following: (1) it depth-averages calibration and validation soil chemical data from the NCSS archives; (2) extracts environmental parameters related to soil mineralogy, soil physical properties, climate, agriculture, vegetation, and atmospheric inputs; (3) calibrates the geochemical model using soil pH and obtains validation statistics for exchangeable ions; (3) runs modern and preindustrial reference scenarios and scenarios with geologic calcium sources disabled; (4) performs regression analyses, spatial bootstrapping, and computes summary  statistics for the scenarios. This is custom code: users are advised to reach out to the author before attempting to reproduce analyses.

In addition to the code, the following model outputs are included at https://doi.org/10.5281/zenodo.20671658:

reference_scenario.csv - modern day model outputs, 10km grid
preindustrial_scenario.csv - preindustrial control model outputs, 10km grid
preindustrial_minus_CW.csv - preindustrial no carbonate weathering, 10km grid
preindustrial_minus_SW.csv - preindustrial no silicate weathering, 10km grid
preindustrial_minus_DE.csv - preindustrial no deposition, 10km grid
preindustrial_minus_W.csv - preindustrial no weathering, 10km grid
column_defs.csv – column name definitions
========================================================================
Getting started
This code depends on a large volume of public data (listed below). These data are available on the servers of various science agencies and on repositories. The user will need to download these data and store them in a common folder “data_dir” before the code will run. Required path names within this folder are listed after each dataset. The user must also create a path in data_dir for model outputs: “data_dir/outputs”.

========================================================================
Required datasets and path names:
GLEAM 3.8a
https://doi.org/10.5194/gmd-10-1903-2017 
paths: “GLEAM/ SMroot_1980-2022_GLEAM_v3.8a_YR.nc”;  “GLEAM/fieldcap.dat”; “GLEAM/wiltpoint.dat”

Global streamflow characteristics dataset
https://www.gloh2o.org/gscd/; https://doi.org/10.1175/JHM-D-14-0155.1
path: "GSCD_v2.0/GSCD_v2.0.nc"

Mean annual soil temperature, 5-15cm
https://doi.org/10.1111/gcb.16060; https://doi.org/10.5281/zenodo.4558732 
path: "Lembrechts_soilT/SBIO1_Annual_Mean_Temperature_5_15cm.tif"

 monthly precipitation record from Prism (1991-2020 normal)
 https://prism.oregonstate.edu/terms/
path: "prism_ppt_us_30s_2020_avg_30y/prism_ppt_us_30s_2020_avg_30y.tif"

ISLSCP potential vegetation
https://doi.org:10.3334/ORNLDAAC/961;   https://daac.ornl.gov/ISLSCP_II/guides/potential_veg_xdeg.html 
path: "potential_veg_xdeg_961/data/potential_veg_hd.asc"

 MOD 17 NPP
http://dx.doi.org/10.1016/j.rse.2004.12.011; https://modis.gsfc.nasa.gov/data/dataprod/mod17.php
paths: "MOD17/modis_grid/modis_sinusoidal_grid_world.shp"; store sin grids in “MOD17”

NASGLP
https://pubs.usgs.gov/of/2014/1082/pdf/ofr2014-1082.pdf; https://pubs.usgs.gov/ds/801/
paths: "NASGLP/Appendix_3a_Ahorizon_18Sept2013.csv"; "NASGLP/Appendix_4a_Chorizon_18Sept2013.csv"

 EPA National Trends Network TDEP
https://nadp.slh.wisc.edu/committees/tdep/;  https://doi.org/10.5194/gmd-142867-2021; https://doi.org/10.1016/j.atmosenv.2014.04.008
path: save total (“tw”) and dry (“dw”) deposition 2001-2010 for Ca, Na, Mg, K, S, N, and Cl in “deposition/El”, where “El” is the element

1850 deposition data from ACCMIP
https://doi.org/10.5194/acp-13-7997-2013; [note: these data had to be requested from the authors]
paths: "deposition/all_fields_062013/ accmip_nhx_acchist_1850.nc"; "deposition/all_fields_062013/ accmip_noy_acchist_1850.nc"; "deposition/all_fields_062013/ accmip_sox_acchist_1850.nc"

N budget from Swaney et al. 2018
https://doi.org/10.1016/j.scitotenv.2018.04.027
path: "County_level_N_data/Swaney_Howarth_Hong/Swaney_SI.csv"

County boundaries
https://www.census.gov/geographies/mapping-files/time-series/geo/carto-boundary-file.html
path: "political/cb_2018_us_county_5m/cb_2018_us_county_5m.shp"

National boundaries
https://www.census.gov/geographies/mapping-files/time-series/geo/carto-boundary-file.html
Path: “"political/cb_2016_us_nation_5m/cb_2016_us_nation_5m.shp"”

GFSAD cropland mask
https://lpdaac.usgs.gov/products/gfsad1kcmv001/
https://doi.org/10.3133/pp1868
path: "GFSAD/GFSAD1KCM.2010.001.2016348142550.tif"

Soil Survey Staff. Gridded National Soil Survey Geographic (gNATSGO)
https://nrcs.app.box.com/v/soils
paths: "NATSGO/gNATSGO_CONUS.gdb"; "NATSGO/FY2024_gNATSGO_mukey_grid/FY2024_gNATSGO_mukey_grid.tif"

Harmonized World Soil Database 2.0
https://www.fao.org/soils-portal/data-hub/soil-maps-and-databases/harmonized-world-soil-database-v20/en/
Path: "HWSD2.0/HWSD2_RASTER/HWSD2.bil"; "HWSD2.0/HWSD2_DB/HWSD2_LAYERS.csv"; "HWSD2.0/HWSD2_DB/HWSD2_SMU.csv"

SPAM crop production
https://doi.org/10.5194/essd-12-3545-2020
path: "dataverse_files/spam2010v2r0_global_prod.geotiff”

USDA Ag Census liming data
https://doi.org/10.3886/ICPSR35206.v4
path: "USDA_AgCensus/DS0041/35206-0041-Data.tsv"

SSURGO map of dominant soil orders
https://soilmap2-1.lawr.ucdavis.edu/soil-properties/ 
path: "ucd_soil_prop/soilorder_int.tif"

NCSS KSSL database
https://ncsslabdatamart.sc.egov.usda.gov/database_download.aspx 
Path: "NCSS/ncss_labdatafgdb/ncss_labdata.gdb"

RaCA
https://www.nrcs.usda.gov/resources/data-and-reports/rapid-carbon-assessment-raca
paths: "RaCA/RaCA_SOC_pedons.csv"; "RaCA/RaCA_general_location.csv"; "RaCA/RaCA_samples.csv"

========================================================================
Description of workflow:

The script “fullworkflow_061126.R” integrates the various analyses. Below is a brief description of each script:

“fullworkflow_061126.R” runs analyses; saves intermediate outputs
“mollisol_contributions_061126.R” calculates Mollisol contribution to agriculture, SOC
“read_NCSS_061126.R” loads NCSS chemical data for calibration / validation
“depthweightavg_061126.R” depth weighted averaging function
“apply_depthwtavg_061126.R” function to depth weight average using apply()
“attach_parameters_061126.R” functions for attaching environmental variables
“SLP_IDW_061126.R” inverse distance weighting function
“get_dep_061126.R” collates deposition data
“calc_parameters_061126.R” functions of calculating derived model parameters
“ss_ions_061126.R” solves model at steady state
“thermodynamics_061126.R” obtains thermodynamic parameters
“reequilibrate_061126.R” converts from field to lab pH
“ions_post_process_061126.R” plots model QC and calculates Ca fluxes
“read_USA_grid_061126.R” generates SOC dataset and 10 km CONUS grid
“get_counterfactuals_061126.R” runs model scenarios
“ions_carbon_analysis_061126.R” performs statistical analyses
“alternate_ions_carbon_analysis_061126.R” performs statistical analyses, corrected CEC
“lime_stats_061126.R” gets summary statistics for Ca cycle perturbations

Be advised: this code takes 2-3 days to run on a Lenovo P15v laptop

========================================================================
Authors:
Eric Slessarev; eric.slessarev@yale.edu

========================================================================
Version history: V1.0
