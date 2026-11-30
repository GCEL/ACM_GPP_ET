#########################################################################################
# The Aggregated Canopy Model for Gross Primary Production and EvapoTranspiration (ACM-GPP-ET)
# ACM-GPP-ET is simulation software for estimating photosynthetic activity and water cycling
# of vegetated terrestrialecosystems. ACM-GPP-ET here is in its 'stand-alone' version but is
# also available an an integrated component of the DALEC suite of terrestrial ecosystem models.
# Copyright (C) 2026  University of Edinburgh,
#                     Mathew Williams (mat.williams@ed.ac.uk), 
#                     T. Luke Smallman (t.l.smallman@ed.ac.uk)
# UoE = University of Edinburgh

# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.

# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.

# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

########### File specific description ###################################################
#
# Three functions to return x,y coordinate from an array which is nearest 
# to a provided lat / long value. Each function makes a differing assumption 
# around the dimensions of the location information
# Smallman & Williams (2019) https://doi.org/10.5194/gmd-12-2227-2019.
#
#########################################################################################

library(compiler)

# Set default parameters for the model dimension
output_dim = 39 ; nofluxes = 13 ; nodiags = 21 ; nopools = 3 ; nopars = 5

# Function to create a list object to hold all outputs
create_output_list<-function(nos_files,nos_steps,nos_years,nos_iter) {

   # Create empty list object for each of the model variables and for the correct dimensions
   states_all=list(# Ecosystem States
                   lai_m2m2 = array(NA, dim=c(nos_files,nos_iter,nos_steps)),
                   mean_lai_m2m2 = array(NA, dim=c(nos_files,nos_iter)),
                   mean_annual_lai_m2m2 = array(NA, dim=c(nos_files,nos_iter,nos_years)),   
                   roots_gCm2 = array(NA, dim=c(nos_files,nos_iter,nos_steps)),
                   mean_roots_gCm2 = array(NA, dim=c(nos_files,nos_iter)),
                   mean_annual_roots_gCm2 = array(NA, dim=c(nos_files,nos_iter,nos_years)),   
                   SurfWater_kgH2Om2 = array(NA, dim=c(nos_files,nos_iter,nos_steps)),
                   mean_SurfWater_kgH2Om2 = array(NA, dim=c(nos_files,nos_iter)),
                   mean_annual_SurfWater_kgH2Om2 = array(NA, dim=c(nos_files,nos_iter,nos_years)),   
                   MidWater_kgH2Om2 = array(NA, dim=c(nos_files,nos_iter,nos_steps)),
                   mean_MidWater_kgH2Om2 = array(NA, dim=c(nos_files,nos_iter)),
                   mean_annual_MidWater_kgH2Om2 = array(NA, dim=c(nos_files,nos_iter,nos_years)),   
                   DeepWater_kgH2Om2 = array(NA, dim=c(nos_files,nos_iter,nos_steps)),
                   mean_DeepWater_kgH2Om2 = array(NA, dim=c(nos_files,nos_iter)),
                   mean_annual_DeepWater_kgH2Om2 = array(NA, dim=c(nos_files,nos_iter,nos_years)),   
                   # Ecosystem fluxes                   
                   gpp_gCm2day = array(NA, dim=c(nos_files,nos_iter,nos_steps)),
                   mean_gpp_gCm2day = array(NA, dim=c(nos_files,nos_iter)),
                   mean_annual_gpp_gCm2day = array(NA, dim=c(nos_files,nos_iter,nos_years)),   
                   ET_kgH2Om2day = array(NA, dim=c(nos_files,nos_iter,nos_steps)),
                   mean_ET_kgH2Om2day = array(NA, dim=c(nos_files,nos_iter)),
                   mean_annual_ET_kgH2Om2day = array(NA, dim=c(nos_files,nos_iter,nos_years)),   
                   Etrans_kgH2Om2day = array(NA, dim=c(nos_files,nos_iter,nos_steps)),
                   mean_Etrans_kgH2Om2day = array(NA, dim=c(nos_files,nos_iter)),
                   mean_annual_Etrans_kgH2Om2day = array(NA, dim=c(nos_files,nos_iter,nos_years)),   
                   Esoil_kgH2Om2day = array(NA, dim=c(nos_files,nos_iter,nos_steps)),
                   mean_Esoil_kgH2Om2day = array(NA, dim=c(nos_files,nos_iter)),
                   mean_annual_Esoil_kgH2Om2day = array(NA, dim=c(nos_files,nos_iter,nos_years)),   
                   Ewetcanopy_kgH2Om2day = array(NA, dim=c(nos_files,nos_iter,nos_steps)),
                   mean_Ewetcanopy_kgH2Om2day = array(NA, dim=c(nos_files,nos_iter)),
                   mean_annual_Ewetcanopy_kgH2Om2day = array(NA, dim=c(nos_files,nos_iter,nos_years)),   
                   runoff_kgH2Om2day = array(NA, dim=c(nos_files,nos_iter,nos_steps)),
                   mean_runoff_kgH2Om2day = array(NA, dim=c(nos_files,nos_iter)),
                   mean_annual_runoff_kgH2Om2day = array(NA, dim=c(nos_files,nos_iter,nos_years)),   
                   underflow_kgH2Om2day = array(NA, dim=c(nos_files,nos_iter,nos_steps)),
                   mean_underflow_kgH2Om2day = array(NA, dim=c(nos_files,nos_iter)),
                   mean_annual_underflow_kgH2Om2day = array(NA, dim=c(nos_files,nos_iter,nos_years)),   
                   # Internal water flows
                   SurfDrainage_kgH2Om2day = array(NA, dim=c(nos_files,nos_iter,nos_steps)),
                   mean_SurfDrainage_kgH2Om2day = array(NA, dim=c(nos_files,nos_iter)),
                   mean_annual_SurfDrainage_kgH2Om2day = array(NA, dim=c(nos_files,nos_iter,nos_years)),   
                   SurfInfiltrated_kgH2Om2day = array(NA, dim=c(nos_files,nos_iter,nos_steps)),
                   mean_SurfInfiltrated_kgH2Om2day = array(NA, dim=c(nos_files,nos_iter)),
                   mean_annual_SurfInfiltrated_kgH2Om2day = array(NA, dim=c(nos_files,nos_iter,nos_years)),   
                   MidInfiltrated_kgH2Om2day = array(NA, dim=c(nos_files,nos_iter,nos_steps)),
                   mean_MidInfiltrated_kgH2Om2day = array(NA, dim=c(nos_files,nos_iter)),
                   mean_annual_MidInfiltrated_kgH2Om2day = array(NA, dim=c(nos_files,nos_iter,nos_years)),   
                   DeepInfiltrated_kgH2Om2day = array(NA, dim=c(nos_files,nos_iter,nos_steps)),
                   mean_DeepInfiltrated_kgH2Om2day = array(NA, dim=c(nos_files,nos_iter)),
                   mean_annual_DeepInfiltrated_kgH2Om2day = array(NA, dim=c(nos_files,nos_iter,nos_years)),   
                   Etrans_1st_root_layer_uptake_fraction = array(NA, dim=c(nos_files,nos_iter,nos_steps)),
                   mean_Etrans_1st_root_layer_uptake_fraction = array(NA, dim=c(nos_files,nos_iter)),
                   mean_annual_Etrans_1st_root_layer_uptake_fraction = array(NA, dim=c(nos_files,nos_iter,nos_years)),   
                   Etrans_2nd_root_layer_uptake_fraction = array(NA, dim=c(nos_files,nos_iter,nos_steps)),
                   mean_Etrans_2nd_root_layer_uptake_fraction = array(NA, dim=c(nos_files,nos_iter)),
                   mean_annual_Etrans_2nd_root_layer_uptake_fraction = array(NA, dim=c(nos_files,nos_iter,nos_years)),   
                   # Diagnostics
                   snow_kgH2Om2 = array(NA, dim=c(nos_files,nos_iter,nos_steps)),
                   mean_snow_kgH2Om2 = array(NA, dim=c(nos_files,nos_iter)),
                   mean_annual_snow_kgH2Om2 = array(NA, dim=c(nos_files,nos_iter,nos_years)),   
                   APARc_MJm2day = array(NA, dim=c(nos_files,nos_iter,nos_steps)),
                   mean_APARc_MJm2day = array(NA, dim=c(nos_files,nos_iter)),
                   mean_annual_APARc_MJm2day = array(NA, dim=c(nos_files,nos_iter,nos_years)),   
                   CiCa = array(NA, dim=c(nos_files,nos_iter,nos_steps)),
                   mean_CiCa = array(NA, dim=c(nos_files,nos_iter)),
                   mean_annual_CiCa = array(NA, dim=c(nos_files,nos_iter,nos_years)),   
                   gs_mmolH2Om2s = array(NA, dim=c(nos_files,nos_iter,nos_steps)),
                   mean_gs_mmolH2Om2s = array(NA, dim=c(nos_files,nos_iter)),
                   mean_annual_gs_mmolH2Om2s = array(NA, dim=c(nos_files,nos_iter,nos_years)),   
                   gb_mmolH2Om2s = array(NA, dim=c(nos_files,nos_iter,nos_steps)),
                   mean_gb_mmolH2Om2s = array(NA, dim=c(nos_files,nos_iter)),
                   mean_annual_gb_mmolH2Om2s = array(NA, dim=c(nos_files,nos_iter,nos_years)),   
                   gs_demand_supply_ratio = array(NA, dim=c(nos_files,nos_iter,nos_steps)),
                   mean_gs_demand_supply_ratio = array(NA, dim=c(nos_files,nos_iter)),
                   mean_annual_gs_demand_supply_ratio = array(NA, dim=c(nos_files,nos_iter,nos_years)),   
                   RootDepth_m = array(NA, dim=c(nos_files,nos_iter,nos_steps)),
                   mean_RootDepth_m = array(NA, dim=c(nos_files,nos_iter)),
                   mean_annual_RootDepth_m = array(NA, dim=c(nos_files,nos_iter,nos_years)),   
                   wSWP_MPa = array(NA, dim=c(nos_files,nos_iter,nos_steps)),
                   mean_wSWP_MPa = array(NA, dim=c(nos_files,nos_iter)),
                   mean_annual_wSWP_MPa = array(NA, dim=c(nos_files,nos_iter,nos_years)),   
                   rSWP_MPa = array(NA, dim=c(nos_files,nos_iter,nos_steps)),
                   mean_rSWP_MPa = array(NA, dim=c(nos_files,nos_iter)),
                   mean_annual_rSWP_MPa = array(NA, dim=c(nos_files,nos_iter,nos_years)),   
                   Rtot_MPasm2mmol = array(NA, dim=c(nos_files,nos_iter,nos_steps)),
                   mean_Rtot_MPasm2mmol = array(NA, dim=c(nos_files,nos_iter)),
                   mean_annual_Rtot_MPasm2mmol = array(NA, dim=c(nos_files,nos_iter,nos_years)),   
                   APARs_MJm2day = array(NA, dim=c(nos_files,nos_iter,nos_steps)),
                   mean_APARs_MJm2day = array(NA, dim=c(nos_files,nos_iter)),
                   mean_annual_APARs_MJm2day = array(NA, dim=c(nos_files,nos_iter,nos_years)),   
                   canopy_area_scaling_light = array(NA, dim=c(nos_files,nos_iter,nos_steps)),
                   mean_canopy_area_scaling_light = array(NA, dim=c(nos_files,nos_iter)),
                   mean_annual_canopy_area_scaling_light = array(NA, dim=c(nos_files,nos_iter,nos_years)),   
                   canopy_area_scaling_wind = array(NA, dim=c(nos_files,nos_iter,nos_steps)),
                   mean_canopy_area_scaling_wind = array(NA, dim=c(nos_files,nos_iter)),
                   mean_annual_canopy_area_scaling_wind = array(NA, dim=c(nos_files,nos_iter,nos_years)),   
                   canopy_water_supply_mmolH2Om2s = array(NA, dim=c(nos_files,nos_iter,nos_steps)),
                   mean_canopy_water_supply_mmolH2Om2s = array(NA, dim=c(nos_files,nos_iter)),
                   mean_annual_canopy_water_supply_mmolH2Om2s = array(NA, dim=c(nos_files,nos_iter,nos_years)),   
                   LWP_MPa = array(NA, dim=c(nos_files,nos_iter,nos_steps)),
                   mean_LWP_MPa = array(NA, dim=c(nos_files,nos_iter)),
                   mean_annual_LWP_MPa = array(NA, dim=c(nos_files,nos_iter,nos_years)),
                   SurfWater_m3m3 = array(NA, dim=c(nos_files,nos_iter,nos_steps)),
                   mean_SurfWater_m3m3 = array(NA, dim=c(nos_files,nos_iter)),
                   mean_annual_SurfWater_m3m3 = array(NA, dim=c(nos_files,nos_iter,nos_years)),   
                   MidWater_m3m3 = array(NA, dim=c(nos_files,nos_iter,nos_steps)),
                   mean_MidWater_m3m3 = array(NA, dim=c(nos_files,nos_iter)),
                   mean_annual_MidWater_m3m3 = array(NA, dim=c(nos_files,nos_iter,nos_years)),   
                   DeepWater_m3m3 = array(NA, dim=c(nos_files,nos_iter,nos_steps)),
                   mean_DeepWater_m3m3 = array(NA, dim=c(nos_files,nos_iter)),
                   mean_annual_DeepWater_m3m3 = array(NA, dim=c(nos_files,nos_iter,nos_years)), 
                   SurfSWP_MPa = array(NA, dim=c(nos_files,nos_iter,nos_steps)),
                   mean_SurfSWP_MPa = array(NA, dim=c(nos_files,nos_iter)),
                   mean_annual_SurfSWP_MPa = array(NA, dim=c(nos_files,nos_iter,nos_years)),   
                   MidSWP_MPa = array(NA, dim=c(nos_files,nos_iter,nos_steps)),
                   mean_MidSWP_MPa = array(NA, dim=c(nos_files,nos_iter)),
                   mean_annual_MidSWP_MPa = array(NA, dim=c(nos_files,nos_iter,nos_years)),   
                   DeepSWP_MPa = array(NA, dim=c(nos_files,nos_iter,nos_steps)),
                   mean_DeepSWP_MPa = array(NA, dim=c(nos_files,nos_iter)),
                   mean_annual_DeepSWP_MPa = array(NA, dim=c(nos_files,nos_iter,nos_years)))

  # Return prepared object
  return(states_all)

} # end function create_output_list

# Function to load simulated outputs into the output object
load_output_list<-function(f,states_all,output,output_mean,output_annual) {

   # Create empty list object for each of the model variables and for the correct dimensions
   # Ecosystem States
   states_all$lai_m2m2[f,,] = output[,,1]
   states_all$mean_lai_m2m2[f,] = output_mean[,1]
   states_all$mean_annual_lai_m2m2[f,,] = output_annual[,,1]
   states_all$roots_gCm2[f,,] = output[,,2]
   states_all$mean_roots_gCm2[f,] = output_mean[,2]
   states_all$mean_annual_roots_gCm2[f,,] = output_annual[,,2]
   states_all$SurfWater_kgH2Om2[f,,] = output[,,3]
   states_all$mean_SurfWater_kgH2Om2[f,] = output_mean[,3]
   states_all$mean_annual_SurfWater_kgH2Om2[f,,] = output_annual[,,3]   
   states_all$MidWater_kgH2Om2[f,,] = output[,,4]
   states_all$mean_MidWater_kgH2Om2[f,] = output_mean[,4]
   states_all$mean_annual_MidWater_kgH2Om2[f,,] = output_annual[,,4]   
   states_all$DeepWater_kgH2Om2[f,,] = output[,,5]
   states_all$mean_DeepWater_kgH2Om2[f,] = output_mean[,5]
   states_all$mean_annual_DeepWater_kgH2Om2[f,,] = output_annual[,,5]   
   # Ecosystem fluxes                   
   states_all$gpp_gCm2day[f,,] = output[,,6]
   states_all$mean_gpp_gCm2day[f,] = output_mean[,6]
   states_all$mean_annual_gpp_gCm2day[f,,] = output_annual[,,6]   
   states_all$ET_kgH2Om2day[f,,] = output[,,7]
   states_all$mean_ET_kgH2Om2day[f,] = output_mean[,7]
   states_all$mean_annual_ET_kgH2Om2day[f,,] = output_annual[,,7]   
   states_all$Etrans_kgH2Om2day[f,,] = output[,,8]
   states_all$mean_Etrans_kgH2Om2day[f,] = output_mean[,8]
   states_all$mean_annual_Etrans_kgH2Om2day[f,,] = output_annual[,,8]   
   states_all$Esoil_kgH2Om2day[f,,] = output[,,9]
   states_all$mean_Esoil_kgH2Om2day[f,] = output_mean[,9]
   states_all$mean_annual_Esoil_kgH2Om2day[f,,] = output_annual[,,9]   
   states_all$Ewetcanopy_kgH2Om2day[f,,] = output[,,10]
   states_all$mean_Ewetcanopy_kgH2Om2day[f,] = output_mean[,10]
   states_all$mean_annual_Ewetcanopy_kgH2Om2day[f,,] = output_annual[,,10]   
   states_all$runoff_kgH2Om2day[f,,] = output[,,11]
   states_all$mean_runoff_kgH2Om2day[f,] = output_mean[,11]
   states_all$mean_annual_runoff_kgH2Om2day[f,,] = output_annual[,,11]   
   states_all$underflow_kgH2Om2day[f,,] = output[,,12]
   states_all$mean_underflow_kgH2Om2day[f,] = output_mean[,12]
   states_all$mean_annual_underflow_kgH2Om2day[f,,] = output_annual[,,12]   
   # Internal water flows
   states_all$SurfDrainage_kgH2Om2day[f,,] = output[,,13]
   states_all$mean_SurfDrainage_kgH2Om2day[f,] = output_mean[,13]
   states_all$mean_annual_SurfDrainage_kgH2Om2day[f,,] = output_annual[,,13]   
   states_all$SurfInfiltrated_kgH2Om2day[f,,] = output[,,1]
   states_all$mean_SurfInfiltrated_kgH2Om2day[f,] = output_mean[,14]
   states_all$mean_annual_SurfInfiltrated_kgH2Om2day[f,,] = output_annual[,,14]   
   states_all$MidInfiltrated_kgH2Om2day[f,,] = output[,,15]
   states_all$mean_MidInfiltrated_kgH2Om2day[f,] = output_mean[,15]
   states_all$mean_annual_MidInfiltrated_kgH2Om2day[f,,] = output_annual[,,15]   
   states_all$DeepInfiltrated_kgH2Om2day[f,,] = output[,,16]
   states_all$mean_DeepInfiltrated_kgH2Om2day[f,] = output_mean[,16]
   states_all$mean_annual_DeepInfiltrated_kgH2Om2day[f,,] = output_annual[,,16]   
   states_all$Etrans_1st_root_layer_uptake_fraction[f,,] = output[,,17]
   states_all$mean_Etrans_1st_root_layer_uptake_fraction[f,] = output_mean[,17]
   states_all$mean_annual_Etrans_1st_root_layer_uptake_fractio[f,,] = output_annual[,,17]   
   states_all$Etrans_2nd_root_layer_uptake_fraction[f,,] = output[,,18]
   states_all$mean_Etrans_2nd_root_layer_uptake_fraction[f,] = output_mean[,18]
   states_all$mean_annual_Etrans_2nd_root_layer_uptake_fraction[f,,] = output_annual[,,18]   
   # Diagnostics
   states_all$snow_kgH2Om2[f,,] = output[,,19]
   states_all$mean_snow_kgH2Om2[f,] = output_mean[,19]
   states_all$mean_annual_snow_kgH2Om2[f,,] = output_annual[,,19]   
   states_all$APARc_MJm2day[f,,] = output[,,20]
   states_all$mean_APARc_MJm2day[f,] = output_mean[,20]
   states_all$mean_annual_APARc_MJm2day[f,,] = output_annual[,,20]   
   states_all$CiCa[f,,] = output[,,21]
   states_all$mean_CiCa[f,] = output_mean[,21]
   states_all$mean_annual_CiCa[f,,] = output_annual[,,21]   
   states_all$gs_mmolH2Om2s[f,,] = output[,,22]
   states_all$mean_gs_mmolH2Om2s[f,] = output_mean[,22]
   states_all$mean_annual_gs_mmolH2Om2s[f,,] = output_annual[,,22]   
   states_all$gb_mmolH2Om2s[f,,] = output[,,23]
   states_all$mean_gb_mmolH2Om2s[f,] = output_mean[,23]
   states_all$mean_annual_gb_mmolH2Om2s[f,,] = output_annual[,,23]   
   states_all$gs_demand_supply_ratio[f,,] = output[,,24]
   states_all$mean_gs_demand_supply_ratio[f,] = output_mean[,24]
   states_all$mean_annual_gs_demand_supply_ratio[f,,] = output_annual[,,24]   
   states_all$RootDepth_m[f,,] = output[,,25]
   states_all$mean_RootDepth_m[f,] = output_mean[,25]
   states_all$mean_annual_RootDepth_m[f,,] = output_annual[,,25]   
   states_all$wSWP_MPa[f,,] = output[,,26]
   states_all$mean_wSWP_MPa[f,] = output_mean[,26]
   states_all$mean_annual_wSWP_MPa[f,,] = output_annual[,,26]   
   states_all$rSWP_MPa[f,,] = output[,,27]
   states_all$mean_rSWP_MPa[f,] = output_mean[,27]
   states_all$mean_annual_rSWP_MPa[f,,] = output_annual[,,27]   
   states_all$Rtot_MPasm2mmol[f,,] = output[,,28]
   states_all$mean_Rtot_MPasm2mmol[f,] = output_mean[,28]
   states_all$mean_annual_Rtot_MPasm2mmol[f,,] = output_annual[,,28]   
   states_all$APARs_MJm2day[f,,] = output[,,29]
   states_all$mean_APARs_MJm2day[f,] = output_mean[,29]
   states_all$mean_annual_APARs_MJm2day[f,,] = output_annual[,,29]   
   states_all$canopy_area_scaling_light[f,,] = output[,,30]
   states_all$mean_canopy_area_scaling_light[f,] = output_mean[,30]
   states_all$mean_annual_canopy_area_scaling_light[f,,] = output_annual[,,30]   
   states_all$canopy_area_scaling_wind[f,,] = output[,,31]
   states_all$mean_canopy_area_scaling_wind[f,] = output_mean[,31]
   states_all$mean_annual_canopy_area_scaling_wind[f,,] = output_annual[,,31]   
   states_all$canopy_water_supply_mmolH2Om2s[f,,] = output[,,32]
   states_all$mean_canopy_water_supply_mmolH2Om2s[f,] = output_mean[,32]
   states_all$mean_annual_canopy_water_supply_mmolH2Om2s[f,,] = output_annual[,,32]   
   states_all$LWP_MPa[f,,] = output[,,33]
   states_all$mean_LWP_MPa[f,] = output_mean[,33]
   states_all$mean_annual_LWP_MPa[f,,] = output_annual[,,33]
   states_all$SurfWater_m3m3[f,,] = output[,,34]
   states_all$mean_SurfWater_m3m3[f,] = output_mean[,34]
   states_all$mean_annual_SurfWater_m3m3[f,,] = output_annual[,,34] 
   states_all$MidWater_m3m3[f,,] = output[,,35]
   states_all$mean_MidWater_m3m3[f,] = output_mean[,35]
   states_all$mean_annual_MidWater_m3m3[f,,] = output_annual[,,35]
   states_all$DeepWater_m3m3[f,,] = output[,,36]
   states_all$mean_DeepWater_m3m3[f,] = output_mean[,36] 
   states_all$mean_annual_DeepWater_m3m3[f,,] = output_annual[,,36]
   states_all$SurfSWP_MPa[f,,] = output[,,37]
   states_all$mean_SurfSWP_MPa[f,] = output_mean[,37]
   states_all$mean_annual_SurfSWP_MPa[f,,] = output_annual[,,37]
   states_all$MidSWP_MPa[f,,] = output[,,38]
   states_all$mean_MidSWP_MPa[f,] = output_mean[,38]
   states_all$mean_annual_MidSWP_MPa[f,,] = output_annual[,,38]
   states_all$DeepSWP_MPa[f,,] = output[,,39] 
   states_all$mean_DeepSWP_MPa[f,] = output_mean[,39] 
   states_all$mean_annual_DeepSWP_MPa[f,,] = output_annual[,,39]

   # Return the updated output object
   return(states_all)

} # end function load_output_list

# Function assumes that the object is a single layer geotiff with a known epsg code
closest2d_tif<-function(tif_in,lat_in,long_in) {

   # tif_in  = any single layer geotif with a known EPSG code, e.g. 4326 (WGS 84) or 27700 (British National Grid)
   # lat_in  = any vector of latitudes (or y) coordinates to be searched for in the tif_in object
   # long_in = any vector of longitude (or x) coordinates to be searched for in the tif_in object

   # Check whether long_in and lat_in are 1D or 2D
   if (length(dim(lat_in)) == 2) { lat_in = as.vector(lat_in)}
   if (length(dim(long_in)) == 2) { long_in = as.vector(long_in)}

   # Convert the lat / long information into points on the same grid / projection as the tif_in    
   pts = vect(cbind(long_in, lat_in), crs=crs(tif_in)) 
   # At this point we could either extract the target value (something which will probably be the case),
   # or store the cell number
   pts = as.vector(extract(tif_in,pts,ID=FALSE,cells=TRUE,xy=FALSE, method="simple")$cell)
   # Convert into the i and j locations
   # This assumes the grid will look upside down
   # if converted into array rather than raster.
   # i.e. the reverse of the i_loc, j_loc
   ij  = rowColFromCell(tif_in,pts)    
   
   # Return i,j / long,lat / Eastings,Northings.
   # These are arrange to be 'correct' for a grid plotted in R
   # which puts the north at the top of the map.
   i_loc = ij[,2] ; j_loc = dim(tif_in)[1] - ij[,1] + 1

   # Return to user
   return(list(n_loc = pts, i_loc = i_loc, j_loc = j_loc))

} # end function closest2d_tif

# Function assumes lat / long information at 1d arrays
closest2d_1 <- function (id,lat,long,lat_in,long_in) {

   # extract needed lat / long
   lat1 = lat_in[id] ; long1 = long_in[id]
   # calculate the distance between two points by Spherical law of the cosine
   # mean radius of earth in km
   R = 6371  # 6378137 m (R source equitorial)
   # convert degrees to radians
   deg_to_rad = 0.01745329 #pi/180
   # check lat long system
   if (length(which(as.vector(long) > 180)) > 0) {stop("Input error closest2d: longitude should be -180 to +180")}

   ## lat long are in single vectors repeating i.e. lat[1:10]=89.9,89.9,89.9... ; long[1:10]=-180,-160,-140....
   # loop through to find the smallest distance
   d_old = 1e6
   # check for locations which exactly coincide, complete calculation and finally remove NaN generated by value "1"
   lat_deg_to_rad=as.vector(lat)*deg_to_rad ; long_deg_to_rad=as.vector(long)*deg_to_rad
   d = sin(lat1*deg_to_rad)*sin(lat_deg_to_rad)+cos(lat1*deg_to_rad)*cos(lat_deg_to_rad)*cos(long_deg_to_rad-(long1*deg_to_rad))
   d = acos(d)*R ; d[is.na(d)] = 0
   output = which(d == min(d, na.rm=TRUE))[1] ; d_old = d[output]
   #if (d_old > 10) {print(paste("id = ",id," Minimum distance found (",round(d_old,digits=1),") is greater than 10 km from actual location"))}
   rm(d_old)

   # clean up
   rm(d,R,lat1,long1) # ; gc() ; gc()
   # return to the user
   return(output)

} # end of function

## Use byte compile
closest2d_1<-cmpfun(closest2d_1)

## Function assumes that lat / long are in 2d arrays which co-vary
closest2d_2 <- function (id,lat,long,lat_in,long_in) {

   # extract needed lat / long
   lat1 = lat_in[id] ; long1 = long_in[id]
   # calculate the distance between two points by Spherical law of the cosine
   # mean radius of earth in km
   R = 6371  # 6378137 m (R source equitorial)
   # convert degrees to radians
   deg_to_rad = 0.01745329 #pi/180
   # check lat long system
   if (length(which(as.vector(long) > 180)) > 0) {stop("Input error closest2d: longitude should be -180 to +180")}

   ## lat and long are in two - dimensional arrays which co-varying
   # loop through to find the smallest distance
   lat_deg_to_rad=as.vector(lat)*deg_to_rad ; long_deg_to_rad=as.vector(long)*deg_to_rad
   d = sin(lat1*deg_to_rad)*sin(lat_deg_to_rad)+cos(lat1*deg_to_rad)*cos(lat_deg_to_rad)*cos(long_deg_to_rad-(long1*deg_to_rad))
   # check for locations which exactly coincide, complete calculation and finally remove NaN generated by value "1"
   d = acos(d)*R ; d[is.na(d)] = 0
   #if (min(d) > 10) {print(paste("id = ",id," Minimum distance found (",round(min(d),digits=1),") is greater than 10 km from actual location"))}
   # Track location of the minimum distance
   d_loc = which(d == min(d))
   # Determine the i dimension location.
   # Ceiling forces rounding up before numerically secure minus 1 to keep things in bound at either end
   i = d_loc - (  (ceiling(d_loc/dim(lat)[1]) - 1) * dim(lat)[1] )
   # Determine the j dimension
   j = ceiling(d_loc / dim(lat)[1])
   # Prepare output and tidy
   output = list(i[1],j[1]) ; rm(i,j)

   # clean up
   rm(d,R,lat1,long1) # ; gc() ; gc()
   # return to the user
   return(output)

} # end of function

## Use byte compile
closest2d_2<-cmpfun(closest2d_2)

# Function assumes that lat / long are in 1 d array but that the vectors co-vary as in a 2d cartesian co-ordinates
closest2d_3 <- function (id,lat,long,lat_in,long_in) {

   # extract needed lat / long
   lat1 = lat_in[id] ; long1 = long_in[id]
   # calculate the distance between two points by Spherical law of the cosine
   # mean radius of earth in km
   R = 6371  # 6378137 m (R source equitorial)
   # convert degrees to radians
   deg_to_rad = 0.01745329 #pi/180
   # check lat long system
   if (length(which(as.vector(long) > 180)) > 0) {stop("Input error closest2d: longitude should be -180 to +180")}

   ## lat and long are in two 1-dimensional vectors but co-varying as in cartesian co-ordinates
   # loop through to find the smallest distance
   d_old=1e6
   for (j in seq(1, length(lat))) {
        # convert all to radians
   	    d = acos(sin(lat1*deg_to_rad)*sin(lat[j]*deg_to_rad)+cos(lat1*deg_to_rad)*cos(lat[j]*deg_to_rad)*cos((long*deg_to_rad)-(long1*deg_to_rad)))*R
        if (is.na(min(d))) {d[is.na(d)] = 0}
      	    if (min(d) < d_old) {
              	possible_i = which(d == min(d))
              	if (length(possible_i) > 1 & possible_i[1] == 1 & possible_i[length(possible_i)] == length(long)) {
              	    possible_i = possible_i[which(long[possible_i] == long1)]
              	}
              	output = list(possible_i[1],j) ; d_old=min(d)
      	    } # min(d) < d_old
   } # j loop
   #if (d_old > 10) {print(paste("id = ",id," Minimum distance found (",round(d_old,digits=1),") is greater than 10 km from actual location"))}
   rm(d_old)

   # clean up
   rm(d,R,lat1,long1) # ; gc() ; gc()
   # return to the user
   return(output)

} # end of function

## Use byte compile
closest2d_3<-cmpfun(closest2d_3)
