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
# This script provides an example of compiling ACM-GPP-ET,
# running a single site simulation and storing output.
# Smallman & Williams (2019) https://doi.org/10.5194/gmd-12-2227-2019.
#
#########################################################################################

# Set to the working directory for your analysis, 
# NOTE 1: this script assumes that within this directory contains a "src" directory containing the ACM-GPP-ET model
# NOTE 2: this script assumes that within this directory contains a "input" directory containing the *csv file inputs
setwd("/home/lsmallma/WORK/GREENHOUSE/models/ACM_GPP_ET_v2/ACM_GPP_ET/") ; wkdir = getwd()

###
## Load R functions

source("./src/R_functions.r")

###
## Create needed ACM_GPP_ET shared object

# compile fortran code into a shared object which R can load as a function
system("gfortran ./src/ACM_GPP_ET_MOD.f90 ./src/brent_zero.f90 ./src/ACM_GPP_ET.f90 ./src/ACM_GPP_ET_R_interface.f90 -o ./src/acm_gpp_et.so -fPIC -shared")
system("mv ./src/acm_gpp_et.so .")

###
## Check how many site files we have to work with

# search for files in our assumed inputs directory
files_to_do = list.files("./inputs", full.names=TRUE)
# filter for those which are *csv
files_to_do = files_to_do[grepl("csv",files_to_do)]
# filter for those which have correct prefix "ACM_GPP_ET_"
files_to_do = files_to_do[grepl("ACM_GPP_ET_",files_to_do)]
# read in the first file to extract some useful timing information
drivers = read.csv(files_to_do[1],header=TRUE, skip=1)
# how many time steps in the analysis?
# NOTE: this script assumes that for any given analysis each site simulates the same time period
nos_steps = dim(drivers)[1]
# How many years are covered?
nos_years = 4
# Number of iterations, this should be connected to the number of proposed parameter sets to be fed in.
nos_iter = 1

###
## Create output object for later filling

states_all = create_output_list(length(files_to_do),nos_steps,nos_years,nos_iter)

# begin looping through each of the files
for (n in seq(1, length(files_to_do))) {

    # read first line from the input file to get the location information
    lat = readLines(files_to_do[n], n = 1) # this comes as a text vector
    # split based on presence of "," and take the second component (should be the number)
    # and convert into a number...Latitude (degrees)
    lat = as.numeric(unlist(strsplit(lat,","))[2])
  
    # read in the current sites driver file
    drivers = read.csv(files_to_do[n], header=TRUE, skip=1)
    
    # keep the user up to date on the progress
    if (n%%100 == 0) { print(paste("...beginning site:",n," of ",length(files_to_do), sep="")) }

    # define the met drivers array and load information from the input file
    met = array(-9999,dim=c(length(drivers$min_T_oC),12))

    ###
    ## Extract meteorological drivers
    
    met[,1] = 1:length(drivers$min_T_oC)  # day of analysis
    met[,2] = drivers$min_T_oC            # min temperature (oC)
    met[,3] = drivers$max_T_oC            # max temperature (oC)
    met[,4] = drivers$swrad_MJ_day        # SW Radiation (MJ.m-2.day-1)
    if (length(which(names(drivers) == "co2")) > 0) {
        # if local CO2 data available use it...
        met[,5] = drivers$co2  # CO2 ppm
    } else {
        # ...if not assume global mean
        met[,5] = 400          # CO2 ppm
    } # CO2 present?
    met[,6] = drivers$doy      # day of year
    met[,7] = 0.25*drivers$rainfall_mmday / (24*60*60)  # rainfall (kg.m-2.day-1 -> kg.m-2.s-1)
    if (length(which(names(drivers) == "avg_T_oC")) > 0) {
        # if local average temperature data available use it...
        met[,8] = drivers$avg_T_oC # avg temperature (oC)
    } else {
        # ...if not assume average of max / min
        met[,8] = 0.5*(drivers$max_T_oC+drivers$min_T_oC) # avg temperature (oC)
    } # avg_T_oC present?
    if (length(which(names(drivers) == "wind_ms")) > 0) {
        # if local average temperature data available use it...
        met[,9] = drivers$wind_ms # avg wind speed (m.s-1)
    } else {
        # ...if not assume global mean wind speed (CRU 1960-1990; New et al., 2001)
        met[,9] = 3.2 # avg wind speed (m.s-1)
    } # wind_ms present?
    met[,10] = drivers$VPD_kPa*1000 # avg VPD (kPa)

    ###
    ## Extract biophysical drivers
    
    met[,11] = 3 # pmax(1,drivers$lai) # LAI (m2/m2)
    if (length(which(names(drivers) == "roots")) > 0) {
        # if local average temperature data available use it...
        met[,12] = drivers$root # root C stocks (gC/m2)
    } else {
        # ...if not then assume 1:1 fine root to foliar mass. 
        # NOTE: 80 gC/m2 is global mean leaf carbon per unit leaf area
        met[,12] = 80#pmax(80,drivers$lai*80) # root C stocks
    }

    # Some biogeochemical / biogeophysical parameters
    parameters = array(NA, dim=c(nopars,nos_iter))
    parameters[1,] = 1.89  # foliar N (gN.m-2)
    parameters[2,] = -9999 # min leaf water potential (MPa)
    parameters[3,] = 100   # root biomass needed to reach 50 % depth
    parameters[4,] = 0.5   # max root depth (m)
    parameters[5,] = 9     # canopy height (m)

    # Load soil textural information
    # c(top_sand,bottom_sand,top_clay,bottom_clay) # provide as %
    soil_info = c(40,40,15,15)

    # If the model has not been loaded into R memory do so now!
    if (is.loaded("racmgppet") == FALSE) { dyn.load("./acm_gpp_et.so") }
    # call the loaded ACM-GPP-ET model, written in Fortran
    # NOTE: arguments using this interface must have accurately defined dimensions, precision and contain no NaN or Inf values
    tmp=.Fortran( "racmgppet",output_dim=as.integer(output_dim)
                             ,met=as.double(t(met))
                             ,pars=as.double(parameters)
                             ,out_var1=as.double(array(0,dim=c(nos_iter,(dim(met)[1]),output_dim)))
                             ,out_var2=as.double(array(0,dim=c(nos_iter,output_dim)))
                             ,out_var3=as.double(array(0,dim=c(nos_iter,nos_years,output_dim)))                                   
                             ,lat=as.double(lat)
                             ,nopars=as.integer(nopars),nomet=as.integer(dim(met)[2])
                             ,nofluxes=as.integer(nofluxes),nopools=as.integer(nopools)
                             ,nodiags=as.integer(nodiags),nodays=as.integer(dim(met)[1])
                             ,nos_years=as.integer(nos_years)
                             ,deltat=as.double(array(0,dim=c(as.integer(dim(met)[1])))),nos_iter=as.integer(nos_iter)
                             ,soil_frac_clay_in=as.double(c(soil_info[3],soil_info[4],soil_info[4]))
                             ,soil_frac_sand_in=as.double(c(soil_info[1],soil_info[2],soil_info[2])))
                                                 
    # Extract build output arrays
    output = tmp$out_var1        ; output = array(output, dim=c(nos_iter,(dim(met)[1]),output_dim))
    output_mean = tmp$out_var2   ; output_mean = array(output_mean, dim=c(nos_iter,output_dim))
    output_annual = tmp$out_var3 ; output_annual = array(output_annual, dim=c(nos_iter,nos_years,output_dim))          
    # Unload the current dalec shared object
    dyn.unload(paste("./acm_gpp_et.so", sep=""))
    rm(tmp) ; gc()

    # assign outputs to out final grids
    states_all = load_output_list(n,states_all,output,output_mean,output_annual)

} # loop through files_to_do

###
## Save output to .RData binary file format for later analysis

# Now save the file
save(states_all, file="./outputs/ACM_GPP_ET_test_output.RData")

###
## Generate simple plots for the first two sites

par(mfrow=c(5,5), mar = c(4,4,3,1), omi=c(0.1,0.1,0.1,0.1))
plot(states_all$lai_m2m2[1,1,]~seq(1,length(drivers$doy)), ylab="LAI", xlab="Day of simulation")
plot(states_all$roots_gCm2[1,1,]~seq(1,length(drivers$doy)), ylab="Fine root C", xlab="Day of simulation")
plot(states_all$RootDepth_m[1,1,]~seq(1,length(drivers$doy)), ylab="Rooting Depth (m)", xlab="Day of simulation")
plot(states_all$SurfWater_kgH2Om2[1,1,]~seq(1,length(drivers$doy)), ylab="Top soil water (mm)", xlab="Day of simulation")
plot(states_all$MidWater_kgH2Om2[1,1,]~seq(1,length(drivers$doy)), ylab="Mid soil water (mm)", xlab="Day of simulation")
plot(states_all$DeepWater_kgH2Om2[1,1,]~seq(1,length(drivers$doy)), ylab="Deep soil water (mm)", xlab="Day of simulation")
plot(states_all$SurfWater_m3m3[1,1,]~seq(1,length(drivers$doy)), ylab="Top soil water (m3m3)", xlab="Day of simulation")
plot(states_all$MidWater_m3m3[1,1,]~seq(1,length(drivers$doy)), ylab="Mid soil water (m3m3)", xlab="Day of simulation")
plot(states_all$gpp_gCm2day[1,1,]~seq(1,length(drivers$doy)), ylab="GPP", xlab="Day of simulation")
plot(states_all$ET_kgH2Om2day[1,1,]~seq(1,length(drivers$doy)), ylab="Evapotranspiration", xlab="Day of simulation")
plot(states_all$Etrans_kgH2Om2day[1,1,]~seq(1,length(drivers$doy)), ylab="Transpiration", xlab="Day of simulation")
plot(states_all$Esoil_kgH2Om2day[1,1,]~seq(1,length(drivers$doy)), ylab="Soil evaporation", xlab="Day of simulation")
plot(states_all$SurfSWP_MPa[1,1,]~seq(1,length(drivers$doy)), ylab="Surf Soil Water Potential (MPa)", xlab="Day of simulation")
plot(states_all$MidSWP_MPa[1,1,]~seq(1,length(drivers$doy)), ylab="Mid Soil Water Potential (MPa)", xlab="Day of simulation")
plot(states_all$DeepSWP_MPa[1,1,]~seq(1,length(drivers$doy)), ylab="Deep Soil Water Potential (MPa)", xlab="Day of simulation")
plot(states_all$wSWP_MPa[1,1,]~seq(1,length(drivers$doy)), ylab="Uptake Weighted Soil Water Potential (MPa)", xlab="Day of simulation")
plot(states_all$rSWP_MPa[1,1,]~seq(1,length(drivers$doy)), ylab="Root Weighted Soil Water Potential (MPa)", xlab="Day of simulation")
plot(states_all$canopy_water_supply_mmolH2Om2s[1,1,]~seq(1,length(drivers$doy)), ylab="Water supply to canopy (mmolH2Om2s)", xlab="Day of simulation")
plot(as.vector(states_all$canopy_water_supply_mmolH2Om2s[1,1,]/states_all$lai_m2m2[1,1,])~seq(1,length(drivers$doy)), ylab="Water supply to canopy per leaf area (mmolH2Om2s/m2m2)", xlab="Day of simulation")
plot(states_all$gs_demand_supply_ratio[1,1,]~seq(1,length(drivers$doy)), ylab="gs demand:supply (mmolH2Om2s)", xlab="Day of simulation")
plot(states_all$CiCa[1,1,]~seq(1,length(drivers$doy)), ylab="Ci:Ca", xlab="Day of simulation")
plot(states_all$Etrans_1st_root_layer_uptake_fraction[1,1,]~seq(1,length(drivers$doy)), ylab="Evapotranspiration fraction from 1st layer", xlab="Day of simulation")
plot(states_all$Etrans_2nd_root_layer_uptake_fraction[1,1,]~seq(1,length(drivers$doy)), ylab="Evapotranspiration fraction from 2nd layer", xlab="Day of simulation")
plot(states_all$LWP_MPa[1,1,]~seq(1,length(drivers$doy)), ylab="Leaf Water Potential (MPa)", xlab="Day of simulation")
plot(states_all$Rtot_MPasm2mmol[1,1,]~seq(1,length(drivers$doy)), ylab="Hydraulic resistance (MPa/s/m2/mmolH2O)", xlab="Day of simulation")


