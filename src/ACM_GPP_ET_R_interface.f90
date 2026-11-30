!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! The Aggregated Canopy Model for Gross Primary Production and EvapoTranspiration (ACM-GPP-ET)
! ACM-GPP-ET is simulation software for estimating photosynthetic activity and water cycling
! of vegetated terrestrialecosystems. ACM-GPP-ET here is in its 'stand-alone' version but is
! also available an an integrated component of the DALEC suite of terrestrial ecosystem models.
! Copyright (C) 2026  University of Edinburgh,
!                     Mathew Williams (mat.williams@ed.ac.uk), 
!                     T. Luke Smallman (t.l.smallman@ed.ac.uk)
! UoE = University of Edinburgh

! This program is free software: you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.

! This program is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.

! You should have received a copy of the GNU General Public License
! along with this program.  If not, see <https://www.gnu.org/licenses/>.

!!!!!!!!!!! File specific description !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
! This file contain the fortran code needed to interface between the simulation model 
! and the controlling R environment.
! Smallman & Williams (2019) https://doi.org/10.5194/gmd-12-2227-2019.
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

subroutine racmgppet(output_dim,met,pars &
                    ,out_var1,out_var2,out_var3 &
                    ,lat,nopars,nomet &
                    ,nofluxes,nopools,nodiags,nodays,nos_years,deltat &
                    ,nos_iter,soil_frac_clay_in,soil_frac_sand_in)

  use CARBON_MODEL_MOD, only: CARBON_MODEL, initialize_mv
  use carbon_model_memory

  ! subroutine specificially deals with the calling of the fortran code model by
  ! R

  implicit none
  ! declare input variables
  integer, intent(in) :: nopars         & ! number of parameters in vector
                        ,output_dim     & !
                        ,nos_iter       & !
                        ,nomet          & ! number of meteorological fields
                        ,nofluxes       & ! number of model fluxes
                        ,nopools        & ! number of model pools
                        ,nodiags        & ! number of model diagnositics
                        ,nodays         & ! number of time steps in simulation
                        ,nos_years        ! number of years in simulation

  double precision, intent(inout) :: deltat(nodays) ! time step in decimal days
  double precision, intent(in), dimension(nomet,nodays) :: met ! met drivers, note reverse of needed
  double precision, intent(in), dimension(nos_soil_layers) :: soil_frac_clay_in, & ! clay in soil (%)
                                                              soil_frac_sand_in    ! sand in soil (%)
  double precision, intent(in), dimension(nopars,nos_iter) :: pars ! number of parameters
  double precision, intent(in) :: lat ! site latitude (degrees)

  ! output declaration
  double precision, intent(out), dimension(nos_iter,nodays,output_dim) :: out_var1    ! Variables at model time step
  double precision, intent(out), dimension(nos_iter,output_dim) :: out_var2           ! Long term mean of out_var1
  double precision, intent(out), dimension(nos_iter,nos_years,output_dim) :: out_var3 ! Mean annual of out_var1

  ! local variables
  ! vector of ecosystem pools
  integer :: a, e, i, s, v, steps_per_year!, nos_years
  double precision :: nodays_1, steps_per_yr_1 ! precomputed reciprocals for averaging
  integer, dimension(nodays) :: pool_hak
  ! array of ecosystem pools
  double precision, dimension((nodays+1),nopools) :: POOLS
  ! array of ecosystem fluxes
  double precision, dimension(nodays,nofluxes) :: FLUXES
  ! array of ecosystem diagnositcs
  double precision, dimension(nodays,nodiags) :: DIAGS
  double precision, dimension(nodays) :: tmp
  type(model_working_variables) :: mv

  ! zero initial conditions
  POOLS = 0d0 ; FLUXES = 0d0 ; DIAGS = 0d0
  out_var1 = 0d0 ; out_var2 = 0d0 ; out_var3 = 0d0 

  ! generate deltat step from input data
  deltat(1) = met(1,1)
  do i = 2, nodays
     deltat(i) = met(1,i)-met(1,(i-1))
  end do
  ! number of time steps per year
  steps_per_year = nint(dble(nodays)/dble(nos_years))
  ! precompute reciprocals to replace repeated divisions in averaging loops
  nodays_1       = 1d0 / dble(nodays)
  steps_per_yr_1 = 1d0 / dble(steps_per_year)

  ! Initialise any shared memory objects for thread-safe activity
  call initialize_mv(mV, nodays, nomet, nopars, deltat, soil_frac_sand_in, soil_frac_clay_in, met, lat)

  ! begin iterations
  do i = 1, nos_iter

     ! call the models
     call CARBON_MODEL(1,nodays,met,pars(1:nopars,i),deltat,nodays &
                      ,lat,FLUXES,POOLS,DIAGS &
                      ,nopars,nomet,nopools,nofluxes,nodiags, mV)

!if (i == 1) then
!    open(unit=666,file="/home/lsmallma/out.csv", &
!         status='replace',action='readwrite' )
!write(666,*)"deltat",deltat
!    write(666,*),"GSI",FLUXES(:,14)(1:365)
!    close(666)
!endif

     !
     ! Allocate the output the our 'output' variable
     !

     ! now allocate the output the our 'output' variable
     out_var1(i,1:nodays,1)  = met(11,1:nodays)    ! LAI (m2/m2)
     out_var1(i,1:nodays,2)  = met(12,1:nodays)    ! Fine root (gC/m2)
     out_var1(i,1:nodays,3)  = POOLS(1:nodays,1)   ! water in surface soil layer (0-30cm, mm)
     out_var1(i,1:nodays,4)  = POOLS(1:nodays,2)   ! water in second soil layer (30-rooting depth, mm)
     out_var1(i,1:nodays,5)  = POOLS(1:nodays,3)   ! water in third soil layer (rooting depth - max rooting depth, mm)
     out_var1(i,1:nodays,6)  = FLUXES(1:nodays,1)  ! GPP (gC.m-2.day-1) 
     out_var1(i,1:nodays,7)  = FLUXES(1:nodays,2)  ! Evapotranspiration (kgH2O/m2/day)
     out_var1(i,1:nodays,8)  = FLUXES(1:nodays,3)  ! transpiration (kgH2O/m2/day)
     out_var1(i,1:nodays,9)  = FLUXES(1:nodays,4)  ! soil evaporation (kgH2O/m2/day)
     out_var1(i,1:nodays,10) = FLUXES(1:nodays,5)  ! wetcanopy evaporation (kgH2O/m2/day)
     out_var1(i,1:nodays,11) = FLUXES(1:nodays,6)  ! surface runoff (kgH2O/m2/day)
     out_var1(i,1:nodays,12) = FLUXES(1:nodays,7)  ! drainage from bottom of soil column (kgH2O/m2/day)
     out_var1(i,1:nodays,13) = FLUXES(1:nodays,8)  ! drainage from surface to 2nd soil layer (kgH2O/m2/day)
     out_var1(i,1:nodays,14) = FLUXES(1:nodays,9)  ! infiltration into top soil layer (kgH2O/m2/day)
     out_var1(i,1:nodays,15) = FLUXES(1:nodays,10) ! infiltration into middle soil layer (kgH2O/m2/day)
     out_var1(i,1:nodays,16) = FLUXES(1:nodays,11) ! infiltration into bottom soil layer (kgH2O/m2/day)
     out_var1(i,1:nodays,17) = FLUXES(1:nodays,12) ! fraction of transpiration from 1st rooting layer (0-1)
     out_var1(i,1:nodays,18) = FLUXES(1:nodays,13) ! fraction of transpiration from 2nd rooting layer (0-1)
     out_var1(i,1:nodays,19) = DIAGS(1:nodays,1)   ! Snow storage (mm)
     out_var1(i,1:nodays,20) = DIAGS(1:nodays,2)   ! PAR absorbed by canopy (MJ/m2ground/day) 
     out_var1(i,1:nodays,21) = DIAGS(1:nodays,3)   ! CiCa the ratio of leaf internal CO2 conc to ambient
     out_var1(i,1:nodays,22) = DIAGS(1:nodays,4)   ! Canopy level stomatal conductance (mmolH2O/m2ground/s)
     out_var1(i,1:nodays,23) = DIAGS(1:nodays,5)   ! Canopy scale aerodynamic conductance (mmolH2O/m2ground/s)
     out_var1(i,1:nodays,24) = DIAGS(1:nodays,6)   ! Proportion of root water supply used for transpiration 
     out_var1(i,1:nodays,25) = DIAGS(1:nodays,7)   ! Current rooting depth (m) 
     out_var1(i,1:nodays,26) = DIAGS(1:nodays,8)   ! Soil water potential weighted by supply of water (MPa)
     out_var1(i,1:nodays,27) = DIAGS(1:nodays,9)   ! Soil water potential weighted by root distribution (MPa)
     out_var1(i,1:nodays,28) = DIAGS(1:nodays,10)  ! Effective hydraulic resistance of the soil-plant continuum (MPa.s.m2.mmol-1 H20)
     out_var1(i,1:nodays,29) = DIAGS(1:nodays,11)  ! PAR absorbed by the soil surface (MJ/m2ground/day) 
     out_var1(i,1:nodays,30) = DIAGS(1:nodays,12)  ! Canopy leaf area scaling as a function of light profiles
     out_var1(i,1:nodays,31) = DIAGS(1:nodays,13)  ! Canopy leaf area scaling as a function of wind profiles
     out_var1(i,1:nodays,32) = DIAGS(1:nodays,14)  ! Total hydraulic flow from roots to canopy (mmolH2O.m-2.s-1)
     out_var1(i,1:nodays,33) = DIAGS(1:nodays,15)  ! Daily mean leaf water potential (MPa)
     out_var1(i,1:nodays,34:36) = DIAGS(1:nodays,16:18) ! Volumetric water content of each dynamic soil layer (m3/m3)
     out_var1(i,1:nodays,37:39) = DIAGS(1:nodays,19:21) ! Soil water potential (MPa)

     !
     ! Calculate long-term mean of out_var1
     !
     
     ! Loop across each variable
     do v = 1, output_dim
        ! Calculate mean value
        out_var2(i,v) = sum(out_var1(i,1:nodays,v)) * nodays_1
     end do

     !
     ! Calculate the mean annual of out_var1
     !

     ! Calculate mean annual
     s = 1 ; e = steps_per_year
     do a = 1, nos_years
        e = min(e, nodays)
        do v = 1, output_dim
           out_var3(i,a,v) = sum(out_var1(i,s:e,v)) * steps_per_yr_1
        end do
        ! Iterate counters
        s = s + steps_per_year ; e = s + steps_per_year - 1
     end do


  end do ! nos_iter loop

  ! return back to the subroutine then
  return

end subroutine racmgppet
