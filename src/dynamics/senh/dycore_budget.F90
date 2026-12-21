module dycore_budget
use shr_kind_mod, only: r8=>shr_kind_r8
implicit none

public :: print_budget
real(r8), parameter :: eps      = 1.0E-7_r8
real(r8), parameter :: eps_mass = 1.0E-12_r8

!=========================================================================================
contains
!=========================================================================================

subroutine print_budget(hstwr)

 use spmd_utils,             only: masterproc
 use cam_abortutils,         only: endrun
 use cam_logfile,            only: iulog
 use cam_budget,             only: cam_budget_get_global, thermo_budget_histfile_num, thermo_budget_history
 use cam_thermo,             only: thermo_budget_vars_descriptor, thermo_budget_num_vars, thermo_budget_vars_massv,thermo_budget_vars, &
                                   teidx, seidx, keidx, poidx

  ! arguments
  logical, intent(in) :: hstwr(:)

 ! Local variables
 character(len=*), parameter :: subname = 'dycore_budget:print_budgets:'
 !
 ! physics energy tendencies
 !
 integer  :: idx(4)
 real(r8) :: dEdt_param_physE(4)      ! dE/dt CAM physics using physics E formula (phAP-phBP)
 real(r8) :: dEdt_param_dynE(4)       ! dE/dt CAM physics using dycore E (dyAP-dyBP)

 real(r8) :: dEdt_efix_physE(4)       ! dE/dt energy fixer using physics E formula (phBP-phBF)
 real(r8) :: dEdt_efix_dynE(4)        ! dE/dt energy fixer using dycore E formula (dyBP-dyBF)

 real(r8) :: dEdt_dme_adjust_physE(4) ! dE/dt dry mass adjustment using physics E formula (phAM-phAP)
 real(r8) :: dEdt_dme_adjust_dynE(4)  ! dE/dt dry mass adjustment using dycore E (dyAM-dyAP)

 real(r8) :: dEdt_param_efix_physE(4) ! dE/dt CAM physics + energy fixer using physics E formula (phAP-phBF)
 real(r8) :: dEdt_param_efix_dynE(4)  ! dE/dt CAM physics + energy fixer using dycore E formula (dyAP-dyBF)

 !
 ! mass budgets physics
 !
 real(r8) :: dMdt_efix                 ! mass tendency energy fixer
 real(r8) :: dMdt_parameterizations    ! mass tendency physics paramterizations
 real(r8) :: dMdt_dme_adjust           ! mass tendency dry-mass adjustment
 real(r8) :: dMdt_phys_total           ! mass tendency physics total (energy fixer + parameterizations + dry-mass adjustment)
    !
 real(r8) :: diff                      ! dummy variable
 integer  :: m_cnst, i
 character(LEN=*), parameter :: fmt  = "(a40,a15,a1,F6.2,a1,F6.2,a1,E10.2,a5)"
 character(LEN=15)           :: str(4)
 character(LEN=5)            :: pf     ! pass or fail identifier
 !--------------------------------------------------------------------------------------

 if (masterproc .and. thermo_budget_history .and. hstwr(thermo_budget_histfile_num)) then
   idx(1) = teidx !total energy index
   idx(2) = seidx !enthaly index
   idx(3) = keidx !kinetic energy index
   idx(4) = poidx !surface potential energy index
   str(1) = "(total        )"
   str(2) = "(enthalpy     )"
   str(3) = "(kinetic      )"
   str(4) = "(srf potential)"
   do i=1,4
     !
     ! CAM physics energy tendencies
     !
     call cam_budget_get_global('phAP-phBP',idx(i),dEdt_param_physE(i))
     call cam_budget_get_global('phBP-phBF',idx(i),dEdt_efix_physE(i))
     call cam_budget_get_global('phAM-phAP',idx(i),dEdt_dme_adjust_physE(i))
     call cam_budget_get_global('phAP-phBF',idx(i),dEdt_param_efix_physE(i))
     !
     ! CAM physics energy tendencies using dycore energy formula scaling
     ! temperature tendencies for consistency with CAM physics
     !
     call cam_budget_get_global('dyAP-dyBP',idx(i),dEdt_param_dynE(i))
     call cam_budget_get_global('dyBP-dyBF',idx(i),dEdt_efix_dynE(i))
     call cam_budget_get_global('dyAM-dyAP',idx(i),dEdt_dme_adjust_dynE(i))
     call cam_budget_get_global('dyAP-dyBF',idx(i),dEdt_param_efix_dynE(i))
   end do
   write(iulog,*)" "
   write(iulog,*)"======================================================================"
   write(iulog,*)"Total energy diagnostics introduced in Lauritzen and Williamson (2019)"
   write(iulog,*)"(DOI:10.1029/2018MS001549)"
   write(iulog,*)"======================================================================"
   write(iulog,*)" "
   write(iulog,*)"Globally and vertically integrated total energy (E) diagnostics are"
   write(iulog,*)"computed at various points in the physics and dynamics loops to compute"
   write(iulog,*)"energy tendencies (dE/dt) and check for consistency (e.g., is E of"
   write(iulog,*)"state passed to physics computed using dycore state variables the same"
   write(iulog,*)"E of the state in the beginning of physics computed using the physics"
   write(iulog,*)"representation of the state)"
   write(iulog,*)" "
   write(iulog,*)"Energy stages in physics:"
   write(iulog,*)"-------------------------"
   write(iulog,*)" "
   write(iulog,*)"  xxBF: state passed to parameterizations, before energy fixer"
   write(iulog,*)"  xxBP: after energy fixer, before parameterizations"
   write(iulog,*)"  xxAP: after last phys_update in parameterizations and state "
   write(iulog,*)"        saved for energy fixer"
   write(iulog,*)"  xxAM: after dry mass adjustment"
   write(iulog,*)"  history files saved off here"
   write(iulog,*)" "
   write(iulog,*)"where xx='ph','dy' "
   write(iulog,*)" "
   write(iulog,*)"Suffix ph is CAM physics total energy"
   write(iulog,*)"(eq. 111 in Lauritzen et al. 2022; 10.1029/2022MS003117)"
   write(iulog,*)" "
   write(iulog,*)"Suffix dy is dycore energy computed in CAM physics using"
   write(iulog,*)"CAM physics state variables"
   write(iulog,*)" "
   write(iulog,*)" "
   write(iulog,*)"FYI: all difference (diff) below are absolute normalized differences"
   write(iulog,*)" "
   write(iulog,*)"Consistency check 0:"
   write(iulog,*)"--------------------"
   write(iulog,*)" "
   write(iulog,*)"For energetic consistency we require that dE/dt [W/m^2] from energy "
   write(iulog,*)"fixer and all parameterizations computed using physics E and"
   write(iulog,*)"dycore in physics E are the same! Checking:"
   write(iulog,*)" "
   write(iulog,*)  "                                                        xx=ph   xx=dy  norm. diff."
   write(iulog,*)  "                                                        -----   -----  -----------"
   do i=1,4
     diff = abs_diff(dEdt_efix_physE(i),dEdt_efix_dynE(i),pf=pf)
     write(iulog,fmt)"dE/dt energy fixer          (xxBP-xxBF) ",str(i)," ",dEdt_efix_physE(i), " ", &
                      dEdt_efix_dynE(i)," ",diff,pf
     diff = abs_diff(dEdt_param_physE(i),dEdt_param_dynE(i),pf=pf)
     write(iulog,fmt)"dE/dt all parameterizations (xxAP-xxBP) ",str(i)," ",dEdt_param_physE(i)," ", &
                     dEdt_param_dynE(i)," ",diff,pf
     write(iulog,*) " "
     if (diff>eps) then
       write(iulog,*)"FAIL"
       call endrun(subname//"dE/dt's in physics inconsistent")
     end if
   end do
   write(iulog,*)" "
   write(iulog,*)" "
   write(iulog,*)"dE/dt from dry-mass adjustment will differ if dynamics and physics use"
   write(iulog,*)"different energy definitions! Checking:"
   write(iulog,*)" "
   write(iulog,*)  "                                                        xx=ph   xx=dy  diff"
   write(iulog,*)  "                                                        -----   -----  ----"
   do i=1,4
     diff = dEdt_dme_adjust_physE(i)-dEdt_dme_adjust_dynE(i)
     write(iulog,fmt)"dE/dt dry mass adjustment   (xxAM-xxAP) ",str(i)," ",dEdt_dme_adjust_physE(i)," ", &
                     dEdt_dme_adjust_dynE(i)," ",diff
   end do
   write(iulog,*)" "
   write(iulog,*)" "
   !
   ! Not reported for SE-NH, as HOMME records no dycore budget stages: the SE dycore's
   ! energy breakdown (adiabatic dynamics, vertical remapping, hyperviscosity and
   ! frictional heating, sponge) and its physics-dynamics coupling consistency checks.
   !
   write(iulog,*)"------------------------------------------------------------"
   write(iulog,*)"Tracer mass budgets"
   write(iulog,*)"------------------------------------------------------------"
   write(iulog,*)" "
   write(iulog,*)" "
   write(iulog,*)" "
   do m_cnst=1,thermo_budget_num_vars
     if (thermo_budget_vars_massv(m_cnst)) then
       write(iulog,*) thermo_budget_vars_descriptor(m_cnst)
       write(iulog,*) "------------------------------"
       call cam_budget_get_global('phBP-phBF',m_cnst,dMdt_efix)
       call cam_budget_get_global('phAM-phAP',m_cnst,dMdt_dme_adjust)
       call cam_budget_get_global('phAP-phBP',m_cnst,dMdt_parameterizations)
       call cam_budget_get_global('phAM-phBF',m_cnst,dMdt_phys_total)
       !
       ! total energy fixer should not affect mass - checking
       !
       if (abs(dMdt_efix)>eps_mass) then
         write(iulog,*) "dMASS/dt energy fixer        (pBP-pBF)           ",dMdt_efix," Pa/m^2/s"
         write(iulog,*) "ERROR: Mass not conserved in energy fixer. ABORT"
         call endrun(subname//"Mass not conserved in energy fixer. See atm.log")
       endif
       !
       ! dry-mass adjustmnt should not affect mass - checking
       !
       if (abs(dMdt_dme_adjust)>eps_mass) then
         write(iulog,*)"dMASS/dt dry mass adjustment (pAM-pAP) ",dMdt_dme_adjust," Pa/m^2/s"
         write(iulog,*) "ERROR: Mass not conserved in dry mass adjustment. ABORT"
         call endrun(subname//"Mass not conserved in dry mass adjustment. See atm.log")
       end if
       !
       ! all of the mass-tendency should come from parameterization - checking
       !
       if (abs(dMdt_parameterizations-dMdt_phys_total)>eps_mass) then
         write(iulog,*) "Error: dMASS/dt parameterizations (pAP-pBP) .ne. dMASS/dt physics total (pAM-pBF)"
         write(iulog,*) "dMASS/dt parameterizations   (pAP-pBP) ",dMdt_parameterizations," Pa/m^2/s"
         write(iulog,*) "dMASS/dt physics total       (pAM-pBF) ",dMdt_phys_total," Pa/m^2/s"
         call endrun(subname//"mass change not only due to parameterizations. See atm.log")
       end if
       write(iulog,*)"  "
       ! Not reported for SE-NH (no dycore budget stages): mass conservation of the adiabatic
       ! dynamics and the physics-dynamics coupling mass error, as for the SE dycore.
     end if
   end do
 end if
end subroutine print_budget
!=========================================================================================
function abs_diff(a,b,pf)
 real(r8),                   intent(in) :: a,b
 character(LEN=5), optional, intent(out):: pf
 real(r8)                               :: abs_diff
 if (abs(b)>eps) then
   abs_diff = abs((b-a)/b)
 else
   abs_diff = abs(b-a)
 end if
 if (present(pf)) then
   if (abs_diff>eps) then
     pf = ' FAIL'
   else
     pf = ' PASS'
   end if
 end if
end function abs_diff
end module dycore_budget
