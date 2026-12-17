#include "gfr_device_modes.h"
!
!-------------------------------------------------------------------------------
! dynamics - physics coupling module
!-------------------------------------------------------------------------------
module dp_coupling_impl
  use air_composition, only:  rairv, cpairv
  use bndry_mod,      only: bndry_exchangeV
  use cam_abortutils, only: endrun
  use cam_logfile,    only: iulog
  use constituents,   only: pcnst, cnst_name
  use dimensions_mod_cam, only: np, npsq, nelemd, nlev, fv_nphys
  use dof_mod,        only: UniquePoints, PutUniquePoints
  use dyn_comp_impl,       only: dyn_export_t, dyn_import_t
  use dyn_grid_impl,       only: TimeLevel, hvcoord, dom_mt
  use element_ops,    only: get_temperature
  use element_mod,    only: element_t
  use kinds,          only: real_kind, int_kind
  use physics_types,  only: physics_state, physics_tend
  use phys_grid,      only: get_ncols_p, get_gcol_all_p
  use phys_grid,      only: get_dyn_col_p, columns_on_task, get_chunk_info_p, phys_columns_on_task
  use ppgrid,         only: begchunk, endchunk, pcols, pver, pverp
  use perf_mod,       only: t_startf, t_stopf, t_barrierf
  use parallel_mod_cam,   only: par
  use shr_kind_mod,   only: r8=>shr_kind_r8
  use spmd_dyn,       only: local_dp_map, block_buf_nrecs, chunk_buf_nrecs
  use spmd_utils,     only: mpicom, iam
  use qneg_module,    only: qneg3
  use thread_mod_cam,     only: max_num_threads
  use phys_cols_mod,      only: phys_cols_t

  private
  public :: d_p_coupling, p_d_coupling
!===============================================================================
CONTAINS
!===============================================================================

!===============================================================================
  subroutine d_p_coupling(dyn_out)
    use gllfvremap_mod,        only: gfr_dyn_to_fv_phys
    use gravity_waves_sources_impl, only: gws_src_fnct, gws_src_vort
    use phys_control,           only: use_gw_front, use_gw_front_igw,  use_gw_movmtn_pbl
    use shr_vmath_mod,         only: shr_vmath_exp
    use time_manager,          only: is_first_step
    use phys_cols_mod,         only: phys_cols_t
    use dyn_tests_utils,       only: vc_moist_pressure
    use gfr_device_check_mod,  only: gfr_device_check, gfr_device_fill_cols
    implicit none
!-----------------------------------------------------------------------
! !INPUT PARAMETERS:
!
    type(dyn_export_t), intent(inout) :: dyn_out    ! dynamics export


! LOCAL VARIABLES
    type(element_t), pointer  :: elem(:)                       ! pointer to dyn_out element array
    integer                   :: ie                            ! indices over elements
    integer                   :: lchnk, icol, ilyr             ! indices over chunks, columns, layers
    real(r8)                  :: ps_tmp(npsq,nelemd)           ! temporary array to hold ps
    real(r8)                  :: phis_tmp(npsq,nelemd)         ! temporary array to hold phis
    real(r8)                  :: T_tmp(npsq,pver,nelemd)       ! temporary array to hold T
    real(r8)                  :: uv_tmp(npsq,2,pver,nelemd)    ! temporary array to hold u and v
    real(r8)                  :: q_tmp(npsq,pver,pcnst,nelemd) ! temporary to hold advected constituents
    real(r8)                  :: omega_tmp(npsq,pver,nelemd)   ! temporary array to hold omega

    ! Frontogenesis
    real(r8), allocatable     :: frontgf(:,:,:) ! temporary arrays to hold frontogenesis
    real(r8), allocatable     :: frontga(:,:,:) !   function (frontgf) and angle (frontga)
    real(r8), allocatable     :: frontgf_phys(:,:,:)
    real(r8), allocatable     :: frontga_phys(:,:,:)

    ! Vorticity
    real (kind=r8),  allocatable :: vort4gw(:,:,:)      ! temp arrays to hold vorticity

    type(phys_cols_t), pointer :: cols

    integer                   :: ncols,i,j,ierr
    integer                   :: col_ind        ! index over columns
    integer                   :: blk_ind(1)     ! element offset

    integer                   ::  m
    integer                   :: pgcols(pcols), idmb1(1), idmb2(1), idmb3(1)
    integer                   :: nphys, nphys_sq               ! physics grid parameters
    real (r8)                 :: temperature(np,np,nlev)       ! Temperature from dynamics

    integer :: tl_f, ncol_d


    !----------------------------------------------------------------------

    if (.not. local_dp_map) then
       call endrun('d_p_coupling: Weak scaling does not support load balancing')
    end if


    if (fv_nphys > 0) then
      nphys = fv_nphys
    else
      nphys = np
    end if
    nphys_sq = nphys*nphys

    if (use_gw_front .or. use_gw_front_igw) then
       allocate(frontgf(nphys_sq,pver,nelemd), stat=ierr)
       if (ierr /= 0) call endrun("dp_coupling: Allocate of frontgf failed.")
       allocate(frontga(nphys_sq,pver,nelemd), stat=ierr)
       if (ierr /= 0) call endrun("dp_coupling: Allocate of frontga failed.")
    end if
    if (use_gw_movmtn_pbl) then
       allocate(vort4gw(nphys_sq,pver,nelemd), stat=ierr)
       if (ierr /= 0) call endrun("dp_coupling: Allocate of vort4gw failed.")
    end if

    if( par%dynproc) then

       elem => dyn_out%elem

       tl_f = TimeLevel%n0  ! time split physics (with forward-in-time RK)

       if (use_gw_front .or. use_gw_front_igw) call gws_src_fnct(elem, tl_f, nphys, frontgf, frontga)
       if (use_gw_movmtn_pbl ) then
          call gws_src_vort(elem, tl_f, nphys, vort4gw)
      end if
      if (fv_nphys > 0) then
        !-----------------------------------------------------------------------
        ! Map dynamics state to FV physics grid
        !-----------------------------------------------------------------------
        call t_startf('dyn_to_fv_phys')
#ifndef SE_GFR_DEVICE_COUPLING
        call gfr_dyn_to_fv_phys(par, dom_mt, tl_f, hvcoord, elem, ps_tmp, phis_tmp, &
             T_tmp, uv_tmp, omega_tmp, q_tmp)
#endif
        call t_stopf('dyn_to_fv_phys')

        !-----------------------------------------------------------------------
        !-----------------------------------------------------------------------
      else ! fv_nphys > 0
        !-----------------------------------------------------------------------
        ! Physics on GLL grid: collect unique points before copying
        !-----------------------------------------------------------------------
       call t_startf('UniquePoints')
       do ie=1,nelemd
          ncols = elem(ie)%idxP%NumUniquePts
          call get_temperature(elem(ie),temperature,hvcoord,tl_f)
          call UniquePoints(elem(ie)%idxP, elem(ie)%state%ps_v(:,:,tl_f), ps_tmp(1:ncols,ie))
          call UniquePoints(elem(ie)%idxP, elem(ie)%state%phis, phis_tmp(1:ncols,ie))
          call UniquePoints(elem(ie)%idxP,  nlev, temperature,                  T_tmp(1:ncols,:,ie))
          call UniquePoints(elem(ie)%idxP,  nlev,elem(ie)%derived%omega_p,      omega_tmp(1:ncols,:,ie))
          call UniquePoints(elem(ie)%idxP,2,nlev,elem(ie)%state%V(:,:,:,:,tl_f),uv_tmp(1:ncols,:,:,ie))
          call UniquePoints(elem(ie)%idxP, nlev,pcnst, elem(ie)%state%Q(:,:,:,:), Q_tmp(1:ncols,:,:,ie))
       end do
       call t_stopf('UniquePoints')
        !-----------------------------------------------------------------------
        !-----------------------------------------------------------------------
      end if ! fv_nphys > 0

    else ! par%dynproc

       ps_tmp(:,:)        = 0._r8
       T_tmp(:,:,:)       = 0._r8
       uv_tmp(:,:,:,:)    = 0._r8
       omega_tmp(:,:,:)   = 0._r8
       phis_tmp(:,:)      = 0._r8
       q_tmp(:,:,:,:)     = 0._r8
       if (use_gw_front .or. use_gw_front_igw) then
          frontgf(:,:,:) = 0._r8
          frontga(:,:,:) = 0._r8
       end if
       if (use_gw_movmtn_pbl) then
          vort4gw(:,:,:) = 0._r8
       end if

    end if ! par%dynproc

    ! Fill the backend's physics-column arrays (host independent); the copy
    ! into CAM's chunked physics state below reads only from them.
    cols => dyn_out%phys
    if (.not. associated(cols)) call endrun('d_p_coupling: dyn_out%phys not associated')
    call cols%alloc(phys_columns_on_task, pver, pcnst, &
         use_gw_front .or. use_gw_front_igw, use_gw_movmtn_pbl)
    cols%vcoord      = vc_moist_pressure
    cols%q_is_wet(:) = .true.    ! HOMME carries wet mixing ratios
#ifdef MODEL_THETA_L
    cols%omega_over_p = .false.  ! theta-l: omega
#else
    cols%omega_over_p = .true.   ! preqx: omega_p is omega/p
#endif
#ifdef SE_GFR_DEVICE_COUPLING
    ! Dynamics -> physics through the device remap (Hommexx GllFvRemap)
    if (fv_nphys < 1) call endrun('d_p_coupling: SE_GFR_DEVICE_COUPLING needs a physics grid (pg2/pg3)')
    if (cols%has_front .or. cols%has_vort) &
         call endrun('d_p_coupling: SE_GFR_DEVICE_COUPLING does not support gravity-wave source fields yet')
    if (par%dynproc) call gfr_device_fill_cols(cols)
#else
    !$omp parallel do num_threads(max_num_threads) private (col_ind, ie, blk_ind, ilyr, m)
    do col_ind = 1, phys_columns_on_task
       call get_dyn_col_p(col_ind, ie, blk_ind)
       cols%ps(col_ind)   = ps_tmp(blk_ind(1), ie)
       cols%phis(col_ind) = phis_tmp(blk_ind(1), ie)
       do ilyr = 1, pver
          cols%t(col_ind, ilyr)     = T_tmp(blk_ind(1), ilyr, ie)
          cols%u(col_ind, ilyr)     = uv_tmp(blk_ind(1), 1, ilyr, ie)
          cols%v(col_ind, ilyr)     = uv_tmp(blk_ind(1), 2, ilyr, ie)
          cols%omega(col_ind, ilyr) = omega_tmp(blk_ind(1), ilyr, ie)
          if (cols%has_front) then
             cols%frontgf(col_ind, ilyr) = frontgf(blk_ind(1), ilyr, ie)
             cols%frontga(col_ind, ilyr) = frontga(blk_ind(1), ilyr, ie)
          end if
          if (cols%has_vort) cols%vort4gw(col_ind, ilyr) = vort4gw(blk_ind(1), ilyr, ie)
       end do
       do m = 1, pcnst
          do ilyr = 1, pver
             cols%q(col_ind, ilyr, m) = Q_tmp(blk_ind(1), ilyr, m, ie)
          end do
       end do
    end do
#endif

#ifdef SE_GFR_DEVICE_CHECK
    ! Device remap shadow check: compare Hommexx's GllFvRemap (device) with the
    ! Fortran remap that filled cols (no effect on answers)
    if (par%dynproc .and. fv_nphys > 0) call gfr_device_check(cols)
#endif
#ifdef HOMMEXX_BFB_TESTING
    ! BFB testing: exact fingerprints of the state handed to physics
    call bfb_hash_cols_state(cols)
#endif
  end subroutine d_p_coupling
  !=================================================================================================
  !=================================================================================================
  subroutine p_d_coupling(dyn_in)
    use shr_vmath_mod, only: shr_vmath_log
    use cam_control_mod, only : adiabatic
    use control_mod_cam,         only: ftype
    use edge_mod,                only: edge_g, edgeVpack_nlyr, edgeVunpack_nlyr
    use gllfvremap_mod,          only: gfr_fv_phys_to_dyn
    use gfr_device_check_mod,    only: gfr_device_check_return, gfr_device_forcing_from_cols, &
                                       gfr_device_forcing_on_device
    use time_manager,            only: get_step_size
    implicit none
    ! OUTPUT PARAMETERS:
    type(dyn_import_t),  intent(inout)   :: dyn_in

    ! LOCAL VARIABLES
    integer :: ic , ncols                        ! index
    type(element_t), pointer :: elem(:)          ! pointer to dyn_in element array
    integer                  :: ie, iep          ! indices over elements
    integer                  :: lchnk, icol, ilyr! indices over chunks, columns, layers

    real(r8)    :: T_tmp(npsq,pver,nelemd)       ! temporary array to hold T
    real(r8)    :: uv_tmp(npsq,2,pver,nelemd)    ! temporary array to hold uv
    real(r8)    :: q_tmp(npsq,pver,pcnst,nelemd) ! temporary array to hold q
    real(r8)    :: fmtmp(np,np,nlev)
    integer     :: blk_ind(1), m, i, j, k
    integer     :: pgcols(pcols), idmb1(1), idmb2(1), idmb3(1)
    integer     :: nphys, nphys_sq           ! physics grid parameters
    integer     :: col_ind                   ! index over columns
    integer     :: nlev_tot, kptr            ! level indices
    type(phys_cols_t), pointer :: cols

    if (.not. local_dp_map) then
       call endrun('p_d_coupling: Weak scaling does not support load balancing')
    end if

    if (iam .lt. par%nprocs) then
       elem => dyn_in%elem
    else
       nullify(elem)
    end if

    if (fv_nphys > 0) then
      nphys = fv_nphys
    else
      nphys = np
    end if
    nphys_sq = nphys*nphys

    T_tmp=0.0_r8
    uv_tmp=0.0_r8
    q_tmp=0.0_r8

    if(adiabatic) return

    ! Tendencies and constituents after physics, filled by CAM's side (dp_coupling_cam)
    cols => dyn_in%phys
#ifdef SE_GFR_DEVICE_RESIDENT
    ! Resident dycore: the forcing is computed on the device and stays there
    ! (HOMME's per-step forcing push is off); no Fortran remap, no DSS here.
    if (par%dynproc .and. fv_nphys > 0) call gfr_device_forcing_on_device(cols)
    return
#endif
    call t_startf('pd_copy')

    !$omp parallel do num_threads(max_num_threads) private (col_ind, lchnk, icol, ie, blk_ind, ilyr, m)
    do col_ind = 1, phys_columns_on_task
       call get_dyn_col_p(col_ind, ie, blk_ind)
       call get_chunk_info_p(col_ind, lchnk, icol)
       do ilyr=1,pver
          T_tmp(blk_ind(1),ilyr,ie)      = cols%dtdt(col_ind,ilyr)
          uv_tmp(blk_ind(1),1,ilyr,ie)   = cols%dudt(col_ind,ilyr)
          uv_tmp(blk_ind(1),2,ilyr,ie)   = cols%dvdt(col_ind,ilyr)

          do m=1,pcnst
             q_tmp(blk_ind(1),ilyr,m,ie) = cols%q_out(col_ind,ilyr,m)
          end do
       end do
    end do

    call t_stopf('pd_copy')

    if (par%dynproc) then
       if (fv_nphys > 0) then
          call t_startf('fv_phys_to_dyn')
          ! Map FV physics state to dynamics grid
          call gfr_fv_phys_to_dyn(par, dom_mt, TimeLevel%n0, hvcoord, elem, T_tmp, &
               uv_tmp, q_tmp)
          call t_stopf('fv_phys_to_dyn')

       else ! physics is on GLL nodes

          call t_startf('putUniquePoints')
          do ie=1,nelemd
             ncols = elem(ie)%idxP%NumUniquePts
             call putUniquePoints(elem(ie)%idxP,    nlev,       T_tmp(1:ncols,:,ie),   &
                  elem(ie)%derived%fT(:,:,:))
             call putUniquePoints(elem(ie)%idxP, 2, nlev,       uv_tmp(1:ncols,:,:,ie), &
                  elem(ie)%derived%fM(:,:,:,:))
             call putUniquePoints(elem(ie)%idxP,    nlev,pcnst, q_tmp(1:ncols,:,:,ie),   &
                  elem(ie)%derived%fQ(:,:,:,:))
          end do ! ie
          call t_stopf('putUniquePoints')

       end if ! fv_nphys > 0
    end if ! par%dynproc

    ! Boundary exchange for physics forcing terms.
   ! For physics on GLL grid, for points with duplicate degrees of freedom,
   ! putuniquepoints() set one of the element values and set the others to zero,
   ! so do a simple sum (boundary exchange with no weights).
   ! For physics grid, we interpolated into all points, so do weighted average.

   if(.not.par%dynproc) return
   call t_startf('p_d_coupling:bndry_exchange')

   nlev_tot=(3+pcnst)*nlev
   do ie = 1, nelemd
      if (fv_nphys > 0) then
         do k = 1, nlev
            dyn_in%elem(ie)%derived%FM(:,:,1,k) =                          &
                 dyn_in%elem(ie)%derived%FM(:,:,1,k) *                     &
                 dyn_in%elem(ie)%spheremp(:,:)
            dyn_in%elem(ie)%derived%FM(:,:,2,k) =                          &
                 dyn_in%elem(ie)%derived%FM(:,:,2,k) *                     &
                 dyn_in%elem(ie)%spheremp(:,:)
            dyn_in%elem(ie)%derived%FT(:,:,k) =                            &
                 dyn_in%elem(ie)%derived%FT(:,:,k) *                       &
                 dyn_in%elem(ie)%spheremp(:,:)
            do m = 1, pcnst
               dyn_in%elem(ie)%derived%FQ(:,:,k,m) =                       &
                    dyn_in%elem(ie)%derived%FQ(:,:,k,m) *                  &
                    dyn_in%elem(ie)%spheremp(:,:)
            end do
         end do
      end if
      kptr = 0
      ! fmtmp can be removed if theta and preqx model had the same size FM array
      fmtmp=dyn_in%elem(ie)%derived%FM(:,:,1,:)
      call edgeVpack_nlyr(edge_g,dyn_in%elem(ie)%desc,fmtmp,nlev,kptr,nlev_tot)
      kptr=kptr+nlev

      fmtmp=dyn_in%elem(ie)%derived%FM(:,:,2,:)
      call edgeVpack_nlyr(edge_g,dyn_in%elem(ie)%desc,fmtmp,nlev,kptr,nlev_tot)
      kptr=kptr+nlev


      call edgeVpack_nlyr(edge_g,dyn_in%elem(ie)%desc,dyn_in%elem(ie)%derived%FT(:,:,:),nlev,kptr,nlev_tot)
      kptr=kptr+nlev
      call edgeVpack_nlyr(edge_g,dyn_in%elem(ie)%desc,dyn_in%elem(ie)%derived%FQ(:,:,:,:),nlev*pcnst,kptr,nlev_tot)
   end do

   if (iam < par%nprocs) then
     call bndry_exchangeV(par, edge_g)
   end if

   do ie = 1, nelemd
      kptr = 0
      ! fmtmp can be removed if theta and preqx model had the same size FM array
      fmtmp=dyn_in%elem(ie)%derived%FM(:,:,1,:)
      call edgeVunpack_nlyr(edge_g,dyn_in%elem(ie)%desc,fmtmp,nlev,kptr,nlev_tot)
      dyn_in%elem(ie)%derived%FM(:,:,1,:)=fmtmp
      kptr=kptr+nlev

      fmtmp=dyn_in%elem(ie)%derived%FM(:,:,2,:)
      call edgeVunpack_nlyr(edge_g,dyn_in%elem(ie)%desc,fmtmp,nlev,kptr,nlev_tot)
      dyn_in%elem(ie)%derived%FM(:,:,2,:)=fmtmp
      kptr=kptr+nlev


      call edgeVunpack_nlyr(edge_g,dyn_in%elem(ie)%desc,dyn_in%elem(ie)%derived%FT(:,:,:),nlev,kptr,nlev_tot)
      kptr=kptr+nlev
!jt      call edgeVunpack_nlyr(edge_g,dyn_in%elem(ie)%desc,dyn_in%elem(ie)%derived%FQ(:,:,:,:),nlev*qsize,kptr,nlev_tot)
      call edgeVunpack_nlyr(edge_g,dyn_in%elem(ie)%desc,dyn_in%elem(ie)%derived%FQ(:,:,:,:),nlev*pcnst,kptr,nlev_tot)
      if (fv_nphys > 0) then
         do k = 1, nlev
            dyn_in%elem(ie)%derived%FM(:,:,1,k) =                             &
                 dyn_in%elem(ie)%derived%FM(:,:,1,k) *                        &
                 dyn_in%elem(ie)%rspheremp(:,:)
            dyn_in%elem(ie)%derived%FM(:,:,2,k) =                             &
                 dyn_in%elem(ie)%derived%FM(:,:,2,k) *                        &
                 dyn_in%elem(ie)%rspheremp(:,:)
            dyn_in%elem(ie)%derived%FT(:,:,k) =                               &
                 dyn_in%elem(ie)%derived%FT(:,:,k) *                          &
                 dyn_in%elem(ie)%rspheremp(:,:)
!jtn            do m = 1, qsize
            do m = 1, pcnst
               dyn_in%elem(ie)%derived%FQ(:,:,k,m) =                          &
                    dyn_in%elem(ie)%derived%FQ(:,:,k,m) *                     &
                    dyn_in%elem(ie)%rspheremp(:,:)
            end do
         end do
      end if
   end do
   call t_stopf('p_d_coupling:bndry_exchange')


#ifdef SE_GFR_DEVICE_COUPLING
    ! Physics -> dynamics through the device remap: Hommexx's forcing from the
    ! device, copied into the Fortran forcing for CAM mode's push.  (The Fortran
    ! remap above still runs; removing it and the push is the next step.)
    if (par%dynproc .and. fv_nphys > 0) call gfr_device_forcing_from_cols(cols)
#elif defined(SE_GFR_DEVICE_CHECK)
    ! Device remap shadow check, return path (no effect on answers)
    if (par%dynproc .and. fv_nphys > 0) call gfr_device_check_return(cols)
#endif
#ifdef HOMMEXX_BFB_TESTING
    ! BFB testing: exact fingerprints of the physics tendencies handed back
    call bfb_hash_cols_forcing(cols)
#endif
  end subroutine p_d_coupling
  !=================================================================================================
  !=================================================================================================

!=========================================================================================

#ifdef HOMMEXX_BFB_TESTING
  subroutine bfb_hash_cols_state(cols)
    use bfb_hash_mod, only: bfb_hash_begin, bfb_hash_field, bfb_hash_end
    type(phys_cols_t), intent(in) :: cols
    integer :: m
    character(len=16) :: qn
    call bfb_hash_begin('d_p_state')
    call bfb_hash_field('ps',    cols%ps,    size(cols%ps))
    call bfb_hash_field('t',     cols%t,     size(cols%t))
    call bfb_hash_field('u',     cols%u,     size(cols%u))
    call bfb_hash_field('v',     cols%v,     size(cols%v))
    call bfb_hash_field('omega', cols%omega, size(cols%omega))
    do m = 1, size(cols%q, 3)
       write(qn, '(a,i0)') 'q', m
       call bfb_hash_field(trim(qn), cols%q(:,:,m), size(cols%q(:,:,m)))
    end do
    call bfb_hash_end()
  end subroutine bfb_hash_cols_state

  subroutine bfb_hash_cols_forcing(cols)
    use bfb_hash_mod, only: bfb_hash_begin, bfb_hash_field, bfb_hash_end
    type(phys_cols_t), intent(in) :: cols
    integer :: m
    character(len=16) :: qn
    call bfb_hash_begin('p_d_forcing')
    call bfb_hash_field('dtdt',  cols%dtdt,  size(cols%dtdt))
    call bfb_hash_field('dudt',  cols%dudt,  size(cols%dudt))
    call bfb_hash_field('dvdt',  cols%dvdt,  size(cols%dvdt))
    do m = 1, size(cols%q_out, 3)
       write(qn, '(a,i0)') 'q_out', m
       call bfb_hash_field(trim(qn), cols%q_out(:,:,m), size(cols%q_out(:,:,m)))
    end do
    call bfb_hash_end()
  end subroutine bfb_hash_cols_forcing
#endif

end module dp_coupling_impl
