!*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*!
include "../../advance_common.F90"
!*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*!

!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Time advance of SRMHD_COMP_ISOTH: special-relativistic ideal MHD with Theta = p/rho
!!          constant (c = 1, Heaviside-Lorentz units), pseudo-spectral, eSSPIFRK3.
!!
!! State u = (ln D, S, B) (Fourier). Recovery U = (D, S, B) -> (rho, v, W) at every point
!! (srmhd_recovery.F90); h = 1 + 4 Theta, Z = h D W, E = -v x B = B x v.
!!   d ln D/dt = -div_N(D v)/D
!!   dS/dt     = -div_N T + f + q W v,  T^ij = Z v^i v^j - E^i E^j - B^i B^j + delta^ij [Theta rho + (E^2 + B^2)/2]
!!   dB/dt     = -curl_N E
!! The heat bath is comoving: nabla_mu T^{mu nu} = q u^nu + F^nu,
!! F^nu = (v.f, f) is mechanical forcing and q = -Theta u^mu d_mu rho keeps Theta constant.
!! q is closed at every point from rho = rho(D, S, B) (implicit function theorem, drho_dU_point):
!!   q [1 + Theta W^2 v.rho_S] = -Theta W [rho_D Ddot + rho_S.R + rho_B.Bdot + v.grad_N rho],
!!   Ddot = -div_N(D v), R = -div_N T + f, Bdot = -curl_N E (each with the filter of its equation).
!! The closure uses q W v in real space, while S evolves with the filter applied to F(q W v); the
!! difference is at the aliasing level and enters the budget residual (budget.dat, res_N).
!! Lab-frame energy (diagnostic only): E = Z - Theta D/W + (E^2 + B^2)/2, dE/dt + div S = q W + v.f.
!!
!! FFTs per stage: btran 7 (state), ftran 13 (D v, rho, T, E), btran 10 (div_N(D v), grad_N rho, R,
!! Bdot), ftran 4 (d ln D/dt, q W v): 34.
!! No floor, no clipping: a non-finite state, |ln D| > s_abort, a recovery failure or a closure
!! with a non-positive denominator stops the run with the location (recovery_fail_p*.dat).
!! dt = cfl/sum_d(1/dl_d) over the active directions, from |lambda_d| <= 1 (c = 1).
!-----------------------------------------------!
module advance
  use p3dfft
  use fields, only: nfields, ilnD, isx, isy, isz, ibx, iby, ibz
  implicit none

  public :: solve, allocate_advance, deallocate_advance

  private

  logical :: is_allocated = .false.
  integer :: counter = 0
  integer :: istep_adv = 0

  ! state packed as u(ikx, ikz, iky, n), n = ilnD, isx:isz, ibx:ibz
  complex(r8), allocatable, dimension(:,:,:,:) :: u0, u_tmp, u_new
  complex(r8), allocatable, dimension(:,:,:,:) :: w, exp_terms, exp_terms0
  real(r8)   , allocatable, dimension(:,:,:,:) :: w_r

  ! primitives, recovery and closure in real space (ily, ilz, ilx)
  real(r8), allocatable, dimension(:,:,:) :: D_r, rho_r, vx_r, vy_r, vz_r, lor_r, y_r, res_r, q_r, den_r
  integer , allocatable, dimension(:,:,:) :: nit_r, st_r

  ! fluxes: D v, rho, T (symmetric), E (= B x v, the flux of the induction equation)
  integer, parameter :: nf = 13
  integer, parameter :: if_dvx = 1, if_dvy = 2, if_dvz = 3, if_rho = 4
  integer, parameter :: if_txx = 5, if_txy = 6, if_txz = 7, if_tyy = 8, if_tyz = 9, if_tzz = 10
  integer, parameter :: if_ex = 11, if_ey = 12, if_ez = 13
  complex(r8), allocatable, dimension(:,:,:,:) :: f
  real(r8)   , allocatable, dimension(:,:,:,:) :: f_r

  ! derivatives for the closure: div_N(D v), grad_N rho, R = -div_N T, Bdot = -curl_N E
  integer, parameter :: ng = 10
  integer, parameter :: ig_ddv = 1, ig_grx = 2, ig_gry = 3, ig_grz = 4
  integer, parameter :: ig_rx = 5, ig_ry = 6, ig_rz = 7, ig_bdx = 8, ig_bdy = 9, ig_bdz = 10
  complex(r8), allocatable, dimension(:,:,:,:) :: g
  real(r8)   , allocatable, dimension(:,:,:,:) :: g_r

  ! real-space right-hand sides: d ln D/dt, q W v
  real(r8), allocatable, dimension(:,:,:,:) :: rhs_r

  real(r8), parameter :: b_rk(3) = (/0.25d0, 0.1875d0, 0.5625d0/) ! weights of eSSPIFRK3
  logical  :: filt_on(nfields)
  real(r8) :: dcoef(nfields), dcoef_h(nfields)
  integer  :: dcoef_exp(nfields)
  logical  :: dissip_on
  real(r8) :: kd2_max
  ! Experimental semidiscrete density diffusion: retain the log IF and add only L(D)/D - L(ln D).
  ! The log equation is not exactly mass conservative at finite RK timestep; no density filter is allowed.
  logical :: density_split_mode = .false., density_split_active = .false.
  logical :: density_strang_active = .false.
  real(r8) :: strang_lmd = 0.d0, strang_lmd_h = 0.d0
  integer :: strang_exponent = 1, strang_unit
  real(r8), allocatable :: density_correction_r(:,:,:)
  complex(r8), allocatable :: density_correction_k(:,:,:)
  real(r8) :: bgt_density(2) = 0.d0 ! RK-averaged correction mass/energy, already included in bgt(1)/bgt(3)

  integer :: cfl_unit, cons_unit, budget_unit, reg_unit
  logical :: cons_on, cons_every

  ! monitors (integrals over the box; nit_mean is the mean over the points)
  integer, parameter :: nmon = 15
  integer, parameter :: imon_M = 1, imon_px = 2, imon_py = 3, imon_pz = 4, imon_E = 5, imon_Efl = 6
  integer, parameter :: imon_EE = 7, imon_EB = 8, imon_EBm = 9, imon_EdB = 10, imon_rho = 11
  integer, parameter :: imon_b2 = 12, imon_v2 = 13, imon_u2 = 14, imon_nit = 15
  ! extrema: max rho, -min rho, max D, -min D, max W, max |v|, max nit
  integer, parameter :: nexm = 7
  real(r8) :: mon_pre(nmon), ext_pre(nexm), mon_n(nmon)
  real(r8) :: strang_mon(nmon,2), strang_ext(nexm,2)
  real(r8) :: mass0 = 0.d0
  logical  :: mass0_set = .false.

  ! budget: dMdt_N, dMdt_diss, eps_N, int qW, eps_diss, int qW v (3)
  integer, parameter :: nbgt = 15 ! 9:10 reg; 11:15 force direct/work/momentum (driven only)
  real(r8) :: bgt(nbgt) = 0.d0, t_bgt = 0.d0, dt_bgt = 0.d0
  logical  :: bgt_pending = .false.
  real(r8) :: qW_int = 0.d0, qWv_int(3) = 0.d0

contains


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   One step of eSSPIFRK3 (Isherwood, Grant
!!          & Gottlieb 2018), as in MHD_COMP_ISOTH
!-----------------------------------------------!
  subroutine solve
    use fields, only: lnD, sx, sy, sz, bx, by, bz
    use fields, only: lnD_old, sx_old, sy_old, sz_old, bx_old, by_old, bz_old
    use grid, only: kx, ky, kz
    use grid, only: ikx_st, iky_st, ikz_st, ikx_en, iky_en, ikz_en
    use time, only: dt, tt, nstep, t_end_reached
    use time_stamp, only: put_time_stamp, timer_advance
    use mp, only: proc0
    use params, only: budget
    use shearing_box, only: tsc
    use advance_common, only: eSSPIFRK1, eSSPIFRK2, eSSPIFRK3
    use srmhd_util, only: tmr_on, tmr_off, itmr_step, itmr_budget
    use force, only: driven, sample_force, update_force, fmx, fmy, fmz, fmx_old, fmy_old, fmz_old
    implicit none
    real(r8) :: imp0(nfields), imp1(nfields), imp2(nfields), imp3(nfields)
    real(r8) :: mon_end(nmon), ext_end(nexm)
    complex(r8) :: ut
    integer :: i, j, k, n

    if (proc0) call put_time_stamp(timer_advance)
    call tmr_on(itmr_step)

    if(counter == 0) then
      call init_work_fields
      counter = 1
    endif

    call pack_state(u0)

    if(density_strang_active) then
      ! Close the preceding budget and accept dt at the macrostep boundary.
      call get_nonlinear_terms(u0, 1, .true.)
      call density_half_step(u0, dt/2.d0, 1)
    endif

    if(driven) call sample_force

    ! Stage 1: at (u0, tsc)
    call get_nonlinear_terms(u0, 1)
    if(budget) then
      if(density_strang_active) call get_monitor_sums(strang_mon(:,1), strang_ext(:,1))
      call tmr_on(itmr_budget)
      call stage_budget(1, u0)
      call tmr_off(itmr_budget)
    endif

    do j = iky_st, iky_en
      do k = ikz_st, ikz_en
        do i = ikx_st, ikx_en
          do n = 1, nfields
            call get_imp_terms_tintg(imp0(n), tsc               , kx(i), ky(j), kz(k), &
                                     dcoef(n), dcoef_h(n), dcoef_exp(n))
            call get_imp_terms_tintg(imp1(n), tsc + 2.d0/3.d0*dt, kx(i), ky(j), kz(k), &
                                     dcoef(n), dcoef_h(n), dcoef_exp(n))
            call eSSPIFRK1(u_tmp(i,k,j,n), u0(i,k,j,n), exp_terms(i,k,j,n), imp1(n), imp0(n))
          enddo
        enddo
      enddo
    enddo

    exp_terms0 = exp_terms

    call apply_filter(u_tmp)

    ! Stage 2: at (u1, tsc + 2/3 dt)
    if(driven) then
      ! Stage 1 has now accepted dt through its CFL check. Match the parent
      ! scheme: stages 2/3 share the 2dt/3 cache; only the OU state reaches dt.
      call update_force(2.d0/3.d0*dt)
      call sample_force
      call update_force(1.d0/3.d0*dt)
    endif
    call get_nonlinear_terms(u_tmp, 2)
    if(budget) then
      call tmr_on(itmr_budget)
      call stage_budget(2, u_tmp)
      call tmr_off(itmr_budget)
    endif

    do j = iky_st, iky_en
      do k = ikz_st, ikz_en
        do i = ikx_st, ikx_en
          do n = 1, nfields
            call get_imp_terms_tintg(imp0(n), tsc               , kx(i), ky(j), kz(k), &
                                     dcoef(n), dcoef_h(n), dcoef_exp(n))
            call get_imp_terms_tintg(imp2(n), tsc + 2.d0/3.d0*dt, kx(i), ky(j), kz(k), &
                                     dcoef(n), dcoef_h(n), dcoef_exp(n))
            ! u1 is passed as a copy: the output u2 overwrites the same element
            ut = u_tmp(i,k,j,n)
            call eSSPIFRK2(u_tmp(i,k,j,n), ut, u0(i,k,j,n), exp_terms(i,k,j,n), imp2(n), imp0(n))
          enddo
        enddo
      enddo
    enddo

    call apply_filter(u_tmp)

    ! Stage 3: at (u2, tsc + 2/3 dt)
    call get_nonlinear_terms(u_tmp, 3)
    if(budget) then
      call tmr_on(itmr_budget)
      call stage_budget(3, u_tmp)
      call tmr_off(itmr_budget)
    endif

    do j = iky_st, iky_en
      do k = ikz_st, ikz_en
        do i = ikx_st, ikx_en
          do n = 1, nfields
            call get_imp_terms_tintg(imp0(n), tsc               , kx(i), ky(j), kz(k), &
                                     dcoef(n), dcoef_h(n), dcoef_exp(n))
            call get_imp_terms_tintg(imp2(n), tsc + 2.d0/3.d0*dt, kx(i), ky(j), kz(k), &
                                     dcoef(n), dcoef_h(n), dcoef_exp(n))
            call get_imp_terms_tintg(imp3(n), tsc +           dt, kx(i), ky(j), kz(k), &
                                     dcoef(n), dcoef_h(n), dcoef_exp(n))
            call eSSPIFRK3(u_new(i,k,j,n), u_tmp(i,k,j,n), u0(i,k,j,n), &
                           exp_terms(i,k,j,n), exp_terms0(i,k,j,n), imp3(n), imp2(n), imp0(n))
          enddo
        enddo
      enddo
    enddo

    lnD_old = lnD
     sx_old = sx
     sy_old = sy
     sz_old = sz
     bx_old = bx
     by_old = by
     bz_old = bz

    if(driven) then
      fmx_old = fmx
      fmy_old = fmy
      fmz_old = fmz
    endif

    call apply_filter(u_new)
    if(density_strang_active) then
      call div_free(u_new(:,:,:,ibx), u_new(:,:,:,iby), u_new(:,:,:,ibz))
      call get_nonlinear_terms(u_new, 4, .true.)
      if(budget) call get_monitor_sums(strang_mon(:,2), strang_ext(:,2))
      call density_half_step(u_new, dt/2.d0, 2)
      call get_nonlinear_terms(u_new, 5, .true.)
      if(budget) then
        call get_monitor_sums(mon_end, ext_end)
        if(proc0) then
          write(strang_unit, '(100es26.17e3)') tt, dt, &
              mon_n(imon_M), strang_mon(imon_M,:), mon_end(imon_M), &
              mon_n(imon_E), strang_mon(imon_E,:), mon_end(imon_E), &
              -strang_ext(4,:), -ext_end(4), -strang_ext(2,:), -ext_end(2)
          call flush(strang_unit)
        endif
      endif
    endif
    call unpack_state(u_new)

    tt  = tt  + dt
    tsc = tsc + dt

    if(.not. density_strang_active) call div_free(bx, by, bz)

    istep_adv = istep_adv + 1

    if(istep_adv == nstep .or. t_end_reached()) then
      call pack_state(u0)
      call get_nonlinear_terms(u0, 0)
    endif

    call tmr_off(itmr_step)
    if (proc0) call put_time_stamp(timer_advance)
  end subroutine solve


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Checks of the input, coefficients of
!!          the integrating factor, kd2_max, the
!!          filtered initial condition and the
!!          output files
!-----------------------------------------------!
  subroutine init_work_fields
    use grid, only: pruned
    use grid, only: ikx_st, iky_st, ikz_st, ikx_en, iky_en, ikz_en
    use params, only: time_step_scheme, nonlinear, s_abort, write_intvl_cons, budget
    use params, only: filter_lnD, filter_mom, filter_mag
    use params, only: nu, nu_h, nu_h_exp, eta, eta_h, eta_h_exp, lmd, lmd_h, lmd_h_exp
    use params, only: reg_on
    use params, only: density_diffusion_form
    use force, only: driven
    use dealias, only: filter
    use mp, only: proc0, max_allreduce
    use file, only: open_output_file
    use srmhd_util, only: kx_d, ky_d, kz_d, abort_run, is_nonfinite
    use srmhd_reg, only: init_reg
    implicit none
    real(r8) :: kmx2, kmy2, kmz2
    integer :: i, j, k, nbase
    logical :: density_strang_mode

    density_split_mode = trim(density_diffusion_form) == 'split_D'
    density_strang_mode = trim(density_diffusion_form) == 'strang_D'
    if(density_split_mode .or. density_strang_mode) then
      if(pruned .or. filter_lnD) &
        call abort_run('SRMHD_COMP_ISOTH: density diffusion in D requires pruned = F and filter_lnD = F')
      if(any(is_nonfinite((/lmd, lmd_h/)))) &
        call abort_run('SRMHD_COMP_ISOTH: density diffusion in D requires finite density diffusion coefficients')
      if(lmd < 0.d0 .or. lmd_h < 0.d0 .or. lmd_h_exp < 1) &
        call abort_run('SRMHD_COMP_ISOTH: density diffusion in D requires nonnegative diffusion and exponent >= 1')
    endif

    if(trim(time_step_scheme) /= 'eSSPIFRK3') &
      call abort_run('SRMHD_COMP_ISOTH: time_step_scheme must be eSSPIFRK3')
    if(.not. nonlinear) &
      call abort_run('SRMHD_COMP_ISOTH: nonlinear = F is not supported (no linearized model)')
    if(pruned .and. .not. (filter_lnD .and. filter_mom .and. filter_mag)) &
      call abort_run('SRMHD_COMP_ISOTH: pruned = T requires filter_lnD = filter_mom = filter_mag = T')
    if(s_abort > 7.d2) &
      call abort_run('SRMHD_COMP_ISOTH: s_abort > 700 (exp(ln D) would overflow)')

    if(proc0 .and. .not. (density_split_mode .or. density_strang_mode) .and. (abs(lmd) > 0.d0 .or. abs(lmd_h) > 0.d0)) then
      print *
      print '(" SRMHD_COMP_ISOTH: WARNING: lmd or lmd_h /= 0 damps ln D (not D); M = int D changes")'
      print *
    endif

    filt_on(ilnD)    = filter_lnD
    filt_on(isx:isz) = filter_mom
    filt_on(ibx:ibz) = filter_mag

    dcoef    (ilnD) = lmd
    dcoef_h  (ilnD) = lmd_h
    dcoef_exp(ilnD) = lmd_h_exp
    dcoef    (isx:isz) = nu
    dcoef_h  (isx:isz) = nu_h
    dcoef_exp(isx:isz) = nu_h_exp
    dcoef    (ibx:ibz) = eta
    dcoef_h  (ibx:ibz) = eta_h
    dcoef_exp(ibx:ibz) = eta_h_exp
    if(density_strang_mode) then
      strang_lmd = lmd
      strang_lmd_h = lmd_h
      strang_exponent = lmd_h_exp
      dcoef(ilnD) = 0.d0
      dcoef_h(ilnD) = 0.d0
    endif
    dissip_on = any(abs(dcoef) > 0.d0) .or. any(abs(dcoef_h) > 0.d0)
    density_split_active = density_split_mode .and. (abs(lmd) > 0.d0 .or. abs(lmd_h) > 0.d0)
    density_strang_active = density_strang_mode .and. (lmd > 0.d0 .or. lmd_h > 0.d0)
    if(density_split_mode) bgt_density = 0.d0
    if(proc0 .and. density_split_mode) &
      print '(a)', ' SRMHD_COMP_ISOTH: experimental split_D; finite-step mass/positivity are not guaranteed'

    ! k_N^2 = sum_d max k_d^2 over the modes kept by the filter of the momentum (as in the parent)
    kmx2 = 0.d0
    kmy2 = 0.d0
    kmz2 = 0.d0
    do j = iky_st, iky_en
      do k = ikz_st, ikz_en
        do i = ikx_st, ikx_en
          if(merge(filter(i,k,j), 1.d0, filter_mom) > 0.d0) then
            kmx2 = max(kmx2, kx_d(i)**2)
            kmy2 = max(kmy2, ky_d(j)**2)
            kmz2 = max(kmz2, kz_d(k)**2)
          endif
        enddo
      enddo
    enddo
    call max_allreduce(kmx2)
    call max_allreduce(kmy2)
    call max_allreduce(kmz2)
    kd2_max = kmx2 + kmy2 + kmz2

    ! v2: jump-sensor regularization (nothing unless reg_on or reg_selftest; reg_selftest writes
    ! reg_selftest.dat and stops the run here)
    call init_reg

    call allocate_advance

    ! The RK stages keep the filtered fields; start from the filtered initial condition
    if(proc0) then
      print *
      print '(" SRMHD_COMP_ISOTH: the initial condition is filtered (filter_lnD, filter_mom, filter_mag = ", 3L2, ")")', &
            filter_lnD, filter_mom, filter_mag
      print *
    endif
    call pack_state(u0)
    call apply_filter(u0)
    call unpack_state(u0)

    cons_on    = write_intvl_cons >= 0.d0
    cons_every = cons_on .and. .not. (write_intvl_cons > 0.d0)

    if(proc0) then
      call open_output_file (cfl_unit, 'cfl.dat')
      write(cfl_unit, '(a)') '# 1:t 2:dt 3:dt_adv(=cfl/sum_d(1/dl_d), from |lambda_d| <= 1) 4:max W 5:max|v| ' &
                           //'6:max nit 7:mean nit (nit: iterations of the recovery)'

      if(cons_on) then
        call open_output_file (cons_unit, 'conservation.dat')
        write(cons_unit, '(a)') '# 1:t 2:dt 3:M(=int D) 4:(M-M0)/M0 5:Px 6:Py 7:Pz 8:E(lab frame, with rest mass) ' &
                              //'9:E_fl(=int D(hW-1-Theta/W)) 10:E_E(=int E^2/2) 11:E_B(=int B^2/2) 12:E_Bmean ' &
                              //'13:E_dB(=11-12) 14:int rho 15:int b^2 16:int v^2 17:int u^2 18:rho_min 19:rho_max ' &
                              //'20:D_min 21:D_max 22:W_max 23:|v|_max 24:nit_max 25:nit_mean ' &
                              //'26:rms(div_N B)/(k_N rms|B|) 27:max|div_N B|/(k_N max|B|)'
        write(cons_unit, '(a)') '# 8 = 3 + 9 + 10 + 11; M0 = M at the first step of this run; b^2 = B^2/W^2 + (v.B)^2 ' &
                              //'(comoving field), u^2 = W^2 v^2; 26, 27: k_N = sqrt(sum_d max k_d^2)'
      endif

      if(budget) then
        if(density_strang_active) then
          call open_output_file(strang_unit, 'density_strang.dat')
          write(strang_unit, '(a)') '# t dt M0 M_after_A1 M_before_A2 M1 E0 E_after_A1 E_before_A2 E1 '// &
                                    'D_min_after_A1 D_min_before_A2 D_min_after_A2 '// &
                                    'rho_min_after_A1 rho_min_before_A2 rho_min_after_A2'
        endif
        call open_output_file (budget_unit, 'budget.dat')
        if(density_strang_active) &
          write(budget_unit, '(a)') '# strang_D: mass and energy rates, residuals and endpoint energies use the central RK update.'
        write(budget_unit, '(a)') '# one line per step [t, t+dt]; rates are sum_i b_i X_i over the RK stages, ' &
                                //'b = (1/4,3/16,9/16); actual = (X(t+dt) - X(t))/dt'
        write(budget_unit, '(a)') '# 1:t 2:dt 3:dMdt_actual 4:dMdt_N(=int D dlnD/dt_N) 5:dMdt_diss 6:err_M(=3-4-5) ' &
                                //'7:dEdt_actual 8:eps_N(=int dE/dU.dU/dt_N) 9:int qW 10:res_N(=8-9) 11:eps_diss ' &
                                //'12:err_t(=7-8-11) 13:dPxdt_actual 14:dPydt_actual 15:dPzdt_actual ' &
                                //'16:int qWvx 17:int qWvy 18:int qWvz 19:E_n 20:E_n+1'
        if(density_split_mode) then
          write(budget_unit, '(a)') '# _N includes the density correction (and any force/RJD); q excludes ' &
                                   //'numerical diffusion; alias = 10-work_force[-eps_reg]-eps_density_correction'
        elseif(driven) then
          write(budget_unit, '(a)') '# _N includes forcing and RJD; q includes forcing response; ' &
                                   //'alias residual = 10-work_force[-eps_reg]; diss: integrating-factor diffusion'
        else
          write(budget_unit, '(a)') '# _N: semi-discrete rate F^-1(M exp_terms); 10 is 0 in the continuum ' &
                                  //'(dE/dt + div S = qW) and measures aliasing; diss: integrating-factor diffusion'
        endif
        if(reg_on) write(budget_unit, '(a)') '# reg_on: 21:eps_reg(=int dE/dU.F^-1(M R)) ' &
                                //'22:dMdt_reg(=int D F^-1(M R_lnD)); R: regularization terms, included in 4 and 8'
        if(driven) then
          if(reg_on) then
            write(budget_unit, '(a)') '# driven: 23:eps_force_direct 24:work_force 25:int fx 26:int fy 27:int fz'
          else
            write(budget_unit, '(a)') '# driven: 21:eps_force_direct 22:work_force 23:int fx 24:int fy 25:int fz'
          endif
          write(budget_unit, '(a)') '# force rates use F^-1(M_mom f): eps_force_direct=int E_S.f, ' &
                                   //'work_force=int v.f; 8 already includes force and RJD (do not add them twice)'
        endif
        if(density_split_mode) then
          nbase = 20
          if(reg_on) nbase = nbase + 2
          if(driven) nbase = nbase + 5
          write(budget_unit, '(a,i0,a,i0,a)') '# split_D: ', nbase + 1, ':dMdt_density_correction ', &
              nbase + 2, ':eps_density_correction (included in 4/8/10; do not add twice)'
          write(budget_unit, '(a)') '# 5/11 retain log integrating-factor diffusion; sum IF and correction ' &
                                   //'to obtain the new semidiscrete diffusion; err_M/err_t are finite-step residuals'
        endif
      endif

      if(reg_on) then
        call open_output_file (reg_unit, 'reg.dat')
        write(reg_unit, '(a)') '# 1:t 2:dt 3:dt_reg(=cfl_reg/(reg_C2 Delta K2max)) 4:max nu/(reg_C2 Delta) ' &
                             //'5:fraction of the points with nu > 0 6:max|R_lnD| (stage 1 of each step)'
      endif
    endif

  end subroutine init_work_fields


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Nonlinear terms of the stage istage
!!          (1-3) into exp_terms (unfiltered), with
!!          the monitors and the CFL at istage <= 1.
!!          istage = 0: monitors and output only.
!-----------------------------------------------!
  subroutine get_nonlinear_terms(u, istage, measure_only)
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use grid, only: nlx, nly, nlz, dlx, dly, dlz
    use grid, only: ikx_st, iky_st, ikz_st, ikx_en, iky_en, ikz_en
    use grid, only: ilx_st, ily_st, ilz_st, ilx_en, ily_en, ilz_en
    use params, only: zi, theta, rec_tol, rec_maxit, debug_nan_step, budget, write_intvl_cons
    use params, only: filter_lnD, filter_mom, filter_mag
    use params, only: reg_on
    use dealias, only: filter
    use mp, only: proc0, sum_allreduce
    use time, only: cfl, dt, tt, reset_dt
    use time_stamp, only: put_time_stamp, timer_nonlinear_terms, timer_fft
    use advance_common, only: dt_adjust_while_running
    use srmhd_util, only: kx_d, ky_d, kz_d, active_x, active_y, active_z
    use srmhd_util, only: is_nonfinite, abort_run, tmr_on, tmr_off, itmr_rec, itmr_q, itmr_diag
    use srmhd_recovery, only: eos_enthalpy, recover_point, drho_dU_point, rec_ok
    use srmhd_reg, only: reg_rhs, dt_reg, reg_active, reg_terms, reg_nu_max, reg_frac, reg_rlnd_max
    use force, only: driven, fmx, fmy, fmz
    implicit none
    complex(r8), intent(in) :: u(ikx_st:ikx_en, ikz_st:ikz_en, iky_st:iky_en, nfields)
    integer, intent(in) :: istage
    logical, optional, intent(in) :: measure_only
    real(r8) :: h, rn, dV, dt_adv, dt_cfl, divb_err(2), sums(4)
    real(r8) :: Dp, rhop, Wp, yp, resp, vv(3), Sv(3), Bv(3), Ev(3), Zp, ptot
    real(r8) :: rD, rS(3), rB(3), num, den, qp
    real(r8) :: lfilt, mfilt, bfilt, kxd, kyd, kzd
    complex(r8) :: fk(nf), nlS(3), nlB(3)
    integer :: i, j, k, n, nitp, stp, nfail
    logical :: first, do_write, measures, at_boundary

    if (proc0) call put_time_stamp(timer_nonlinear_terms)

    h  = eos_enthalpy(theta)
    rn = 1.d0/(dble(nlx)*dble(nly)*dble(nlz))
    dV = dlx*dly*dlz
    first = istage == 1 .and. istep_adv == 0
    measures = .false.
    if(present(measure_only)) measures = measure_only
    at_boundary = istage <= 1
    if(density_strang_active .and. istage == 1) at_boundary = measures

    ! 1. State in real space (w is a copy: btran destroys its input)
    w = u
    if (proc0) call put_time_stamp(timer_fft)
    do n = 1, nfields
      ! for some reason c2r_many doesn't work at Fugaku
      call p3dfft_btran_c2r(w(:,:,:,n), w_r(:,:,:,n), 'tff')
    enddo
    if (proc0) call put_time_stamp(timer_fft)

    ! test of the abort path
    if(istage == 1 .and. istep_adv == debug_nan_step .and. proc0) then
      print '(" SRMHD_COMP_ISOTH: debug_nan_step: NaN injected into sx at step ", i10)', istep_adv + 1
      w_r(ily_st, ilz_st, ilx_st, isx) = ieee_value(1.d0, ieee_quiet_nan)
    endif

    call check_state(istage)

    ! 2. Recovery (D, S, B) -> (rho, v, W) at every point; no floor and no clipping
    call tmr_on(itmr_rec)
    !$omp parallel do private(j, k, Dp, Sv, Bv, rhop, vv, Wp, yp, nitp, resp, stp) schedule(static)
    do i = ilx_st, ilx_en
      do k = ilz_st, ilz_en
        do j = ily_st, ily_en
          Dp = exp(w_r(j,k,i,ilnD))
          Sv = w_r(j,k,i,isx:isz)
          Bv = w_r(j,k,i,ibx:ibz)
          call recover_point(h, rec_tol, rec_maxit, Dp, Sv, Bv, rhop, vv, Wp, yp, nitp, resp, stp)
          D_r  (j,k,i) = Dp
          rho_r(j,k,i) = rhop
          vx_r (j,k,i) = vv(1)
          vy_r (j,k,i) = vv(2)
          vz_r (j,k,i) = vv(3)
          lor_r  (j,k,i) = Wp
          y_r  (j,k,i) = yp
          res_r(j,k,i) = resp
          nit_r(j,k,i) = nitp
          st_r (j,k,i) = stp
        enddo
      enddo
    enddo
    !$omp end parallel do
    call tmr_off(itmr_rec)

    nfail = count(st_r /= rec_ok)
    call sum_allreduce(nfail)
    if(nfail > 0) call report_recovery_failures(istage, nfail)

    ! 3. Monitors of the state at tt (the budget of the previous step is closed here)
    if(at_boundary) then
      call get_monitor_sums(mon_pre, ext_pre)
      if(.not. mass0_set) then
        mass0 = mon_pre(imon_M)
        mass0_set = .true.
      endif
      if(bgt_pending) call write_budget(mon_pre)
      mon_n = mon_pre
    endif

    ! 4. CFL from the bound |lambda_d| <= 1 of the characteristic speeds
    if(istage == 1 .and. at_boundary) then
      ! When the file 'dt_adjust' including a float number is created,
      ! dt will be manually adjusted to that value while running.
      call dt_adjust_while_running()

      dt_adv = 0.d0
      if(active_x) dt_adv = dt_adv + 1.d0/dlx
      if(active_y) dt_adv = dt_adv + 1.d0/dly
      if(active_z) dt_adv = dt_adv + 1.d0/dlz
      dt_adv = cfl/dt_adv

      dt_cfl = dt_adv
      if(reg_on) dt_cfl = min(dt_adv, dt_reg) ! v2: explicit limit of the regularization
      if(is_nonfinite(dt_cfl) .or. .not. (dt_cfl > 0.d0)) call abort_run('get_nonlinear_terms: invalid dt_cfl')

      call reset_dt(dt_cfl, counter)
      n = 0
      do while(dt_cfl < dt .and. n < 100)
        call reset_dt(dt_cfl, counter)
        n = n + 1
      enddo
      if(dt_cfl < dt) call abort_run('get_nonlinear_terms: dt could not be reduced below dt_cfl (check reset_method)')

      if(proc0) then
        write (unit=cfl_unit, fmt="(100es26.17e3)") tt, dt, dt_adv, ext_pre(5), ext_pre(6), ext_pre(7), &
                                                  mon_pre(imon_nit)
        call flush(cfl_unit)
      endif
    endif

    ! 5. Output of the state at tt
    if(at_boundary .and. cons_on) then
      if(cons_every) then
        do_write = .true.
      else
        do_write = first .or. istage == 0
        if(.not. do_write) do_write = write_due(write_intvl_cons)
      endif
      if(do_write) then
        call tmr_on(itmr_diag)
        call get_divb_err(u, divb_err)
        if(proc0) then
          write (unit=cons_unit, fmt="(100es26.17e3)") tt, dt, mon_pre(imon_M), &
                (mon_pre(imon_M) - mass0)/mass0, mon_pre(imon_px:imon_u2), &
                -ext_pre(2), ext_pre(1), -ext_pre(4), ext_pre(3), ext_pre(5), ext_pre(6), ext_pre(7), &
                mon_pre(imon_nit), divb_err
          call flush(cons_unit)
        endif
        call tmr_off(itmr_diag)
      endif
    endif

    if(istage == 0 .or. measures) then
      if (proc0) call put_time_stamp(timer_nonlinear_terms)
      return
    endif

    ! 6. Fluxes in real space
    !$omp parallel do private(j, k, Dp, rhop, Wp, vv, Bv, Ev, Zp, ptot) schedule(static)
    do i = ilx_st, ilx_en
      do k = ilz_st, ilz_en
        do j = ily_st, ily_en
          Dp   = D_r  (j,k,i)
          rhop = rho_r(j,k,i)
          Wp   = lor_r  (j,k,i)
          vv   = (/vx_r(j,k,i), vy_r(j,k,i), vz_r(j,k,i)/)
          Bv   = w_r(j,k,i,ibx:ibz)
          Zp   = h*Dp*Wp
          ! E = -v x B = B x v
          Ev(1) = Bv(2)*vv(3) - Bv(3)*vv(2)
          Ev(2) = Bv(3)*vv(1) - Bv(1)*vv(3)
          Ev(3) = Bv(1)*vv(2) - Bv(2)*vv(1)
          ptot = theta*rhop + 0.5d0*(Ev(1)**2 + Ev(2)**2 + Ev(3)**2 + Bv(1)**2 + Bv(2)**2 + Bv(3)**2)

          f_r(j,k,i,if_dvx) = Dp*vv(1)
          f_r(j,k,i,if_dvy) = Dp*vv(2)
          f_r(j,k,i,if_dvz) = Dp*vv(3)
          f_r(j,k,i,if_rho) = rhop

          f_r(j,k,i,if_txx) = Zp*vv(1)*vv(1) - Ev(1)*Ev(1) - Bv(1)*Bv(1) + ptot
          f_r(j,k,i,if_txy) = Zp*vv(1)*vv(2) - Ev(1)*Ev(2) - Bv(1)*Bv(2)
          f_r(j,k,i,if_txz) = Zp*vv(1)*vv(3) - Ev(1)*Ev(3) - Bv(1)*Bv(3)
          f_r(j,k,i,if_tyy) = Zp*vv(2)*vv(2) - Ev(2)*Ev(2) - Bv(2)*Bv(2) + ptot
          f_r(j,k,i,if_tyz) = Zp*vv(2)*vv(3) - Ev(2)*Ev(3) - Bv(2)*Bv(3)
          f_r(j,k,i,if_tzz) = Zp*vv(3)*vv(3) - Ev(3)*Ev(3) - Bv(3)*Bv(3) + ptot

          f_r(j,k,i,if_ex) = Ev(1)
          f_r(j,k,i,if_ey) = Ev(2)
          f_r(j,k,i,if_ez) = Ev(3)
        enddo
      enddo
    enddo
    !$omp end parallel do

    if (proc0) call put_time_stamp(timer_fft)
    do n = 1, nf
      call p3dfft_ftran_r2c(f_r(:,:,:,n), f(:,:,:,n), 'fft')
    enddo
    if (proc0) call put_time_stamp(timer_fft)

    ! 7. Divergences and curl in Fourier space: exp_terms of S and B (unfiltered) and the filtered
    !    derivatives for the closure (filter of the equation each enters: ln D, S (also grad rho), B)
    !$omp parallel do private(i, k, lfilt, mfilt, bfilt, kxd, kyd, kzd, fk, nlS, nlB) schedule(static)
    do j = iky_st, iky_en
      do k = ikz_st, ikz_en
        do i = ikx_st, ikx_en
          lfilt = merge(filter(i,k,j), 1.d0, filter_lnD)
          mfilt = merge(filter(i,k,j), 1.d0, filter_mom)
          bfilt = merge(filter(i,k,j), 1.d0, filter_mag)
          kxd = kx_d(i)
          kyd = ky_d(j)
          kzd = kz_d(k)
          fk = f(i,k,j,:)*rn

          nlS(1) = -zi*(kxd*fk(if_txx) + kyd*fk(if_txy) + kzd*fk(if_txz))
          nlS(2) = -zi*(kxd*fk(if_txy) + kyd*fk(if_tyy) + kzd*fk(if_tyz))
          nlS(3) = -zi*(kxd*fk(if_txz) + kyd*fk(if_tyz) + kzd*fk(if_tzz))

          ! Add before forming R for the closure: the isothermal heat bath
          ! must respond to momentum forcing as well as to the fluxes.
          if(driven) then
            nlS(1) = nlS(1) + fmx(i,k,j)
            nlS(2) = nlS(2) + fmy(i,k,j)
            nlS(3) = nlS(3) + fmz(i,k,j)
          endif

          nlB(1) = -zi*(kyd*fk(if_ez) - kzd*fk(if_ey))
          nlB(2) = -zi*(kzd*fk(if_ex) - kxd*fk(if_ez))
          nlB(3) = -zi*(kxd*fk(if_ey) - kyd*fk(if_ex))

          exp_terms(i,k,j,isx:isz) = nlS
          exp_terms(i,k,j,ibx:ibz) = nlB

          g(i,k,j,ig_ddv) = zi*(kxd*fk(if_dvx) + kyd*fk(if_dvy) + kzd*fk(if_dvz))*lfilt
          g(i,k,j,ig_grx) = zi*kxd*fk(if_rho)*mfilt
          g(i,k,j,ig_gry) = zi*kyd*fk(if_rho)*mfilt
          g(i,k,j,ig_grz) = zi*kzd*fk(if_rho)*mfilt
          g(i,k,j,ig_rx:ig_rz)   = nlS*mfilt
          g(i,k,j,ig_bdx:ig_bdz) = nlB*bfilt
        enddo
      enddo
    enddo
    !$omp end parallel do

    if (proc0) call put_time_stamp(timer_fft)
    do n = 1, ng
      call p3dfft_btran_c2r(g(:,:,:,n), g_r(:,:,:,n), 'tff')
    enddo
    if (proc0) call put_time_stamp(timer_fft)

    ! 8. Closure of q (comoving heat bath) and the real-space right-hand sides
    call tmr_on(itmr_q)
    !$omp parallel do private(j, k, Dp, rhop, Wp, vv, Bv, rD, rS, rB, num, den, qp) schedule(static)
    do i = ilx_st, ilx_en
      do k = ilz_st, ilz_en
        do j = ily_st, ily_en
          Dp   = D_r  (j,k,i)
          rhop = rho_r(j,k,i)
          Wp   = lor_r  (j,k,i)
          vv   = (/vx_r(j,k,i), vy_r(j,k,i), vz_r(j,k,i)/)
          Bv   = w_r(j,k,i,ibx:ibz)
          call drho_dU_point(h, rhop, vv, Bv, Wp, rD, rS, rB)
          num = -rD*g_r(j,k,i,ig_ddv) &
                + rS(1)*g_r(j,k,i,ig_rx ) + rS(2)*g_r(j,k,i,ig_ry ) + rS(3)*g_r(j,k,i,ig_rz ) &
                + rB(1)*g_r(j,k,i,ig_bdx) + rB(2)*g_r(j,k,i,ig_bdy) + rB(3)*g_r(j,k,i,ig_bdz) &
                + vv(1)*g_r(j,k,i,ig_grx) + vv(2)*g_r(j,k,i,ig_gry) + vv(3)*g_r(j,k,i,ig_grz)
          den = 1.d0 + theta*Wp*Wp*(vv(1)*rS(1) + vv(2)*rS(2) + vv(3)*rS(3))
          qp  = -theta*Wp*num/den
          den_r(j,k,i) = den
          q_r  (j,k,i) = qp

          rhs_r(j,k,i,1) = -g_r(j,k,i,ig_ddv)/Dp
          rhs_r(j,k,i,2) = qp*Wp*vv(1)
          rhs_r(j,k,i,3) = qp*Wp*vv(2)
          rhs_r(j,k,i,4) = qp*Wp*vv(3)
        enddo
      enddo
    enddo
    !$omp end parallel do
    call tmr_off(itmr_q)

    nfail = count(.not. (den_r > 0.d0) .or. is_nonfinite(q_r))
    call sum_allreduce(nfail)
    if(nfail > 0) call report_closure_failures(istage, nfail)

    if (proc0) call put_time_stamp(timer_fft)
    do n = 1, 4
      call p3dfft_ftran_r2c(rhs_r(:,:,:,n), f(:,:,:,n), 'fft')
    enddo
    if (proc0) call put_time_stamp(timer_fft)

    !$omp parallel do private(i, k) schedule(static)
    do j = iky_st, iky_en
      do k = ikz_st, ikz_en
        do i = ikx_st, ikx_en
          exp_terms(i,k,j,ilnD) = f(i,k,j,1)*rn
          exp_terms(i,k,j,isx)  = exp_terms(i,k,j,isx) + f(i,k,j,2)*rn
          exp_terms(i,k,j,isy)  = exp_terms(i,k,j,isy) + f(i,k,j,3)*rn
          exp_terms(i,k,j,isz)  = exp_terms(i,k,j,isz) + f(i,k,j,4)*rn
        enddo
      enddo
    enddo
    !$omp end parallel do

    ! 8b. v2: regularization terms (after the closure, so q is from the v1 terms only); nu from rho_r
    !     of this stage. reg.dat: one line per step at stage 1
    if(reg_on) then
      call reg_rhs(u, rho_r, D_r, istage == 1)
      if(reg_active) then
        !$omp parallel do private(i, k, n) schedule(static)
        do j = iky_st, iky_en
          do n = 1, nfields
            do k = ikz_st, ikz_en
              do i = ikx_st, ikx_en
                exp_terms(i,k,j,n) = exp_terms(i,k,j,n) + reg_terms(i,k,j,n)
              enddo
            enddo
          enddo
        enddo
        !$omp end parallel do
      endif
      if(istage == 1 .and. proc0) then
        write (unit=reg_unit, fmt="(100es26.17e3)") tt, dt, dt_reg, reg_nu_max, reg_frac, reg_rlnd_max
        call flush(reg_unit)
      endif
    endif

    ! 8c. Numerical density correction only, after the ideal heat-bath closure and RJD.
    ! The IF still contains L(ln D); adding L(D)/D again would double count it.
    if(density_split_active) call add_density_diffusion_correction(u, istage)

    ! 9. Exchange with the heat bath: int q W and int q W v (for budget.dat)
    if(budget) then
      sums(1) = sum(q_r*lor_r)
      sums(2) = sum(q_r*lor_r*vx_r)
      sums(3) = sum(q_r*lor_r*vy_r)
      sums(4) = sum(q_r*lor_r*vz_r)
      call sum_allreduce(sums)
      qW_int  = sums(1)*dV
      qWv_int = sums(2:4)*dV
    endif

    if (proc0) call put_time_stamp(timer_nonlinear_terms)

  end subroutine get_nonlinear_terms


  subroutine density_half_step(u, duration, half)
    use grid, only: nlx, nly, nlz, kx, ky, kz, k2_max
    use grid, only: ikx_st, ikx_en, iky_st, iky_en, ikz_st, ikz_en
    use mp, only: proc0, sum_allreduce
    use time_stamp, only: put_time_stamp, timer_fft
    use srmhd_util, only: abort_run, is_nonfinite
    implicit none
    complex(r8), intent(inout) :: u(ikx_st:ikx_en, ikz_st:ikz_en, iky_st:iky_en, nfields)
    real(r8), intent(in) :: duration
    integer, intent(in) :: half
    real(r8) :: rn, k2r, attenuation
    integer :: i, j, k, nfail

    ! The immediately preceding recovery supplies D and its real logarithm.
    ! Scratch flux planes may be reused here, including the destructive FFT inputs.
    rn = 1.d0/(dble(nlx)*dble(nly)*dble(nlz))
    f_r(:,:,:,1) = w_r(:,:,:,ilnD)
    g_r(:,:,:,1) = D_r
    if(proc0) call put_time_stamp(timer_fft)
    call p3dfft_ftran_r2c(f_r(:,:,:,1), f(:,:,:,1), 'fft')
    call p3dfft_ftran_r2c(g_r(:,:,:,1), g(:,:,:,1), 'fft')
    if(proc0) call put_time_stamp(timer_fft)
    !$omp parallel do private(i, k, k2r, attenuation) schedule(static)
    do j = iky_st, iky_en
      do k = ikz_st, ikz_en
        do i = ikx_st, ikx_en
          k2r = (kx(i)**2 + ky(j)**2 + kz(k)**2)/k2_max
          attenuation = exp(-duration*(strang_lmd*k2r + strang_lmd_h*k2r**strang_exponent))
          ! Keep the raw component invisible to the real inverse FFT.
          f(i,k,j,1) = attenuation*(u(i,k,j,ilnD) - rn*f(i,k,j,1))
          g(i,k,j,1) = attenuation*rn*g(i,k,j,1)
        enddo
      enddo
    enddo
    !$omp end parallel do
    if(proc0) call put_time_stamp(timer_fft)
    call p3dfft_btran_c2r(g(:,:,:,1), g_r(:,:,:,1), 'tff')
    if(proc0) call put_time_stamp(timer_fft)
    nfail = count(is_nonfinite(g_r(:,:,:,1)) .or. g_r(:,:,:,1) <= 0.d0)
    call sum_allreduce(nfail)
    if(nfail > 0) then
      if(proc0) write(*, '(a,i0,a,i0)') 'strang_D: nonpositive/nonfinite D in half ', half, ', points=', nfail
      call abort_run('strang_D: invalid exact density half step')
    endif
    g_r(:,:,:,1) = log(g_r(:,:,:,1))
    if(proc0) call put_time_stamp(timer_fft)
    call p3dfft_ftran_r2c(g_r(:,:,:,1), g(:,:,:,1), 'fft')
    if(proc0) call put_time_stamp(timer_fft)
    u(:,:,:,ilnD) = f(:,:,:,1) + rn*g(:,:,:,1)
  end subroutine density_half_step


!-----------------------------------------------!
!> Density-only numerical correction. L uses exactly the full-k symbol of the
!! log integrating factor, including Nyquist modes. No filter or mass repair.
!! f_r(:,:,:,1) and g_r(:,:,:,1) are scratch after the closure and RJD.
!-----------------------------------------------!
  subroutine add_density_diffusion_correction(u, istage)
    use grid, only: nlx, nly, nlz, kx, ky, kz, k2_max
    use grid, only: ikx_st, iky_st, ikz_st, ikx_en, iky_en, ikz_en
    use grid, only: ilx_st, ily_st, ilz_st, ilx_en, ily_en, ilz_en
    use mp, only: proc0, sum_allreduce
    use time_stamp, only: put_time_stamp, timer_fft
    use srmhd_util, only: is_nonfinite
    implicit none
    complex(r8), intent(in) :: u(ikx_st:ikx_en, ikz_st:ikz_en, iky_st:iky_en, nfields)
    integer, intent(in) :: istage
    real(r8) :: rn, k2r, rate
    integer :: i, j, k, nfail

    rn = 1.d0/(dble(nlx)*dble(nly)*dble(nlz))
    f_r(:,:,:,1) = D_r ! forward transform may overwrite its real input
    if(proc0) call put_time_stamp(timer_fft)
    call p3dfft_ftran_r2c(f_r(:,:,:,1), density_correction_k, 'fft')
    if(proc0) call put_time_stamp(timer_fft)
    !$omp parallel do private(i, k, k2r, rate) schedule(static)
    do j = iky_st, iky_en
      do k = ikz_st, ikz_en
        do i = ikx_st, ikx_en
          k2r = (kx(i)**2 + ky(j)**2 + kz(k)**2)/k2_max
          rate = dcoef(ilnD)*k2r + dcoef_h(ilnD)*k2r**dcoef_exp(ilnD)
          density_correction_k(i,k,j) = -rate*rn*density_correction_k(i,k,j)
        enddo
      enddo
    enddo
    !$omp end parallel do
    if(proc0) call put_time_stamp(timer_fft)
    call p3dfft_btran_c2r(density_correction_k, density_correction_r, 'tff')
    if(proc0) call put_time_stamp(timer_fft)

    !$omp parallel do private(i, k, k2r, rate) schedule(static)
    do j = iky_st, iky_en
      do k = ikz_st, ikz_en
        do i = ikx_st, ikx_en
          k2r = (kx(i)**2 + ky(j)**2 + kz(k)**2)/k2_max
          rate = dcoef(ilnD)*k2r + dcoef_h(ilnD)*k2r**dcoef_exp(ilnD)
          density_correction_k(i,k,j) = -rate*u(i,k,j,ilnD)
        enddo
      enddo
    enddo
    !$omp end parallel do
    if(proc0) call put_time_stamp(timer_fft)
    call p3dfft_btran_c2r(density_correction_k, g_r(:,:,:,1), 'tff')
    if(proc0) call put_time_stamp(timer_fft)

    !$omp parallel do private(j, k) schedule(static)
    do i = ilx_st, ilx_en
      do k = ilz_st, ilz_en
        do j = ily_st, ily_en
          density_correction_r(j,k,i) = density_correction_r(j,k,i)/D_r(j,k,i) - g_r(j,k,i,1)
        enddo
      enddo
    enddo
    !$omp end parallel do
    nfail = count(is_nonfinite(density_correction_r))
    call sum_allreduce(nfail)
    if(nfail > 0) call report_density_diffusion_failures(istage, nfail)

    f_r(:,:,:,1) = density_correction_r ! keep the real correction for failure diagnostics
    if(proc0) call put_time_stamp(timer_fft)
    call p3dfft_ftran_r2c(f_r(:,:,:,1), density_correction_k, 'fft')
    if(proc0) call put_time_stamp(timer_fft)
    density_correction_k = rn*density_correction_k
    exp_terms(:,:,:,ilnD) = exp_terms(:,:,:,ilnD) + density_correction_k

  end subroutine add_density_diffusion_correction


!-----------------------------------------------!
!> Record nonfinite corrections and stop; never replace a state or correction.
!-----------------------------------------------!
  subroutine report_density_diffusion_failures(istage, nfail_tot)
    use grid, only: xx, yy, zz
    use grid, only: ilx_st, ily_st, ilz_st, ilx_en, ily_en, ilz_en
    use mp, only: proc_id, barrier
    use time, only: tt
    use srmhd_util, only: abort_run, is_nonfinite
    implicit none
    integer, intent(in) :: istage, nfail_tot
    character(len=64) :: fn
    character(len=256) :: msg
    integer :: i, j, k, nloc, nw, ufail

    nloc = count(is_nonfinite(density_correction_r))
    if(nloc > 0) then
      write(fn, '("density_diffusion_fail_p", i6.6, ".dat")') proc_id
      open(newunit=ufail, file=trim(fn), status='replace', action='write')
      write(ufail, '(a)') '# step t stage ix iy iz x y z D lnD correction'
      nw = 0
      do i = ilx_st, ilx_en
        do k = ilz_st, ilz_en
          do j = ily_st, ily_en
            if(is_nonfinite(density_correction_r(j,k,i))) then
              nw = nw + 1
              if(nw <= 100) write(ufail, '(i10,es24.16,i4,3i7,6es24.16)') &
                  istep_adv + 1, tt, istage, i, j, k, xx(i), yy(j), zz(k), &
                  D_r(j,k,i), w_r(j,k,i,ilnD), density_correction_r(j,k,i)
            endif
          enddo
        enddo
      enddo
      write(ufail, '(a,i10)') '# failures on this rank: ', nloc
      close(ufail)
    endif
    call barrier
    write(msg, '(a,i12,a,i10,a,i2,a)') 'nonfinite density diffusion at ', nfail_tot, &
        ' points (step ', istep_adv + 1, ', stage ', istage, '); see density_diffusion_fail_p*.dat'
    call abort_run(trim(msg))

  end subroutine report_density_diffusion_failures


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Stop the run if the state in real space
!!          has a non-finite value or |ln D| >
!!          s_abort (exp(ln D) must stay finite).
!!          At most 20 points per rank are printed.
!-----------------------------------------------!
  subroutine check_state(istage)
    use grid, only: ilx_st, ily_st, ilz_st, ilx_en, ily_en, ilz_en
    use mp, only: proc_id
    use time, only: tt
    use params, only: s_abort
    use srmhd_util, only: is_nonfinite, abort_run
    implicit none
    integer, intent(in) :: istage
    character(len=5), parameter :: fname(nfields) = (/'lnD  ', 'sx   ', 'sy   ', 'sz   ', &
                                                     'bx   ', 'by   ', 'bz   '/)
    integer :: i, j, k, n, nbad
    logical :: bad

    if(.not. (any(is_nonfinite(w_r)) .or. any(abs(w_r(:,:,:,ilnD)) > s_abort))) return

    nbad = 0
    do n = 1, nfields
      do i = ilx_st, ilx_en
        do k = ilz_st, ilz_en
          do j = ily_st, ily_en
            bad = is_nonfinite(w_r(j,k,i,n))
            if(n == ilnD) bad = bad .or. abs(w_r(j,k,i,n)) > s_abort
            if(bad) then
              nbad = nbad + 1
              if(nbad <= 20) &
                write(*, '("[proc ", i6, "] invalid state at t = ", es24.16, ", step ", i10, ", stage ", i2, ": ", a, &
                          &"(ix, iy, iz) = (", i8, ",", i8, ",", i8, ") = ", es24.16)') &
                      proc_id, tt, istep_adv + 1, istage, trim(fname(n)), i, j, k, w_r(j,k,i,n)
            endif
          enddo
        enddo
      enddo
    enddo
    write(*, '("[proc ", i6, "] ", i10, " invalid values on this rank (at most 20 printed)")') proc_id, nbad
    flush(6)
    call abort_run('non-finite value or |ln D| > s_abort')

  end subroutine check_state


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Report the failures of the recovery
!!          (position, U, residual, iterations) on
!!          stdout and in recovery_fail_p<rank>.dat
!!          (at most 100 lines per rank) and stop
!-----------------------------------------------!
  subroutine report_recovery_failures(istage, nfail_tot)
    use grid, only: xx, yy, zz
    use grid, only: ilx_st, ily_st, ilz_st, ilx_en, ily_en, ilz_en
    use mp, only: proc_id, barrier
    use time, only: tt
    use srmhd_util, only: abort_run
    use srmhd_recovery, only: rec_ok, rec_failure_line
    implicit none
    integer, intent(in) :: istage, nfail_tot
    character(len=512) :: line
    character(len=64) :: fn
    character(len=256) :: msg
    integer :: i, j, k, nloc, nw, ufail

    nloc = count(st_r /= rec_ok)
    if(nloc > 0) then
      write(fn, '("recovery_fail_p", i6.6, ".dat")') proc_id
      open(newunit=ufail, file=trim(fn), status='replace', action='write')
      write(ufail, '(a)') '# step t ix iy iz x y z status nit res D Sx Sy Sz Bx By Bz y(=W^2-1 at the end)'
      nw = 0
      do i = ilx_st, ilx_en
        do k = ilz_st, ilz_en
          do j = ily_st, ily_en
            if(st_r(j,k,i) /= rec_ok) then
              nw = nw + 1
              if(nw <= 100) then
                line = rec_failure_line(istep_adv + 1, tt, i, j, k, xx(i), yy(j), zz(k), st_r(j,k,i), &
                                        nit_r(j,k,i), res_r(j,k,i), D_r(j,k,i), w_r(j,k,i,isx:isz), &
                                        w_r(j,k,i,ibx:ibz), y_r(j,k,i))
                write(*, '("[proc ", i6, "] recovery failure (stage ", i2, "): ", a)') proc_id, istage, trim(line)
                write(ufail, '(a)') trim(line)
              endif
            endif
          enddo
        enddo
      enddo
      write(ufail, '("# ", i10, " failures on this rank (at most 100 listed)")') nloc
      close(ufail)
      flush(6)
    endif
    call barrier
    write(msg, '("recovery failed at ", i12, " points (step ", i10, ", stage ", i2, "); see recovery_fail_p*.dat")') &
          nfail_tot, istep_adv + 1, istage
    call abort_run(trim(msg))

  end subroutine report_recovery_failures


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Report the points where the closure of
!!          q has a non-positive denominator or a
!!          non-finite q (at most 100 per rank in
!!          closure_fail_p<rank>.dat) and stop
!-----------------------------------------------!
  subroutine report_closure_failures(istage, nfail_tot)
    use grid, only: xx, yy, zz
    use grid, only: ilx_st, ily_st, ilz_st, ilx_en, ily_en, ilz_en
    use mp, only: proc_id, barrier
    use time, only: tt
    use srmhd_util, only: abort_run, is_nonfinite
    implicit none
    integer, intent(in) :: istage, nfail_tot
    character(len=64) :: fn
    character(len=256) :: msg
    integer :: i, j, k, nloc, nw, ufail
    logical :: bad

    nloc = count(.not. (den_r > 0.d0) .or. is_nonfinite(q_r))
    if(nloc > 0) then
      write(fn, '("closure_fail_p", i6.6, ".dat")') proc_id
      open(newunit=ufail, file=trim(fn), status='replace', action='write')
      write(ufail, '(a)') '# step t ix iy iz x y z den(=1+Theta W^2 v.rho_S) q D rho W |v|'
      nw = 0
      do i = ilx_st, ilx_en
        do k = ilz_st, ilz_en
          do j = ily_st, ily_en
            bad = .not. (den_r(j,k,i) > 0.d0) .or. is_nonfinite(q_r(j,k,i))
            if(bad) then
              nw = nw + 1
              if(nw <= 100) then
                write(ufail, '(i10, es24.16, 3i7, 9es24.16)') istep_adv + 1, tt, i, j, k, xx(i), yy(j), zz(k), &
                      den_r(j,k,i), q_r(j,k,i), D_r(j,k,i), rho_r(j,k,i), lor_r(j,k,i), &
                      sqrt(vx_r(j,k,i)**2 + vy_r(j,k,i)**2 + vz_r(j,k,i)**2)
                if(nw <= 10) &
                  write(*, '("[proc ", i6, "] closure failure (stage ", i2, ") at (ix, iy, iz) = (", 3i7, &
                            &"): den = ", es24.16, ", q = ", es24.16)') proc_id, istage, i, j, k, &
                        den_r(j,k,i), q_r(j,k,i)
              endif
            endif
          enddo
        enddo
      enddo
      write(ufail, '("# ", i10, " failures on this rank (at most 100 listed)")') nloc
      close(ufail)
      flush(6)
    endif
    call barrier
    write(msg, '("closure of q failed at ", i12, " points (step ", i10, ", stage ", i2, "); see closure_fail_p*.dat")') &
          nfail_tot, istep_adv + 1, istage
    call abort_run(trim(msg))

  end subroutine report_closure_failures


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Integrals and extrema of the state in
!!          real space (after the recovery)
!-----------------------------------------------!
  subroutine get_monitor_sums(mon, ext)
    use grid, only: nlx, nly, nlz, dlx, dly, dlz
    use grid, only: ilx_st, ily_st, ilz_st, ilx_en, ily_en, ilz_en
    use params, only: theta
    use mp, only: sum_allreduce, max_allreduce
    use srmhd_recovery, only: eos_enthalpy, energy_point
    implicit none
    real(r8), intent(out) :: mon(nmon), ext(nexm)
    real(r8) :: sm(16), h, ncell, dV, Dp, Wp, rhop, vv(3), Sv(3), Bv(3), v2, B2, vB
    real(r8) :: B_line(3), B_plane(3)
    integer :: i, j, k

    h = eos_enthalpy(theta)
    sm  = 0.d0
    ext = -huge(1.d0)

    !$omp parallel do private(j, k, Dp, Wp, rhop, vv, Sv, Bv, v2, B2, vB, B_line, B_plane) &
    !$omp reduction(+:sm) reduction(max:ext) schedule(static)
    do i = ilx_st, ilx_en
      B_plane = 0.d0
      do k = ilz_st, ilz_en
        B_line = 0.d0
        do j = ily_st, ily_en
          Dp   = D_r  (j,k,i)
          Wp   = lor_r  (j,k,i)
          rhop = rho_r(j,k,i)
          vv   = (/vx_r(j,k,i), vy_r(j,k,i), vz_r(j,k,i)/)
          Sv   = w_r(j,k,i,isx:isz)
          Bv   = w_r(j,k,i,ibx:ibz)
          v2 = vv(1)**2 + vv(2)**2 + vv(3)**2
          B2 = Bv(1)**2 + Bv(2)**2 + Bv(3)**2
          vB = vv(1)*Bv(1) + vv(2)*Bv(2) + vv(3)*Bv(3)

          sm(1)     = sm(1) + Dp
          sm(2:4)   = sm(2:4) + Sv
          sm(5)     = sm(5) + energy_point(theta, Dp, Sv, Bv, Wp)
          sm(6)     = sm(6) + Dp*(h*Wp - 1.d0 - theta/Wp)
          sm(7)     = sm(7) + 0.5d0*(B2*v2 - vB*vB)
          sm(8)     = sm(8) + 0.5d0*B2
          sm(9)     = sm(9) + rhop
          sm(10)    = sm(10) + B2/(Wp*Wp) + vB*vB
          sm(11)    = sm(11) + v2
          sm(12)    = sm(12) + Wp*Wp*v2
          ! Sum by line and plane to limit roundoff in EBm before forming
          ! the difference EdB = EB - EBm.
          B_line    = B_line + Bv
          sm(16)    = sm(16) + dble(nit_r(j,k,i))

          ext(1) = max(ext(1),  rhop)
          ext(2) = max(ext(2), -rhop)
          ext(3) = max(ext(3),  Dp)
          ext(4) = max(ext(4), -Dp)
          ext(5) = max(ext(5),  Wp)
          ext(6) = max(ext(6),  sqrt(v2))
          ext(7) = max(ext(7),  dble(nit_r(j,k,i)))
        enddo
        B_plane = B_plane + B_line
      enddo
      sm(13:15) = sm(13:15) + B_plane
    enddo
    !$omp end parallel do

    call sum_allreduce(sm)
    call max_allreduce(ext)

    ncell = dble(nlx)*dble(nly)*dble(nlz)
    dV    = dlx*dly*dlz
    mon(imon_M)           = sm(1)*dV
    mon(imon_px:imon_pz)  = sm(2:4)*dV
    mon(imon_E)           = sm(5)*dV
    mon(imon_Efl)         = sm(6)*dV
    mon(imon_EE)          = sm(7)*dV
    mon(imon_EB)          = sm(8)*dV
    mon(imon_EBm)         = 0.5d0*dV*(sm(13)**2 + sm(14)**2 + sm(15)**2)/ncell ! V |<B>|^2/2
    mon(imon_EdB)         = mon(imon_EB) - mon(imon_EBm)
    mon(imon_rho)         = sm(9)*dV
    mon(imon_b2)          = sm(10)*dV
    mon(imon_v2)          = sm(11)*dV
    mon(imon_u2)          = sm(12)*dV
    mon(imon_nit)         = sm(16)/ncell

  end subroutine get_monitor_sums


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   True if a multiple of intvl lies in
!!          (tt, tt + dt] (copied from the parent)
!-----------------------------------------------!
  logical function write_due(intvl)
    use time, only: tt, dt
    implicit none
    real(r8), intent(in) :: intvl
    integer, parameter :: i16 = selected_int_kind(16)

    write_due = floor(tt/intvl, i16) /= floor((tt + dt)/intvl, i16)

  end function write_due


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Pack the fields into u and back
!-----------------------------------------------!
  subroutine pack_state(u)
    use fields, only: lnD, sx, sy, sz, bx, by, bz
    implicit none
    complex(r8), intent(inout) :: u(:,:,:,:)

    u(:,:,:,ilnD) = lnD
    u(:,:,:,isx ) = sx
    u(:,:,:,isy ) = sy
    u(:,:,:,isz ) = sz
    u(:,:,:,ibx ) = bx
    u(:,:,:,iby ) = by
    u(:,:,:,ibz ) = bz

  end subroutine pack_state

  subroutine unpack_state(u)
    use fields, only: lnD, sx, sy, sz, bx, by, bz
    implicit none
    complex(r8), intent(in) :: u(:,:,:,:)

    lnD = u(:,:,:,ilnD)
    sx  = u(:,:,:,isx )
    sy  = u(:,:,:,isy )
    sz  = u(:,:,:,isz )
    bx  = u(:,:,:,ibx )
    by  = u(:,:,:,iby )
    bz  = u(:,:,:,ibz )

  end subroutine unpack_state


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Dealiasing filter on the fields with
!!          filt_on (filter_lnD, filter_mom,
!!          filter_mag)
!-----------------------------------------------!
  subroutine apply_filter(u)
    use grid, only: ikx_st, iky_st, ikz_st, ikx_en, iky_en, ikz_en
    use dealias, only: filter
    implicit none
    complex(r8), intent(inout) :: u(ikx_st:ikx_en, ikz_st:ikz_en, iky_st:iky_en, nfields)
    integer :: i, j, k, n

    do n = 1, nfields
      if(.not. filt_on(n)) cycle
      !$omp parallel do private(i, k) schedule(static)
      do j = iky_st, iky_en
        do k = ikz_st, ikz_en
          do i = ikx_st, ikx_en
            u(i,k,j,n) = u(i,k,j,n)*filter(i,k,j)
          enddo
        enddo
      enddo
      !$omp end parallel do
    enddo

  end subroutine apply_filter


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Time integral of the linear damping
!!          rate (integrating factor; no shear)
!-----------------------------------------------!
  subroutine get_imp_terms_tintg(imp_terms_tintg, t, kx, ky, kz, coeff, coeff_h, nexp)
    use grid, only: k2_max
    implicit none
    real(r8), intent(out) :: imp_terms_tintg
    real(r8), intent(in) :: t, kx, ky, kz, coeff, coeff_h
    integer, intent(in) :: nexp

    imp_terms_tintg = -(coeff*((kx**2 + ky**2 + kz**2)/k2_max) + coeff_h*((kx**2 + ky**2 + kz**2)/k2_max)**nexp)*t

  end subroutine get_imp_terms_tintg


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Budget of the stage istage: the rates of
!!          M and E of the semi-discrete system,
!!          dX/dt_N = sum dV X_U . F^-1(M exp_terms),
!!          the exchange with the heat bath and the
!!          integrating-factor diffusion. Called
!!          after get_nonlinear_terms of the stage
!!          (uses the primitives and w_r of it).
!-----------------------------------------------!
  subroutine stage_budget(istage, u)
    use grid, only: kx, ky, kz, k2_max, dlx, dly, dlz
    use grid, only: ikx_st, iky_st, ikz_st, ikx_en, iky_en, ikz_en
    use grid, only: ilx_st, ily_st, ilz_st, ilx_en, ily_en, ilz_en
    use params, only: theta, reg_on
    use dealias, only: filter
    use mp, only: proc0, sum_allreduce
    use time, only: tt, dt
    use time_stamp, only: put_time_stamp, timer_fft
    use srmhd_recovery, only: dE_dU_point
    use srmhd_reg, only: reg_active, reg_r, reg_real_terms
    use force, only: driven, fmx, fmy, fmz
    implicit none
    integer, intent(in) :: istage
    complex(r8), intent(in) :: u(ikx_st:ikx_en, ikz_st:ikz_en, iky_st:iky_en, nfields)
    real(r8) :: loc(nbgt), sm(4), sr(2), sf(5), density_rates(2)
    real(r8) :: k2r, ff, Dp, Wp, rhop, vv(3), Bv(3), eD, eS(3), eB(3)
    integer :: i, j, k, n

    ! dU/dt_N = F^-1(M exp_terms) into g_r(:,:,:,1:7) (g is free after get_nonlinear_terms)
    !$omp parallel do private(i, k, n, ff) schedule(static)
    do j = iky_st, iky_en
      do k = ikz_st, ikz_en
        do i = ikx_st, ikx_en
          do n = 1, nfields
            ff = merge(filter(i,k,j), 1.d0, filt_on(n))
            g(i,k,j,n) = ff*exp_terms(i,k,j,n)
          enddo
        enddo
      enddo
    enddo
    !$omp end parallel do
    if (proc0) call put_time_stamp(timer_fft)
    do n = 1, nfields
      call p3dfft_btran_c2r(g(:,:,:,n), g_r(:,:,:,n), 'tff')
    enddo
    if (proc0) call put_time_stamp(timer_fft)

    ! dU/dt of the integrating factor, -lrate U, into f_r(:,:,:,1:7)
    if(dissip_on) then
      !$omp parallel do private(i, k, n, k2r) schedule(static)
      do j = iky_st, iky_en
        do k = ikz_st, ikz_en
          do i = ikx_st, ikx_en
            k2r = (kx(i)**2 + ky(j)**2 + kz(k)**2)/k2_max
            do n = 1, nfields
              f(i,k,j,n) = -(dcoef(n)*k2r + dcoef_h(n)*k2r**dcoef_exp(n))*u(i,k,j,n)
            enddo
          enddo
        enddo
      enddo
      !$omp end parallel do
      if (proc0) call put_time_stamp(timer_fft)
      do n = 1, nfields
        call p3dfft_btran_c2r(f(:,:,:,n), f_r(:,:,:,n), 'tff')
      enddo
      if (proc0) call put_time_stamp(timer_fft)
    endif

    sm = 0.d0
    !$omp parallel do private(j, k, Dp, Wp, rhop, vv, Bv, eD, eS, eB) reduction(+:sm) schedule(static)
    do i = ilx_st, ilx_en
      do k = ilz_st, ilz_en
        do j = ily_st, ily_en
          Dp   = D_r  (j,k,i)
          Wp   = lor_r  (j,k,i)
          rhop = rho_r(j,k,i)
          vv   = (/vx_r(j,k,i), vy_r(j,k,i), vz_r(j,k,i)/)
          Bv   = w_r(j,k,i,ibx:ibz)
          call dE_dU_point(theta, rhop, vv, Bv, Wp, eD, eS, eB)
          ! E_{ln D} = D E_D
          sm(1) = sm(1) + Dp*g_r(j,k,i,ilnD)
          sm(2) = sm(2) + Dp*eD*g_r(j,k,i,ilnD) &
                        + eS(1)*g_r(j,k,i,isx) + eS(2)*g_r(j,k,i,isy) + eS(3)*g_r(j,k,i,isz) &
                        + eB(1)*g_r(j,k,i,ibx) + eB(2)*g_r(j,k,i,iby) + eB(3)*g_r(j,k,i,ibz)
          if(dissip_on) then
            sm(3) = sm(3) + Dp*f_r(j,k,i,ilnD)
            sm(4) = sm(4) + Dp*eD*f_r(j,k,i,ilnD) &
                          + eS(1)*f_r(j,k,i,isx) + eS(2)*f_r(j,k,i,isy) + eS(3)*f_r(j,k,i,isz) &
                          + eB(1)*f_r(j,k,i,ibx) + eB(2)*f_r(j,k,i,iby) + eB(3)*f_r(j,k,i,ibz)
          endif
        enddo
      enddo
    enddo
    !$omp end parallel do
    call sum_allreduce(sm)
    sm = sm*dlx*dly*dlz

    loc(1)   = sm(1)    ! dM/dt_N
    loc(2)   = sm(3)    ! dM/dt of the diffusion of ln D
    loc(3)   = sm(2)    ! eps_N
    loc(4)   = qW_int   ! int q W
    loc(5)   = sm(4)    ! eps_diss
    loc(6:8) = qWv_int  ! int q W v

    ! v2: rates of the regularization terms alone, F^-1(M R) (a separate reduction, so that 1:8 are
    ! computed as without reg_on)
    loc(9:10) = 0.d0
    if(reg_on .and. reg_active) then
      if (proc0) call put_time_stamp(timer_fft)
      call reg_real_terms(filt_on)
      if (proc0) call put_time_stamp(timer_fft)
      sr = 0.d0
      !$omp parallel do private(j, k, Dp, Wp, rhop, vv, Bv, eD, eS, eB) reduction(+:sr) schedule(static)
      do i = ilx_st, ilx_en
        do k = ilz_st, ilz_en
          do j = ily_st, ily_en
            Dp   = D_r  (j,k,i)
            Wp   = lor_r  (j,k,i)
            rhop = rho_r(j,k,i)
            vv   = (/vx_r(j,k,i), vy_r(j,k,i), vz_r(j,k,i)/)
            Bv   = w_r(j,k,i,ibx:ibz)
            call dE_dU_point(theta, rhop, vv, Bv, Wp, eD, eS, eB)
            sr(1) = sr(1) + Dp*eD*reg_r(j,k,i,ilnD) &
                          + eS(1)*reg_r(j,k,i,isx) + eS(2)*reg_r(j,k,i,isy) + eS(3)*reg_r(j,k,i,isz) &
                          + eB(1)*reg_r(j,k,i,ibx) + eB(2)*reg_r(j,k,i,iby) + eB(3)*reg_r(j,k,i,ibz)
            sr(2) = sr(2) + Dp*reg_r(j,k,i,ilnD)
          enddo
        enddo
      enddo
      !$omp end parallel do
      call sum_allreduce(sr)
      sr = sr*dlx*dly*dlz
      loc(9)  = sr(1)   ! eps_reg
      loc(10) = sr(2)   ! dM/dt_reg
    endif

    loc(11:15) = 0.d0
    if(driven) then
      ! Three scratch planes remain after the old budget has been reduced.
      ! The same momentum mask enters the equation, closure and force work.
      !$omp parallel do private(i,k,ff) schedule(static)
      do j = iky_st, iky_en
        do k = ikz_st, ikz_en
          do i = ikx_st, ikx_en
            ff = merge(filter(i,k,j), 1.d0, filt_on(isx))
            g(i,k,j,8)  = ff*fmx(i,k,j)
            g(i,k,j,9)  = ff*fmy(i,k,j)
            g(i,k,j,10) = ff*fmz(i,k,j)
          enddo
        enddo
      enddo
      !$omp end parallel do
      if(proc0) call put_time_stamp(timer_fft)
      do n = 8, 10
        call p3dfft_btran_c2r(g(:,:,:,n), g_r(:,:,:,n), 'tff')
      enddo
      if(proc0) call put_time_stamp(timer_fft)
      sf = 0.d0
      !$omp parallel do private(j,k,Wp,rhop,vv,Bv,eD,eS,eB) reduction(+:sf) schedule(static)
      do i = ilx_st, ilx_en
        do k = ilz_st, ilz_en
          do j = ily_st, ily_en
            Wp = lor_r(j,k,i)
            rhop = rho_r(j,k,i)
            vv = (/vx_r(j,k,i), vy_r(j,k,i), vz_r(j,k,i)/)
            Bv = w_r(j,k,i,ibx:ibz)
            call dE_dU_point(theta, rhop, vv, Bv, Wp, eD, eS, eB)
            sf(1) = sf(1) + eS(1)*g_r(j,k,i,8) + eS(2)*g_r(j,k,i,9) + eS(3)*g_r(j,k,i,10)
            sf(2) = sf(2) + vv(1)*g_r(j,k,i,8) + vv(2)*g_r(j,k,i,9) + vv(3)*g_r(j,k,i,10)
            sf(3:5) = sf(3:5) + g_r(j,k,i,8:10)
          enddo
        enddo
      enddo
      !$omp end parallel do
      call sum_allreduce(sf)
      loc(11:15) = sf*dlx*dly*dlz
    endif

    if(istage == 1) then
      t_bgt  = tt
      dt_bgt = dt
    endif
    ! Retain the old ten-entry accumulation, including its undriven shape.
    bgt(1:10) = bgt(1:10) + b_rk(istage)*loc(1:10)
    if(driven) bgt(11:15) = bgt(11:15) + b_rk(istage)*loc(11:15)
    if(density_split_mode) then
      call density_diffusion_budget(density_rates)
      bgt_density = bgt_density + b_rk(istage)*density_rates
    endif
    if(istage == 3) bgt_pending = .true.

  end subroutine stage_budget


!-----------------------------------------------!
!> Budget the actual applied correction after its FFT roundtrip. It is already
!! in the nonlinear budget; these two diagnostics are not extra source terms.
!-----------------------------------------------!
  subroutine density_diffusion_budget(rates)
    use grid, only: dlx, dly, dlz
    use grid, only: ilx_st, ily_st, ilz_st, ilx_en, ily_en, ilz_en
    use params, only: theta
    use mp, only: proc0, sum_allreduce
    use time_stamp, only: put_time_stamp, timer_fft
    use srmhd_recovery, only: dE_dU_point
    implicit none
    real(r8), intent(out) :: rates(2)
    real(r8) :: Dp, Wp, rhop, vv(3), Bv(3), eD, eS(3), eB(3)
    integer :: i, j, k

    rates = 0.d0
    if(.not. density_split_active) return
    f(:,:,:,1) = density_correction_k ! btran destroys its input; keep the applied Fourier term intact
    if(proc0) call put_time_stamp(timer_fft)
    call p3dfft_btran_c2r(f(:,:,:,1), f_r(:,:,:,1), 'tff')
    if(proc0) call put_time_stamp(timer_fft)
    !$omp parallel do private(j, k, Dp, Wp, rhop, vv, Bv, eD, eS, eB) reduction(+:rates) schedule(static)
    do i = ilx_st, ilx_en
      do k = ilz_st, ilz_en
        do j = ily_st, ily_en
          Dp = D_r(j,k,i)
          Wp = lor_r(j,k,i)
          rhop = rho_r(j,k,i)
          vv = (/vx_r(j,k,i), vy_r(j,k,i), vz_r(j,k,i)/)
          Bv = w_r(j,k,i,ibx:ibz)
          call dE_dU_point(theta, rhop, vv, Bv, Wp, eD, eS, eB)
          rates(1) = rates(1) + Dp*f_r(j,k,i,1)
          rates(2) = rates(2) + Dp*eD*f_r(j,k,i,1)
        enddo
      enddo
    enddo
    !$omp end parallel do
    call sum_allreduce(rates)
    rates = rates*dlx*dly*dlz

  end subroutine density_diffusion_budget


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   One line of budget.dat for the step
!!          [t_bgt, t_bgt + dt_bgt], with the state
!!          at its end (mon_next)
!-----------------------------------------------!
  subroutine write_budget(mon_next)
    use params, only: reg_on
    use force, only: driven
    use mp, only: proc0
    implicit none
    real(r8), intent(in) :: mon_next(nmon)
    real(r8) :: dMa, dEa, dPa(3), row(29)
    real(r8) :: mass_start, mass_end, energy_start, energy_end
    integer :: nwrite

    if(proc0) then
      mass_start = mon_n(imon_M)
      mass_end = mon_next(imon_M)
      energy_start = mon_n(imon_E)
      energy_end = mon_next(imon_E)
      if(density_strang_active) then
        mass_start = strang_mon(imon_M,1)
        mass_end = strang_mon(imon_M,2)
        energy_start = strang_mon(imon_E,1)
        energy_end = strang_mon(imon_E,2)
      endif
      dMa = (mass_end - mass_start)/dt_bgt
      dEa = (energy_end - energy_start)/dt_bgt
      dPa = (mon_next(imon_px:imon_pz) - mon_n(imon_px:imon_pz))/dt_bgt
      if(density_split_mode) then
        row(1:20) = (/t_bgt, dt_bgt, dMa, bgt(1), bgt(2), dMa - bgt(1) - bgt(2), &
            dEa, bgt(3), bgt(4), bgt(3) - bgt(4), bgt(5), dEa - bgt(3) - bgt(5), &
            dPa, bgt(6:8), energy_start, energy_end/)
        nwrite = 20
        if(reg_on) then
          row(nwrite+1:nwrite+2) = bgt(9:10)
          nwrite = nwrite + 2
        endif
        if(driven) then
          row(nwrite+1:nwrite+5) = bgt(11:15)
          nwrite = nwrite + 5
        endif
        row(nwrite+1:nwrite+2) = bgt_density
        nwrite = nwrite + 2
        write(unit=budget_unit, fmt="(100es26.17e3)") row(1:nwrite)
      elseif(driven .and. reg_on) then
        write (unit=budget_unit, fmt="(100es26.17e3)") t_bgt, dt_bgt, &
              dMa, bgt(1), bgt(2), dMa - bgt(1) - bgt(2), &
              dEa, bgt(3), bgt(4), bgt(3) - bgt(4), bgt(5), dEa - bgt(3) - bgt(5), &
              dPa, bgt(6:8), energy_start, energy_end, bgt(9:15)
      elseif(driven) then
        write (unit=budget_unit, fmt="(100es26.17e3)") t_bgt, dt_bgt, &
              dMa, bgt(1), bgt(2), dMa - bgt(1) - bgt(2), &
              dEa, bgt(3), bgt(4), bgt(3) - bgt(4), bgt(5), dEa - bgt(3) - bgt(5), &
              dPa, bgt(6:8), energy_start, energy_end, bgt(11:15)
      elseif(reg_on) then
        write (unit=budget_unit, fmt="(100es26.17e3)") t_bgt, dt_bgt, &
              dMa, bgt(1), bgt(2), dMa - bgt(1) - bgt(2), &
              dEa, bgt(3), bgt(4), bgt(3) - bgt(4), bgt(5), dEa - bgt(3) - bgt(5), &
              dPa, bgt(6:8), energy_start, energy_end, bgt(9:10)
      else
        write (unit=budget_unit, fmt="(100es26.17e3)") t_bgt, dt_bgt, &
              dMa, bgt(1), bgt(2), dMa - bgt(1) - bgt(2), &
              dEa, bgt(3), bgt(4), bgt(3) - bgt(4), bgt(5), dEa - bgt(3) - bgt(5), &
              dPa, bgt(6:8), energy_start, energy_end
      endif
      call flush(budget_unit)
    endif
    bgt = 0.d0
    if(density_split_mode) bgt_density = 0.d0
    bgt_pending = .false.

  end subroutine write_budget


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   div_N B relative to k_N |B| (rms and
!!          max); uses w_r of the current stage
!-----------------------------------------------!
  subroutine get_divb_err(u, err)
    use grid, only: ikx_st, iky_st, ikz_st, ikx_en, iky_en, ikz_en
    use params, only: zi, filter_mag
    use dealias, only: filter
    use mp, only: proc0, sum_allreduce, max_allreduce
    use time_stamp, only: put_time_stamp, timer_fft
    use srmhd_util, only: kx_d, ky_d, kz_d
    implicit none
    complex(r8), intent(in) :: u(ikx_st:ikx_en, ikz_st:ikz_en, iky_st:iky_en, nfields)
    real(r8), intent(out) :: err(2)
    real(r8) :: sums(2), maxs(2), bfilt, kn
    integer :: i, j, k

    !$omp parallel do private(i, k, bfilt) schedule(static)
    do j = iky_st, iky_en
      do k = ikz_st, ikz_en
        do i = ikx_st, ikx_en
          bfilt = merge(filter(i,k,j), 1.d0, filter_mag)
          g(i,k,j,1) = zi*(kx_d(i)*u(i,k,j,ibx) + ky_d(j)*u(i,k,j,iby) + kz_d(k)*u(i,k,j,ibz))*bfilt
        enddo
      enddo
    enddo
    !$omp end parallel do
    if (proc0) call put_time_stamp(timer_fft)
    call p3dfft_btran_c2r(g(:,:,:,1), g_r(:,:,:,1), 'tff')
    if (proc0) call put_time_stamp(timer_fft)

    sums(1) = sum(g_r(:,:,:,1)**2)
    sums(2) = sum(w_r(:,:,:,ibx)**2 + w_r(:,:,:,iby)**2 + w_r(:,:,:,ibz)**2)
    maxs(1) = maxval(abs(g_r(:,:,:,1)))
    maxs(2) = sqrt(maxval(w_r(:,:,:,ibx)**2 + w_r(:,:,:,iby)**2 + w_r(:,:,:,ibz)**2))
    call sum_allreduce(sums)
    call max_allreduce(maxs)

    kn = sqrt(max(kd2_max, tiny(1.d0)))
    err(1) = sqrt(sums(1)/max(sums(2), tiny(1.d0)))/kn
    err(2) = maxs(1)/max(maxs(2), tiny(1.d0))/kn

  end subroutine get_divb_err


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Projection w -> w - grad(nabla^-2 div w)
!!          with the grid wavenumbers (no shear)
!-----------------------------------------------!
  subroutine div_free(wx, wy, wz)
    use grid, only: kx, ky, kz, k2inv
    use grid, only: ikx_st, iky_st, ikz_st, ikx_en, iky_en, ikz_en
    use params, only: zi
    implicit none
    complex(r8), dimension (ikx_st:ikx_en, &
                            ikz_st:ikz_en, &
                            iky_st:iky_en), intent(inout) :: wx, wy, wz
    complex(r8) :: nbl2inv_div_w ! nabla^-2 (div w)
    integer :: i, j, k

    !$omp parallel do private(i, k, nbl2inv_div_w) schedule(static)
    do j = iky_st, iky_en
      do k = ikz_st, ikz_en
        do i = ikx_st, ikx_en
          nbl2inv_div_w = -zi*(kx(i)*wx(i,k,j) + ky(j)*wy(i,k,j) + kz(k)*wz(i,k,j))*k2inv(i,k,j)

          wx(i,k,j) = wx(i,k,j) - zi*kx(i)*nbl2inv_div_w
          wy(i,k,j) = wy(i,k,j) - zi*ky(j)*nbl2inv_div_w
          wz(i,k,j) = wz(i,k,j) - zi*kz(k)*nbl2inv_div_w
        enddo
      enddo
    enddo
    !$omp end parallel do

  end subroutine div_free


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Allocate the work arrays
!-----------------------------------------------!
  subroutine allocate_advance
    use grid, only: ikx_st, iky_st, ikz_st, ikx_en, iky_en, ikz_en
    use grid, only: ilx_st, ily_st, ilz_st, ilx_en, ily_en, ilz_en
    implicit none

    if(is_allocated) return
    is_allocated = .true.

    allocate(u0        (ikx_st:ikx_en, ikz_st:ikz_en, iky_st:iky_en, nfields))
    allocate(u_tmp     (ikx_st:ikx_en, ikz_st:ikz_en, iky_st:iky_en, nfields))
    allocate(u_new     (ikx_st:ikx_en, ikz_st:ikz_en, iky_st:iky_en, nfields))
    allocate(w         (ikx_st:ikx_en, ikz_st:ikz_en, iky_st:iky_en, nfields))
    allocate(exp_terms (ikx_st:ikx_en, ikz_st:ikz_en, iky_st:iky_en, nfields))
    allocate(exp_terms0(ikx_st:ikx_en, ikz_st:ikz_en, iky_st:iky_en, nfields))
    allocate(f         (ikx_st:ikx_en, ikz_st:ikz_en, iky_st:iky_en, nf))
    allocate(g         (ikx_st:ikx_en, ikz_st:ikz_en, iky_st:iky_en, ng))
    u0 = 0.d0; u_tmp = 0.d0; u_new = 0.d0; w = 0.d0
    exp_terms = 0.d0; exp_terms0 = 0.d0; f = 0.d0; g = 0.d0

    allocate(w_r  (ily_st:ily_en, ilz_st:ilz_en, ilx_st:ilx_en, nfields))
    allocate(f_r  (ily_st:ily_en, ilz_st:ilz_en, ilx_st:ilx_en, nf))
    allocate(g_r  (ily_st:ily_en, ilz_st:ilz_en, ilx_st:ilx_en, ng))
    allocate(rhs_r(ily_st:ily_en, ilz_st:ilz_en, ilx_st:ilx_en, 4))
    w_r = 0.d0; f_r = 0.d0; g_r = 0.d0; rhs_r = 0.d0

    allocate(D_r  (ily_st:ily_en, ilz_st:ilz_en, ilx_st:ilx_en))
    allocate(rho_r(ily_st:ily_en, ilz_st:ilz_en, ilx_st:ilx_en))
    allocate(vx_r (ily_st:ily_en, ilz_st:ilz_en, ilx_st:ilx_en))
    allocate(vy_r (ily_st:ily_en, ilz_st:ilz_en, ilx_st:ilx_en))
    allocate(vz_r (ily_st:ily_en, ilz_st:ilz_en, ilx_st:ilx_en))
    allocate(lor_r  (ily_st:ily_en, ilz_st:ilz_en, ilx_st:ilx_en))
    allocate(y_r  (ily_st:ily_en, ilz_st:ilz_en, ilx_st:ilx_en))
    allocate(res_r(ily_st:ily_en, ilz_st:ilz_en, ilx_st:ilx_en))
    allocate(q_r  (ily_st:ily_en, ilz_st:ilz_en, ilx_st:ilx_en))
    allocate(den_r(ily_st:ily_en, ilz_st:ilz_en, ilx_st:ilx_en))
    allocate(nit_r(ily_st:ily_en, ilz_st:ilz_en, ilx_st:ilx_en))
    allocate(st_r (ily_st:ily_en, ilz_st:ilz_en, ilx_st:ilx_en))
    D_r = 0.d0; rho_r = 0.d0; vx_r = 0.d0; vy_r = 0.d0; vz_r = 0.d0; lor_r = 1.d0
    y_r = 0.d0; res_r = 0.d0; q_r = 0.d0; den_r = 1.d0; nit_r = 0; st_r = 0
    if(density_split_active) then
      allocate(density_correction_r(ily_st:ily_en, ilz_st:ilz_en, ilx_st:ilx_en))
      allocate(density_correction_k(ikx_st:ikx_en, ikz_st:ikz_en, iky_st:iky_en))
      density_correction_r = 0.d0
      density_correction_k = (0.d0, 0.d0)
    endif

  end subroutine allocate_advance


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Deallocate the work arrays (writes the
!!          last state if the run was terminated)
!-----------------------------------------------!
  subroutine deallocate_advance
    use time, only: nstep
    use terminate, only: terminated
    implicit none

    if (is_allocated) then
      is_allocated = .false.
    else
      return
    endif

    if(terminated .and. istep_adv < nstep) then
      call pack_state(u0)
      call get_nonlinear_terms(u0, 0)
    endif

    deallocate(u0, u_tmp, u_new, w, exp_terms, exp_terms0, f, g)
    deallocate(w_r, f_r, g_r, rhs_r)
    deallocate(D_r, rho_r, vx_r, vy_r, vz_r, lor_r, y_r, res_r, q_r, den_r, nit_r, st_r)
    if(allocated(density_correction_r)) deallocate(density_correction_r)
    if(allocated(density_correction_k)) deallocate(density_correction_k)

  end subroutine deallocate_advance

end module advance
