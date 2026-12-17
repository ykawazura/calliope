!*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*!
include "../../params_common.F90"
!*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*!

!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Parameter setting specific to SRMHD_COMP_ISOTH
!!          (special-relativistic isothermal MHD, c = 1);
!!          'params_common' is inherited
!!
!! The input is read strictly: a namelist group that exists but cannot be read
!! (e.g. an unknown variable such as beta0 of MHD_COMP_ISOTH) stops the run, and
!! so does a group of MHD_COMP_ISOTH that v1 does not support (&shock_parameters,
!! &svv_parameters, &isoth_diagnostics). MPI is not initialized yet, so the run is
!! stopped by error stop on every rank (as params_common does).
!! &reg_parameters (v2) switches on the jump-sensor regularization (srmhd_reg.F90);
!! without the group the defaults (reg_on = F) are used and the run is v1.
!-----------------------------------------------!
module params
  use p3dfft
  use params_common
  implicit none

  public  init_params
  public  nonlinear
  public  theta
  public  nu   , eta  , lmd
  public  nu_h , eta_h, lmd_h
  public  nu_h_exp, eta_h_exp, lmd_h_exp
  public  shear, q
  public  filter_lnD, filter_mom, filter_mag
  public  density_diffusion_form
  public  s_abort, debug_nan_step, rec_tol, rec_maxit
  public  write_intvl_cons, budget
  public  reg_on, reg_C2, cfl_reg, reg_selftest, reg_stage_stats
  private read_parameters, read_group_error, check_forbidden_groups

  logical  :: nonlinear
  real(r8) :: theta              ! Theta = p/rho (constant); h = 1 + 4 Theta (srmhd_recovery: eos_enthalpy)
  real(r8) :: nu  , eta  , lmd
  real(r8) :: nu_h, eta_h, lmd_h
  integer  :: nu_h_exp, eta_h_exp, lmd_h_exp
  logical  :: shear              ! not supported in v1 (read so that the common modules can use it; must be F)
  real(r8) :: q

  ! numerics (state = (ln D, S, B))
  logical  :: filter_lnD, filter_mom, filter_mag ! apply the dealiasing filter to each state after each RK stage
  character(len=16) :: density_diffusion_form ! log, split_D (IF + correction), strang_D (exact density half steps)
  real(r8) :: s_abort            ! stop if |ln D| exceeds this value
  integer  :: debug_nan_step     ! inject NaN at this step to test the abort check (< 0: off)
  real(r8) :: rec_tol            ! recovery: converged when |dy| <= rec_tol*y (or |G|/scale <= 4 eps)
  integer  :: rec_maxit          ! recovery: iteration cap

  ! diagnostics specific to this model
  real(r8) :: write_intvl_cons   ! interval of conservation.dat; 0: every step, < 0: off
  logical  :: budget             ! output the budget at every RK stage (budget.dat)

  ! v2: jump-sensor regularization (srmhd_reg.F90; non-causal numerical regularization)
  logical  :: reg_on             ! add the regularization terms
  real(r8) :: reg_C2             ! nu <= reg_C2*Delta
  real(r8) :: cfl_reg            ! dt_reg = cfl_reg/(reg_C2*Delta*K2max)
  logical  :: reg_selftest       ! write the sensor of an analytic ln rho (reg_selftest.dat) and stop
  logical  :: reg_stage_stats    ! report all-stage RJD counts; per process, not saved in restart

contains


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Initialization of run parameters,
!!          followed by input file reading
!-----------------------------------------------!
  subroutine init_params
    implicit none

    call init_params_common
    call read_parameters(inputfile)

  end subroutine init_params


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Read inputfile for various parameters
!-----------------------------------------------!
  subroutine read_parameters(filename)
    use file, only: get_unused_unit
    implicit none

    character(len=100), intent(in) :: filename
    integer  :: unit, ierr

    namelist /operation_parameters/ nonlinear
    namelist /physical_parameters/ theta, nu, nu_h, nu_h_exp, eta, eta_h, eta_h_exp, lmd, lmd_h, lmd_h_exp, &
                                   shear, q
    namelist /numerics_parameters/ filter_lnD, filter_mom, filter_mag, s_abort, debug_nan_step, &
                                   rec_tol, rec_maxit, density_diffusion_form
    namelist /srmhd_diagnostics/ write_intvl_cons, budget
    namelist /reg_parameters/ reg_on, reg_C2, cfl_reg, reg_selftest, reg_stage_stats

    call check_forbidden_groups(filename)

    !vvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvv!
    !v    used only when the corresponding value   v!
    !v    does not exist in the input file         v!
    !vvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvv!
    nonlinear = .false.
    theta     = -1.d0  ! no default: must be given (> 0)
    nu        = 0.d0
    nu_h      = 0.d0
    nu_h_exp  = 2
    eta       = 0.d0
    eta_h     = 0.d0
    eta_h_exp = 2
    lmd       = 0.d0
    lmd_h     = 0.d0
    lmd_h_exp = 2
    shear     = .false.
    q         = 0.d0
    filter_lnD     = .false. ! the projection of ln D changes sum exp(ln D) (rest mass)
    filter_mom     = .true.
    filter_mag     = .true.
    density_diffusion_form = 'log' ! retain the legacy equation and output unless explicitly selected
    s_abort        = 1.d2
    debug_nan_step = -1
    rec_tol        = 1.d-14
    rec_maxit      = 100
    write_intvl_cons = 0.d0
    budget           = .false.
    reg_on       = .false.
    reg_C2       = 0.5d0
    cfl_reg      = 2.d0
    reg_selftest = .false.
    reg_stage_stats = .false.
    !^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^!

    call get_unused_unit (unit)
    open(unit=unit,file=filename,status='old')
    read(unit,nml=operation_parameters,iostat=ierr)
        call read_group_error('operation_parameters', ierr)
    rewind(unit)
    read(unit,nml=physical_parameters,iostat=ierr)
        call read_group_error('physical_parameters', ierr)
    rewind(unit)
    read(unit,nml=numerics_parameters,iostat=ierr)
        call read_group_error('numerics_parameters', ierr)
    rewind(unit)
    read(unit,nml=srmhd_diagnostics,iostat=ierr)
        call read_group_error('srmhd_diagnostics', ierr)
    rewind(unit)
    read(unit,nml=reg_parameters,iostat=ierr)
        call read_group_error('reg_parameters', ierr)
    close(unit)

    if(.not. (theta > 0.d0)) then
      write(*,*) 'SRMHD_COMP_ISOTH: theta (= p/rho) must be given in &physical_parameters and be > 0'
      error stop 1
    endif
    if(.not. (rec_tol > 0.d0 .and. rec_tol < 1.d-6) .or. rec_maxit < 1) then
      write(*,*) 'SRMHD_COMP_ISOTH: rec_tol must be in (0, 1e-6) and rec_maxit >= 1'
      error stop 1
    endif
    if(.not. (reg_C2 > 0.d0 .and. cfl_reg > 0.d0)) then
      write(*,*) 'SRMHD_COMP_ISOTH: reg_C2 and cfl_reg must be > 0'
      error stop 1
    endif
    if(trim(density_diffusion_form) /= 'log' .and. trim(density_diffusion_form) /= 'split_D' .and. &
       trim(density_diffusion_form) /= 'strang_D') then
      write(*,*) 'SRMHD_COMP_ISOTH: density_diffusion_form must be log, split_D or strang_D'
      error stop 1
    endif
    if(trim(density_diffusion_form) /= 'log' .and. filter_lnD) then
      write(*,*) 'SRMHD_COMP_ISOTH: density diffusion in D requires filter_lnD = F'
      error stop 1
    endif

  end subroutine read_parameters


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   ierr < 0 (group not found): defaults
!!          are used; ierr > 0 (group found but
!!          not readable): stop
!-----------------------------------------------!
  subroutine read_group_error(group, ierr)
    implicit none
    character(len=*), intent(in) :: group
    integer, intent(in) :: ierr

    if(ierr < 0) then
      write(*,*) 'Reading '//group//' failed (not found; defaults are used)'
    elseif(ierr > 0) then
      write(*,*) 'SRMHD_COMP_ISOTH: error in &'//group//' (iostat > 0; e.g. a variable this model does not have)'
      error stop 1
    endif

  end subroutine read_group_error


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Stop if the input has a group of
!!          MHD_COMP_ISOTH that v1 does not support
!!          (no shock viscosity, no SVV)
!-----------------------------------------------!
  subroutine check_forbidden_groups(filename)
    use file, only: get_unused_unit
    implicit none
    character(len=100), intent(in) :: filename
    character(len=*), parameter :: forbidden(3) = (/'&shock_parameters ', '&svv_parameters   ', &
                                                    '&isoth_diagnostics'/)
    character(len=512) :: line, low
    integer :: unit, ierr, i, n

    call get_unused_unit (unit)
    open(unit=unit,file=filename,status='old')
    do
      read(unit, '(a)', iostat=ierr) line
      if(ierr /= 0) exit
      low = adjustl(line)
      do i = 1, len_trim(low)
        if(low(i:i) >= 'A' .and. low(i:i) <= 'Z') low(i:i) = achar(iachar(low(i:i)) + 32)
      enddo
      do n = 1, size(forbidden)
        if(index(low, trim(forbidden(n))) == 1) then
          write(*,*) 'SRMHD_COMP_ISOTH: the input has '//trim(forbidden(n))// &
                     ', which v1 does not support (no shock viscosity, no SVV)'
          error stop 1
        endif
      enddo
    enddo
    close(unit)

  end subroutine check_forbidden_groups

end module params
