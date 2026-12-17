!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Helpers of SRMHD_COMP_ISOTH copied from
!!          MHD_COMP_ISOTH/shock_viscosity.F90 (the
!!          parent is not changed): derivative
!!          wavenumbers, active directions, the
!!          non-finite test, abort_run and timers.
!!          No shock viscosity and no SVV.
!!
!!          Derivative: d/dx_d = F^-1 i k_d F, with k_d set to 0 at the
!!          Nyquist mode (skew-adjointness), as in the parent.
!-----------------------------------------------!
module srmhd_util
  use p3dfft
  use, intrinsic :: iso_fortran_env, only: int64
  implicit none
  private
  include 'mpif.h'

  public init_srmhd_util
  public kx_d, ky_d, kz_d
  public active_x, active_y, active_z
  public is_nonfinite, abort_run
  public tmr_on, tmr_off, report_timers
  public itmr_step, itmr_rec, itmr_q, itmr_budget, itmr_diag
  public record_reg_stage_stats

  logical  :: initialized = .false.
  real(r8), allocatable :: kx_d(:), ky_d(:), kz_d(:) ! wavenumbers for derivatives (0 at Nyquist)
  logical  :: active_x, active_y, active_z           ! nl > 2

  ! wall-clock time [s] of parts of the step, summed over the run on each rank (see report_timers)
  integer, parameter :: ntmr = 5
  integer, parameter :: itmr_step = 1, itmr_rec = 2, itmr_q = 3, itmr_budget = 4, itmr_diag = 5
  character(len=28), parameter :: tmr_name(ntmr) = [character(len=28) :: &
    'step (solve)', 'recovery', 'closure q', 'stage_budget', 'conservation.dat']
  real(r8) :: tmr(ntmr) = 0.d0, tmr_t0(ntmr) = 0.d0

  ! Each reg_rhs call supplies an already global maximum on every rank.
  ! These counters cover this process only; output/reallocation does not reset them.
  integer(int64) :: reg_stage_calls = 0_int64, reg_stage_active_calls = 0_int64
  integer(int64) :: reg_stage_invalid_calls = 0_int64
  real(r8) :: reg_stage_max_nu_ratio = 0.d0

contains


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Derivative wavenumbers and active
!!          directions. Must be called after
!!          init_grid.
!-----------------------------------------------!
  subroutine init_srmhd_util
    use grid, only: nlx, nly, nlz, kx, ky, kz, ikx, iky, ikz
    use mp, only: proc0
    implicit none
    integer :: i, j, k

    if(initialized) return
    initialized = .true.

    ! wavenumbers for derivatives: Nyquist mode set to 0
    allocate(kx_d, source=kx)
    allocate(ky_d, source=ky)
    allocate(kz_d, source=kz)
    do i = 1, size(kx)
      if(abs(ikx(i)) == nlx/2) kx_d(i) = 0.d0
    enddo
    do j = 1, size(ky)
      if(abs(iky(j)) == nly/2) ky_d(j) = 0.d0
    enddo
    do k = 1, size(kz)
      if(abs(ikz(k)) == nlz/2) kz_d(k) = 0.d0
    enddo

    ! active directions
    active_x = nlx > 2
    active_y = nly > 2
    active_z = nlz > 2

    if(proc0) then
      print *
      print '("  SRMHD_COMP_ISOTH: active (x, y, z) = ", 3l2, &
             &"; no shock viscosity, no SVV")', active_x, active_y, active_z
      print *
    endif

  end subroutine init_srmhd_util


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   True for Inf/NaN. Tests the exponent
!!          bits so that it is not removed by
!!          value-unsafe optimizations (-O3, fast fp)
!-----------------------------------------------!
  elemental logical function is_nonfinite(x)
    use, intrinsic :: iso_fortran_env, only: int64
    implicit none
    real(r8), intent(in) :: x
    integer(int64) :: bits

    bits = transfer(x, 0_int64)
    is_nonfinite = iand(ishft(bits, -52), 2047_int64) == 2047_int64

  end function is_nonfinite


!-----------------------------------------------!
!! Record an all-stage RJD observation, without changing the state or reducing.
!! The caller guards this with reg_stage_stats, including the ratio division.
!! Invalid ratios remain recorded even if later calls have valid values.
!-----------------------------------------------!
  subroutine record_reg_stage_stats(nu_ratio, active)
    implicit none
    real(r8), intent(in) :: nu_ratio
    logical, intent(in) :: active

    reg_stage_calls = reg_stage_calls + 1_int64
    if(active) reg_stage_active_calls = reg_stage_active_calls + 1_int64
    ! Do not combine these tests: Fortran does not require short-circuit evaluation.
    if(is_nonfinite(nu_ratio)) then
      reg_stage_invalid_calls = reg_stage_invalid_calls + 1_int64
      return
    endif
    if(nu_ratio < 0.d0) then
      reg_stage_invalid_calls = reg_stage_invalid_calls + 1_int64
      return
    endif
    reg_stage_max_nu_ratio = max(reg_stage_max_nu_ratio, nu_ratio)

  end subroutine record_reg_stage_stats


!-----------------------------------------------!
!! Print the per-process summary only on proc0 and only when requested.
!! reg_on=F and calls=0 means disabled, not an observation of inactive stages.
!-----------------------------------------------!
  subroutine report_reg_stage_stats
    use params, only: reg_stage_stats, reg_on
    use mp, only: proc0
    implicit none

    if(.not. reg_stage_stats) return
    if(.not. proc0) return
    write(*, '(" SRMHD_COMP_ISOTH reg_stage_stats: reg_on=", l1, " calls=", i0, &
             &" active_calls=", i0, " invalid_calls=", i0, " max_nu_ratio=", es26.17e3)') &
             reg_on, reg_stage_calls, reg_stage_active_calls, reg_stage_invalid_calls, reg_stage_max_nu_ratio

  end subroutine report_reg_stage_stats


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Print a message with the rank and
!!          abort all ranks (non-zero exit code).
!!          Does not require the other ranks to
!!          reach the same point.
!-----------------------------------------------!
  subroutine abort_run(msg)
    use mp, only: proc_id
    implicit none
    character(len=*), intent(in) :: msg
    integer :: ierr

    write(*, '("[proc ", i6, "] ABORT: ", a)') proc_id, trim(msg)
    flush(6)
    call MPI_Abort(MPI_COMM_WORLD, 1, ierr)

  end subroutine abort_run


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Start and stop the timer i (MPI_Wtime
!!          on each rank; no synchronization)
!-----------------------------------------------!
  subroutine tmr_on(i)
    implicit none
    integer, intent(in) :: i

    tmr_t0(i) = MPI_Wtime()

  end subroutine tmr_on

  subroutine tmr_off(i)
    implicit none
    integer, intent(in) :: i

    tmr(i) = tmr(i) + (MPI_Wtime() - tmr_t0(i))

  end subroutine tmr_off


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Print the min and max over the ranks
!!          of the timers (collective)
!-----------------------------------------------!
  subroutine report_timers
    use mp, only: proc0, max_reduce, min_reduce
    implicit none
    real(r8) :: tmin(ntmr), tmax(ntmr)
    integer :: i

    tmin = tmr
    tmax = tmr
    call min_reduce(tmin, 0)
    call max_reduce(tmax, 0)
    if(proc0) then
      print '(/, " SRMHD_COMP_ISOTH timers [s] (min, max over ranks; % of max step)")'
      do i = 1, ntmr
        print '(3x, a28, 2es12.4, f8.2, " %")', tmr_name(i), tmin(i), tmax(i), &
              100.d0*tmax(i)/max(tmax(itmr_step), tiny(1.d0))
      enddo
    endif

    call report_reg_stage_stats

  end subroutine report_timers

end module srmhd_util
