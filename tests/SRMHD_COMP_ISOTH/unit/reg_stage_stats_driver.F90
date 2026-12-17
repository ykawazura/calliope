! Dependency stubs and a driver of the actual srmhd_util module.
! Compile first with -DREG_STAGE_STATS_STUBS, then compile srmhd_util.F90,
! then compile this file without the macro and link all three objects.
! There is no MPI_Init, MPI launch, solver evolution or copied accumulator.
#ifdef REG_STAGE_STATS_STUBS
module p3dfft
  implicit none
  integer, parameter :: r8 = kind(1.d0)
end module p3dfft

module grid
  use p3dfft, only: r8
  implicit none
  integer :: nlx = 4, nly = 4, nlz = 2
  integer :: ikx(2) = [0, 1], iky(2) = [0, 1], ikz(2) = [0, 1]
  real(r8) :: kx(2) = [0.d0, 1.d0], ky(2) = [0.d0, 1.d0], kz(2) = [0.d0, 1.d0]
end module grid

module params
  implicit none
  logical :: reg_stage_stats = .false., reg_on = .true.
end module params

module mp
  use p3dfft, only: r8
  implicit none
  logical :: proc0 = .true.
  integer :: proc_id = 0
contains
  ! Identity reductions isolate the reporting code from MPI execution.
  subroutine min_reduce(x, root)
    real(r8), intent(inout) :: x(:)
    integer, intent(in) :: root
    if(root /= 0 .or. size(x) == 0) error stop 'invalid stub reduction'
  end subroutine min_reduce

  subroutine max_reduce(x, root)
    real(r8), intent(inout) :: x(:)
    integer, intent(in) :: root
    if(root /= 0 .or. size(x) == 0) error stop 'invalid stub reduction'
  end subroutine max_reduce
end module mp

! A deterministic local clock: tmr_on/off must not enter MPI without MPI_Init.
function MPI_Wtime() result(tick)
  use p3dfft, only: r8
  implicit none
  real(r8) :: tick
  real(r8), save :: clock = 0.d0
  clock = clock + 1.d0
  tick = clock
end function MPI_Wtime
#else
program reg_stage_stats_driver
  use, intrinsic :: iso_fortran_env, only: int64
  use params, only: reg_stage_stats, reg_on
  use mp, only: proc0
  use srmhd_util, only: record_reg_stage_stats, report_timers, tmr_on, tmr_off, itmr_step
  implicit none
  character(len=32) :: mode
  integer :: i

  call get_command_argument(1, mode)
  ! Keep the existing percentage timer away from the all-zero case; only the
  ! new statistics are under test, and the clock above is a local stub.
  call tmr_on(itmr_step)
  call tmr_off(itmr_step)
  if(trim(mode) /= 'off') reg_stage_stats = .true.
  select case(trim(mode))
  case('off')
    ! Match the native guard: the recorder and ratio division are skipped.
    if(reg_stage_stats) call record_reg_stage_stats(0.25d0, .true.)
  case('zero')
    ! No stage observations yet.
  case('off_after_record')
    call record_reg_stage_stats(0.5d0, .true.)
    reg_stage_stats = .false.
  case('quiet')
    do i = 1, 30
      call record_reg_stage_stats(0.d0, .false.)
    enddo
  case('active')
    do i = 1, 30
      call record_reg_stage_stats(0.25d0, .true.)
    enddo
    call record_reg_stage_stats(0.75d0, .true.)
    call record_reg_stage_stats(0.5d0, .true.)
  case('mixed')
    call record_reg_stage_stats(0.d0, .false.)
    call record_reg_stage_stats(0.25d0, .true.)
    call record_reg_stage_stats(1.d0, .true.)
    call record_reg_stage_stats(0.5d0, .true.)
    call record_reg_stage_stats(0.d0, .false.)
  case('unclamped')
    call record_reg_stage_stats(1.25d0, .true.)
  case('invalid_only')
    call invalid_observations
  case('invalid_then_valid')
    call record_reg_stage_stats(0.5d0, .true.)
    call invalid_observations
    call record_reg_stage_stats(0.25d0, .true.)
    call record_reg_stage_stats(2.d0, .true.)
  case('regoff')
    reg_on = .false.
    ! As in get_nonlinear_terms, reg_on=F makes no reg_rhs call.
  case('nonproc0')
    proc0 = .false.
    call record_reg_stage_stats(0.5d0, .true.)
  case('persistent')
    call record_reg_stage_stats(0.25d0, .true.)
    call report_timers
    call record_reg_stage_stats(0.75d0, .true.)
  case('many')
    do i = 1, 10001
      call record_reg_stage_stats(0.d0, .false.)
    enddo
  case default
    error stop 'unknown reg_stage_stats_driver mode'
  end select
  call report_timers

contains

  subroutine invalid_observations
    ! Construct bit patterns without floating-point arithmetic. The signaling
    ! NaN checks that the bit test precedes every floating-point comparison.
    call record_reg_stage_stats(transfer(int(z'7ff8000000000001', int64), 0.d0), .false.)
    call record_reg_stage_stats(transfer(int(z'7ff0000000000001', int64), 0.d0), .false.)
    call record_reg_stage_stats(transfer(int(z'7ff0000000000000', int64), 0.d0), .true.)
    call record_reg_stage_stats(transfer(int(z'fff0000000000000', int64), 0.d0), .false.)
    call record_reg_stage_stats(-0.25d0, .true.)
  end subroutine invalid_observations

end program reg_stage_stats_driver
#endif
