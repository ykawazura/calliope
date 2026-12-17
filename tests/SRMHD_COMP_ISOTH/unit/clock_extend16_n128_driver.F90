! Dedicated fresh N128 fixed-dt16TA scalar evidence; old driver is unchanged.
! Scalar component only: the update routine is extracted from actual advance.F90.
! This driver does not evolve an MHD state, call forcing, or test MPI collectives.
program clock_extend16_n128_driver
  use, intrinsic :: iso_fortran_env, only: real64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use native_clock_component_extend16_n128, only: native_clock_step
  implicit none
  real(real64) :: dt, tt, tsc
  integer :: nstep, step, unit
  character(200) :: arg, output

  if(command_argument_count() /= 3) error stop 'dt, nstep and fresh output required'
  call get_command_argument(1, arg)
  read(arg, *) dt
  if(radix(dt) /= 2 .or. digits(dt) /= 53) error stop 'binary64 arithmetic required'
  call get_command_argument(2, arg)
  read(arg, *) nstep
  call get_command_argument(3, output)
  if(.not. ieee_is_finite(dt) .or. dt <= 0._real64) error stop 'positive finite dt required'
  if(nstep /= 26624) error stop 'fixed 26624-step scope required'
  open(newunit=unit, file=trim(output), status='new', action='write')
  tt = 0._real64
  tsc = 0._real64
  write(unit, '(i8,3es30.21e3)') 0, dt, tt, tsc
  do step = 1, nstep
    call native_clock_step(tt, tsc, dt)
    write(unit, '(i8,3es30.21e3)') step, dt, tt, tsc
  enddo
  close(unit)
  print '(a,i0)', 'completed_steps=', nstep
end program clock_extend16_n128_driver
