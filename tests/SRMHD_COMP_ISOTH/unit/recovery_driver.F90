! Standalone driver of src/model/SRMHD_COMP_ISOTH/srmhd_recovery.F90 (no MPI).
!   recovery_driver vectors IN OUT : one output line per input line of srmhd_ref.py vectors
!       (rho u(3) y nit res status drho/dD drho/dS(3) drho/dB(3) En dEn/dD dEn/dS(3) dEn/dB(3))
!   recovery_driver inject OUT     : failure cases, one rec_failure_line per case
! The input columns are: theta D S(3) B(3) | references (ignored here; the first 20 columns are read).
program recovery_driver
  use srmhd_recovery
  implicit none
  integer, parameter :: wp = kind(1.d0)
  real(wp), parameter :: tol = 1.d-14
  integer, parameter :: maxit = 100
  character(len=16) :: mode
  character(len=1024) :: fin, fout, line
  real(wp) :: row(20), rho, v(3), W, y, res, dD, dS(3), dB(3), h, en, eD, eS(3), eB(3)
  integer :: nit, status, ios, uin, uout, n

  call get_command_argument(1, mode)
  select case (trim(mode))
  case ('vectors')
    call get_command_argument(2, fin)
    call get_command_argument(3, fout)
    open(newunit=uin, file=trim(fin), status='old', action='read')
    open(newunit=uout, file=trim(fout), status='replace', action='write')
    n = 0
    do
      read(uin, '(a)', iostat=ios) line
      if (ios /= 0) exit
      if (line(1:1) == '#') cycle
      read(line, *) row
      h = eos_enthalpy(row(1))
      call recover_point(h, tol, maxit, row(2), row(3:5), row(6:8), rho, v, W, y, nit, res, status)
      call drho_dU_point(h, rho, v, row(6:8), W, dD, dS, dB)
      en = energy_point(row(1), row(2), row(3:5), row(6:8), W)
      call dE_dU_point(row(1), rho, v, row(6:8), W, eD, eS, eB)
      write(uout, '(5es25.17, i5, es25.17, i3, 15es25.17)') rho, W*v, y, nit, res, status, dD, dS, dB, &
                                                            en, eD, eS, eB
      n = n + 1
    enddo
    close(uin)
    close(uout)
    write(*, '(a, i0, a)') 'vectors: ', n, ' states'
  case ('inject')
    call get_command_argument(2, fout)
    open(newunit=uout, file=trim(fout), status='replace', action='write')
    call one(1.d0, -1.d0, [0.d0, 0.d0, 0.d0], [1.d0, 0.d0, 0.d0], maxit)              ! D < 0
    call one(1.d0, 0.d0, [0.d0, 0.d0, 0.d0], [1.d0, 0.d0, 0.d0], maxit)               ! D = 0
    call one(1.d0, nan(), [0.d0, 0.d0, 0.d0], [1.d0, 0.d0, 0.d0], maxit)              ! D = NaN
    call one(1.d0, 1.d0, [inf(), 0.d0, 0.d0], [1.d0, 0.d0, 0.d0], maxit)              ! S = Inf
    call one(1.d0, 1.d0, [0.1d0, 0.d0, 0.d0], [nan(), 0.d0, 0.d0], maxit)             ! B = NaN
    call one(1.d0, 1.d0, [3.d0, 1.d0, -2.d0], [2.d0, 5.d0, 1.d0], 1)                 ! cap 1: no convergence
    call one(1.d0, 1.d0, [5.d9, 0.d0, 0.d0], [0.d0, 0.d0, 0.d0], maxit)               ! u = 1e9: v.v rounds to 1
    call one(1.d0, 1.d0, [0.3d0, -0.2d0, 0.1d0], [1.d0, 2.d0, 3.d0], maxit)           ! a good state (ok)
    close(uout)
  case default
    write(*, '(a)') 'usage: recovery_driver vectors IN OUT | inject OUT'
    stop 1
  end select

contains

  subroutine one(theta, D, S, B, cap)
    real(wp), intent(in) :: theta, D, S(3), B(3)
    integer, intent(in) :: cap
    real(wp) :: rho_, v_(3), W_, y_, res_
    integer :: nit_, st_
    call recover_point(eos_enthalpy(theta), tol, cap, D, S, B, rho_, v_, W_, y_, nit_, res_, st_)
    write(uout, '(a)') trim(rec_failure_line(7, 0.25d0, 3, 4, 5, 0.1d0, 0.2d0, 0.3d0, st_, nit_, res_, D, S, B, y_))
  end subroutine one

  real(wp) function nan()
    use, intrinsic :: ieee_arithmetic
    nan = ieee_value(1.d0, ieee_quiet_nan)
  end function nan

  real(wp) function inf()
    use, intrinsic :: ieee_arithmetic
    inf = ieee_value(1.d0, ieee_positive_inf)
  end function inf

end program recovery_driver
