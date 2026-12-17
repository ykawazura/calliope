!-----------------------------------------------!
!> @author  YK
!! @brief   EOS and primitive-variable recovery of SRMHD_COMP_ISOTH (no MPI, no I/O)
!!
!! The only EOS of the model: c = 1, Theta = p/rho constant, Gamma = 4/3, so
!! eps = 3 Theta, h = 1 + 4 Theta, w = rho h, p = Theta rho.
!! Conserved (D, S, B) and primitive (rho, v, B) variables are related by
!!   W = 1/sqrt(1 - v.v), Z = h D W = w W^2, D = rho W,
!!   S = w W^2 v + E x B = (Z + B^2) v - (v.B) B   (E = -v x B).
!!
!! Recovery: with y = W^2 - 1 and S = S_par + S_perp (parallel and normal to B),
!!   v_par = S_par/Z, v_perp = S_perp/(Z + B^2), so y solves
!!   G(y) = y/(1 + y) - S_par^2/Z^2 - S_perp^2/(Z + B^2)^2 = 0,  Z = h D sqrt(1 + y).
!! G is increasing in y, G(a) <= 0 <= G(b) with a = S_par^2/(hD)^2, b = S^2/(hD)^2,
!! so the root is unique; Newton's method is kept in the bracket [a, b] by bisection.
!! The routines are pure and take h, the tolerance and the cap as arguments so that
!! they can be marked '!$acc routine seq' in the GPU port without change.
!! Failures are returned as a status code; the caller reports them and stops the run.
!! There is no floor, no clipping and no replacement of a state.
!-----------------------------------------------!
module srmhd_recovery
  implicit none
  private

  integer, parameter :: wp = kind(1.d0)

  public :: eos_enthalpy, recover_point, drho_dU_point, rec_status_name, rec_failure_line
  public :: energy_point, dE_dU_point
  public :: is_nonfinite_r

  integer, parameter, public :: rec_ok = 0           !< converged, finite, |v| < 1
  integer, parameter, public :: rec_bad_input = 1    !< non-finite D, S or B, or D <= 0
  integer, parameter, public :: rec_no_convergence = 2 !< iteration cap reached
  integer, parameter, public :: rec_bad_output = 3   !< non-finite rho, v or W
  integer, parameter, public :: rec_superluminal = 4 !< v.v >= 1 in floating point

contains

  !> h = 1 + 4 Theta (Gamma = 4/3, eps = 3 Theta)
  pure real(wp) function eos_enthalpy(theta)
    real(wp), intent(in) :: theta
    eos_enthalpy = 1.d0 + 4.d0*theta
  end function eos_enthalpy

  !> NaN or Inf by the exponent bits (independent of -ffast-math or -fp-model fast)
  elemental logical function is_nonfinite_r(x)
    use, intrinsic :: iso_fortran_env, only: int64
    real(wp), intent(in) :: x
    integer(int64) :: bits
    bits = transfer(x, 0_int64)
    is_nonfinite_r = iand(ishft(bits, -52), 2047_int64) == 2047_int64
  end function is_nonfinite_r

  !> G(y), dG/dy and the sum of the magnitudes of the three terms of G
  pure subroutine g_eval(y, hD, B2, sp2, sn2, g, dg, scale)
    real(wp), intent(in) :: y, hD, B2, sp2, sn2
    real(wp), intent(out) :: g, dg, scale
    real(wp) :: Z, t1, t2, t3
    Z = hD*sqrt(1.d0 + y)
    t1 = y/(1.d0 + y)
    t2 = sp2/(Z*Z)
    t3 = sn2/((Z + B2)*(Z + B2))
    g = t1 - t2 - t3
    dg = 1.d0/((1.d0 + y)*(1.d0 + y)) &
         + Z/(1.d0 + y)*(sp2/(Z*Z*Z) + sn2/((Z + B2)*(Z + B2)*(Z + B2)))
    scale = t1 + t2 + t3
  end subroutine g_eval

  !> (D, S, B) -> (rho, v, W). nit = Newton/bisection steps, res = |G|/(sum of |terms|) at the end.
  pure subroutine recover_point(h, tol, maxit, D, S, B, rho, v, W, y, nit, res, status)
    real(wp), intent(in) :: h, tol
    integer, intent(in) :: maxit
    real(wp), intent(in) :: D, S(3), B(3)
    real(wp), intent(out) :: rho, v(3), W, y, res
    integer, intent(out) :: nit, status
    real(wp), parameter :: eps = epsilon(1.d0)
    real(wp) :: hD, B2, SB, S2, sp2, sn2, cx, cy, cz, lo, hi, g, dg, scale, yn, dy, Z, vB
    logical :: converged

    rho = 0.d0; v = 0.d0; W = 1.d0; y = 0.d0; nit = 0; res = 0.d0
    if (is_nonfinite_r(D) .or. any(is_nonfinite_r(S)) .or. any(is_nonfinite_r(B))) then
      status = rec_bad_input
      return
    endif
    if (.not. (D > 0.d0)) then
      status = rec_bad_input
      return
    endif

    hD = h*D
    B2 = B(1)*B(1) + B(2)*B(2) + B(3)*B(3)
    SB = S(1)*B(1) + S(2)*B(2) + S(3)*B(3)
    S2 = S(1)*S(1) + S(2)*S(2) + S(3)*S(3)
    if (B2 > 0.d0) then
      ! |S x B|^2/B^2 for S_perp^2 (no cancellation in S^2 - S_par^2)
      cx = S(2)*B(3) - S(3)*B(2)
      cy = S(3)*B(1) - S(1)*B(3)
      cz = S(1)*B(2) - S(2)*B(1)
      sp2 = SB*SB/B2
      sn2 = (cx*cx + cy*cy + cz*cz)/B2
    else
      sp2 = 0.d0
      sn2 = S2
    endif
    lo = sp2/(hD*hD)
    hi = (sp2 + sn2)/(hD*hD)
    y = lo
    converged = .false.

    if (hi <= lo) then
      converged = .true.
    else
      do while (nit < maxit)
        call g_eval(y, hD, B2, sp2, sn2, g, dg, scale)
        res = 0.d0
        if (scale > 0.d0) res = abs(g)/scale
        if (res <= 4.d0*eps) then
          converged = .true.
          exit
        endif
        if (g < 0.d0) then
          lo = max(lo, y)
        else
          hi = min(hi, y)
        endif
        yn = y - g/dg
        if (.not. (yn >= lo .and. yn <= hi)) yn = 0.5d0*(lo + hi)
        nit = nit + 1
        dy = abs(yn - y)
        y = yn
        if (dy <= tol*y) then
          call g_eval(y, hD, B2, sp2, sn2, g, dg, scale)
          res = 0.d0
          if (scale > 0.d0) res = abs(g)/scale
          converged = .true.
          exit
        endif
      enddo
    endif

    W = sqrt(1.d0 + y)
    Z = hD*W
    vB = SB/Z
    v = (S + vB*B)/(Z + B2)
    rho = D/W

    if (.not. converged) then
      status = rec_no_convergence
    else if (is_nonfinite_r(rho) .or. is_nonfinite_r(W) .or. any(is_nonfinite_r(v))) then
      status = rec_bad_output
    else if (v(1)*v(1) + v(2)*v(2) + v(3)*v(3) >= 1.d0) then
      status = rec_superluminal
    else
      status = rec_ok
    endif
  end subroutine recover_point

  !> d rho/d(D, S, B) at a recovered state by the implicit-function theorem on
  !! f(y; D, S, B) = (Z + B^2)^2 y/(1 + y) - S^2 - (S.B)^2 (2 Z + B^2)/Z^2 = 0.
  !! At the root, with vB = v.B and every term divided by 2 (Z + B^2):
  !!   f_S = -(v + vB B/Z), f_B = 2 v^2 B + vB^2 B/Z - vB (2 Z + B^2) v/Z,
  !!   f_D = (v^2 + vB^2/Z) Z/D, f_y = [(Z + B^2)/W^4 + (Z v^2 + vB^2)/W^2]/2,
  !! dy/dX = -f_X/f_y, dW = dy/(2 W), d rho = dD/W - (rho/W) dW.
  !! W must come from the recovery (sqrt(1 + y)): 1/(1 - v^2) loses about W^2 eps.
  pure subroutine drho_dU_point(h, rho, v, B, W, dD, dS, dB)
    real(wp), intent(in) :: h, rho, v(3), B(3), W
    real(wp), intent(out) :: dD, dS(3), dB(3)
    real(wp) :: v2, vB, B2, W2, D, Z, fy, c

    v2 = v(1)*v(1) + v(2)*v(2) + v(3)*v(3)
    vB = v(1)*B(1) + v(2)*B(2) + v(3)*B(3)
    B2 = B(1)*B(1) + B(2)*B(2) + B(3)*B(3)
    W2 = W*W
    D = rho*W
    Z = h*D*W
    fy = 0.5d0*((Z + B2)/(W2*W2) + (Z*v2 + vB*vB)/W2)
    c = rho/(2.d0*W2*fy)   ! d rho/dX = c f_X
    dD = 1.d0/W + c*(v2 + vB*vB/Z)*Z/D
    dS = -c*(v + vB*B/Z)
    dB = c*(2.d0*v2*B + vB*vB*B/Z - vB*(2.d0*Z + B2)*v/Z)
  end subroutine drho_dU_point

  !> Lab-frame energy density E = w W^2 - p + (E^2 + B^2)/2 written with the recovered W:
  !! E = Z - Theta D/W + B^2 - [B^2/W^2 + (S.B)^2/Z^2]/2, Z = h D W
  !! (E^2 = B^2 v^2 - (v.B)^2, v^2 = 1 - 1/W^2, v.B = S.B/Z).
  pure real(wp) function energy_point(theta, D, S, B, W)
    real(wp), intent(in) :: theta, D, S(3), B(3), W
    real(wp) :: Z, B2, SB

    Z  = eos_enthalpy(theta)*D*W
    B2 = B(1)*B(1) + B(2)*B(2) + B(3)*B(3)
    SB = S(1)*B(1) + S(2)*B(2) + S(3)*B(3)
    energy_point = Z - theta*D/W + B2 - 0.5d0*(B2/(W*W) + SB*SB/(Z*Z))
  end function energy_point

  !> dE/d(D, S, B) of energy_point at a recovered state. Varying (D, v) at fixed B and then B at fixed
  !! (D, v) in E = h D W - Theta D/W + (B^2 + E^2)/2 and S = (Z + B^2) v - (v.B) B gives the identity
  !!   dE = (h/W) dD + v.dS + [B/W^2 + (v.B) v].dB - Theta d rho,
  !! so dE/dD = h/W - Theta rho_D, dE/dS = v - Theta rho_S, dE/dB = B/W^2 + (v.B) v - Theta rho_B
  !! (rho_X from drho_dU_point). The chain rule through W(D, S, B) gives the same values but subtracts
  !! terms of size h W to leave h/W in dE/dD, which loses about W^2 eps. dE/d(ln D) = D dE/dD.
  pure subroutine dE_dU_point(theta, rho, v, B, W, eD, eS, eB)
    real(wp), intent(in) :: theta, rho, v(3), B(3), W
    real(wp), intent(out) :: eD, eS(3), eB(3)
    real(wp) :: h, vB, rD, rS(3), rB(3)

    h  = eos_enthalpy(theta)
    vB = v(1)*B(1) + v(2)*B(2) + v(3)*B(3)
    call drho_dU_point(h, rho, v, B, W, rD, rS, rB)
    eD = h/W - theta*rD
    eS = v - theta*rS
    eB = B/(W*W) + vB*v - theta*rB
  end subroutine dE_dU_point

  pure function rec_status_name(status) result(name)
    integer, intent(in) :: status
    character(len=16) :: name
    select case (status)
    case (rec_ok);             name = 'ok'
    case (rec_bad_input);      name = 'bad_input'
    case (rec_no_convergence); name = 'no_convergence'
    case (rec_bad_output);     name = 'bad_output'
    case (rec_superluminal);   name = 'superluminal'
    case default;              name = 'unknown'
    end select
  end function rec_status_name

  !> One line for recovery_fail.dat and stderr: step, time, global indices (x, y, z),
  !! coordinates, status, iterations, residual, D, S, B, and the last y.
  pure function rec_failure_line(istep, time, ix, iy, iz, x, yc, z, status, nit, res, D, S, B, y) result(line)
    integer, intent(in) :: istep, ix, iy, iz, status, nit
    real(wp), intent(in) :: time, x, yc, z, res, D, S(3), B(3), y
    character(len=512) :: line
    write(line, '(i10, es24.16, 3i7, 3es24.16, 1x, a16, i6, 9es24.16)') &
      istep, time, ix, iy, iz, x, yc, z, rec_status_name(status), nit, res, D, S, B, y
  end function rec_failure_line

end module srmhd_recovery
