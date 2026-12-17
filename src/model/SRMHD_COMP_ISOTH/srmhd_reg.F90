!-----------------------------------------------!
!> @author  YK
!! @date    5 Dec 2026
!! @brief   Jump-sensor regularization of SRMHD_COMP_ISOTH (v2, RJD;
!!          &reg_parameters, reg_on = T).
!!
!!          A non-causal numerical regularization. The added terms are
!!          parabolic (infinite signal speed even in the continuum), so they
!!          are not a causal physical dissipation. nu <= reg_C2*Delta is the
!!          bound of the LLF numerical viscosity |lambda| Delta/2 for signal
!!          speeds bounded by c = 1 (reg_C2 = 0.5).
!!
!!            d ln D/dt += (1/D) div(nu grad D)         (form D)
!!            d S_i/dt  += sum_j d_j(nu d_j S_i)
!!            d B/dt    += -curl(nu curl B)            (keeps div B)
!!
!!            nu  = reg_C2*Delta*<phi>,  phi = clip(2J - 1, 0, 1),
!!            J   = max over the active neighbors of |ln rho - ln rho_nb|,
!!            <>  = 3-point local max in y, z, x, then [1,2,1]/4 in y, z, x
!!                  (pass_1d and exchange_halo of
!!                  MHD_COMP_ISOTH/shock_viscosity.F90, copied; the parent
!!                  is not changed).
!!          At every grid point each pass uses the same operands in the same
!!          order, irrespective of the MPI decomposition, so nu for a given
!!          ln rho does not depend on the decomposition (bitwise).
!!
!!          Products with nu are taken in real space, d_j = F^-1 i k_j F with
!!          k_j = 0 at the Nyquist mode. No filter inside the terms; the filter
!!          of the time integration applies to the sum. The Fourier
!!          pseudo-spectral method couples all grid points in any case; that
!!          is a property of the discretization, separate from the causality
!!          of the continuum equations.
!!
!!          Explicit step: dt_reg = cfl_reg/(reg_C2*Delta*K2max),
!!          K2max = sum_d max k_d^2 over the grid (Nyquist excluded).
!!
!!          FFTs of reg_rhs with nu > 0 somewhere, 3D: ftran 17, btran 16
!!          (momentum 9 + 9, induction 3 + 3, density 5 + 4); reg_real_terms
!!          (budget): btran 7. With nu = 0 everywhere the terms are skipped.
!!
!!          The equations, the sensor and the order of the operations follow
!!          the numpy copy tests/SRMHD_COMP_ISOTH/stages/srmhd_reg.py
!!          (RegMap('RJD')).
!-----------------------------------------------!
module srmhd_reg
  use p3dfft
  use fields, only: nfields, ilnD, isx, isy, isz, ibx, iby, ibz
  implicit none
  private
  include 'mpif.h'

  public init_reg, reg_rhs, reg_real_terms
  public dt_reg, reg_active, reg_terms, reg_r
  public reg_nu_max, reg_frac, reg_rlnd_max

  logical  :: initialized = .false.
  real(r8) :: reg_delta = 0.d0      ! Delta (equal in the active directions)
  real(r8) :: reg_K2max = 0.d0      ! sum_d max k_d^2
  real(r8) :: dt_reg = 0.d0         ! cfl_reg/(reg_C2*Delta*K2max)
  logical  :: reg_active = .false.  ! nu > 0 somewhere in the last call of reg_rhs
  ! statistics of the last call of reg_rhs with want_stats: max nu/(reg_C2*Delta), fraction of the
  ! points with nu > 0, max |R_lnD| (the ln D term in real space)
  real(r8) :: reg_nu_max = 0.d0, reg_frac = 0.d0, reg_rlnd_max = 0.d0

  complex(r8), allocatable, dimension(:,:,:,:) :: reg_terms ! Fourier right-hand sides (ikx, ikz, iky, n)
  real(r8)   , allocatable, dimension(:,:,:,:) :: reg_r     ! F^-1(M reg_terms), for the budget
  complex(r8), allocatable, dimension(:,:,:)   :: ck, dk    ! work (Fourier)
  real(r8)   , allocatable, dimension(:,:,:)   :: nu_r, wr, lr ! nu, work, ln rho (real space)

  ! neighbor ranks of the halo exchange
  logical :: split_z, split_x
  integer :: proc_zlo, proc_zhi, proc_xlo, proc_xhi

contains


!-----------------------------------------------!
!> @author  YK
!! @date    5 Dec 2026
!! @brief   Delta, K2max, dt_reg, the neighbor
!!          ranks and the arrays (reg_on or
!!          reg_selftest only). With reg_selftest
!!          the self test is written and the run
!!          stops. Called after init_srmhd_util.
!-----------------------------------------------!
  subroutine init_reg
    use grid, only: nlx, nly, nlz, dlx, dly, dlz, idx2procid
    use grid, only: ikx_st, iky_st, ikz_st, ikx_en, iky_en, ikz_en
    use grid, only: ilx_st, ily_st, ilz_st, ilx_en, ily_en, ilz_en
    use params, only: reg_on, reg_C2, cfl_reg, reg_selftest, budget
    use mp, only: proc0, finish_mp
    use srmhd_util, only: kx_d, ky_d, kz_d, active_x, active_y, active_z, abort_run
    implicit none
    real(r8) :: dl(3)
    integer :: nd

    if(initialized) return
    initialized = .true.
    if(.not. (reg_on .or. reg_selftest)) return

    ! Delta: the first active direction in the order y, z, x (as the numpy copy); must be the same in all
    nd = 0
    dl = 0.d0
    if(active_y) then
      nd = nd + 1
      dl(nd) = dly
    endif
    if(active_z) then
      nd = nd + 1
      dl(nd) = dlz
    endif
    if(active_x) then
      nd = nd + 1
      dl(nd) = dlx
    endif
    if(nd == 0) call abort_run('srmhd_reg: no active direction')
    reg_delta = dl(1)
    if(any(abs(dl(1:nd) - reg_delta) > 1.d-12*reg_delta)) &
      call abort_run('srmhd_reg: Delta differs between the active directions')

    ! kx_d, ky_d, kz_d hold all modes of the grid; 0 at the Nyquist mode and in the inactive directions
    reg_K2max = maxval(kx_d**2) + maxval(ky_d**2) + maxval(kz_d**2)
    dt_reg = cfl_reg/(reg_C2*reg_delta*reg_K2max)

    ! y must be local in real space
    if(ily_st /= 1 .or. ily_en /= nly) call abort_run('srmhd_reg: y is not local in real space')

    ! neighbor ranks (real space is a tensor product of z and x slabs)
    split_z = (ilz_en - ilz_st + 1) /= nlz
    split_x = (ilx_en - ilx_st + 1) /= nlx
    proc_zlo = idx2procid(mod(ilz_st - 2 + nlz, nlz) + 1, ilx_st, 'r')
    proc_zhi = idx2procid(mod(ilz_en         , nlz) + 1, ilx_st, 'r')
    proc_xlo = idx2procid(ilz_st, mod(ilx_st - 2 + nlx, nlx) + 1, 'r')
    proc_xhi = idx2procid(ilz_st, mod(ilx_en         , nlx) + 1, 'r')

    allocate(reg_terms(ikx_st:ikx_en, ikz_st:ikz_en, iky_st:iky_en, nfields), source=(0.d0, 0.d0))
    allocate(ck(ikx_st:ikx_en, ikz_st:ikz_en, iky_st:iky_en), source=(0.d0, 0.d0))
    allocate(dk(ikx_st:ikx_en, ikz_st:ikz_en, iky_st:iky_en), source=(0.d0, 0.d0))
    allocate(nu_r(ily_st:ily_en, ilz_st:ilz_en, ilx_st:ilx_en), source=0.d0)
    allocate(wr  (ily_st:ily_en, ilz_st:ilz_en, ilx_st:ilx_en), source=0.d0)
    allocate(lr  (ily_st:ily_en, ilz_st:ilz_en, ilx_st:ilx_en), source=0.d0)
    if(budget) allocate(reg_r(ily_st:ily_en, ilz_st:ilz_en, ilx_st:ilx_en, nfields), source=0.d0)

    if(proc0) then
      print *
      print '("  regularization (v2, non-causal, jump sensor RJD): reg_on = ", l2, &
             &", reg_C2 = ", es12.4, ", cfl_reg = ", es12.4)', reg_on, reg_C2, cfl_reg
      print '("                   Delta = ", es24.16, ", K2max = ", es24.16, ", dt_reg = ", es24.16)', &
             reg_delta, reg_K2max, dt_reg
      print *
    endif

    if(reg_selftest) then
      call selftest
      call finish_mp
      stop
    endif

  end subroutine init_reg


!-----------------------------------------------!
!> @author  YK
!! @date    5 Dec 2026
!! @brief   Right-hand sides of the regularization
!!          (reg_terms) at the state u with the
!!          recovered rho_r and D_r. reg_active is
!!          F (and reg_terms is not set) if nu = 0
!!          everywhere. want_stats: reg_nu_max,
!!          reg_frac, reg_rlnd_max.
!-----------------------------------------------!
  subroutine reg_rhs(u, rho_r, D_r, want_stats)
    use grid, only: nlx, nly, nlz
    use grid, only: ikx_st, iky_st, ikz_st, ikx_en, iky_en, ikz_en
    use grid, only: ilx_st, ily_st, ilz_st, ilx_en, ily_en, ilz_en
    use params, only: zi, reg_C2, reg_stage_stats
    use mp, only: max_allreduce, sum_allreduce
    use srmhd_util, only: kx_d, ky_d, kz_d, active_x, active_y, active_z
    use srmhd_util, only: record_reg_stage_stats
    implicit none
    complex(r8), dimension(ikx_st:, ikz_st:, iky_st:, :), intent(in) :: u
    real(r8), dimension(ily_st:, ilz_st:, ilx_st:), intent(in) :: rho_r, D_r
    logical, intent(in) :: want_stats
    real(r8) :: rn, numax, cnt, rmax
    complex(r8) :: e1, e2, e3
    logical :: act(3)
    integer :: i, j, k, n, d

    rn = 1.d0/(dble(nlx)*dble(nly)*dble(nlz))
    act = (/active_x, active_y, active_z/) ! the sums over d run over x, y, z (as the numpy copy)

    ! 1. nu from ln rho
    !$omp parallel do private(j, k) schedule(static)
    do i = ilx_st, ilx_en
      do k = ilz_st, ilz_en
        do j = ily_st, ily_en
          lr(j,k,i) = log(rho_r(j,k,i))
        enddo
      enddo
    enddo
    !$omp end parallel do
    call reg_nu(lr, nu_r)

    numax = maxval(nu_r)
    call max_allreduce(numax)
    reg_active = numax > 0.d0
    if(reg_stage_stats) call record_reg_stage_stats(numax/(reg_C2*reg_delta), reg_active)
    if(want_stats) then
      reg_nu_max = numax/(reg_C2*reg_delta)
      cnt = dble(count(nu_r > 0.d0))
      call sum_allreduce(cnt)
      reg_frac = cnt/(dble(nlx)*dble(nly)*dble(nlz))
      reg_rlnd_max = 0.d0
    endif
    if(.not. reg_active) return

    ! 2. momentum: sum_j i k_j rn F(nu F^-1(i k_j S_i))
    do n = isx, isz
      reg_terms(:,:,:,n) = (0.d0, 0.d0)
      do d = 1, 3
        if(.not. act(d)) cycle
        call apply_ikd(u(:,:,:,n), d, 1.d0, .false., ck)
        call nu_times(ck)
        call apply_ikd(ck, d, rn, .true., reg_terms(:,:,:,n))
      enddo
    enddo

    ! 3. induction: E = rn F(nu F^-1(i k x B)) into reg_terms(ibx:ibz), then -i k x E in place
    do n = 1, 3
      select case(n)
      case(1)
        !$omp parallel do private(i, k) schedule(static)
        do j = iky_st, iky_en
          do k = ikz_st, ikz_en
            do i = ikx_st, ikx_en
              ck(i,k,j) = zi*(ky_d(j)*u(i,k,j,ibz) - kz_d(k)*u(i,k,j,iby))
            enddo
          enddo
        enddo
        !$omp end parallel do
      case(2)
        !$omp parallel do private(i, k) schedule(static)
        do j = iky_st, iky_en
          do k = ikz_st, ikz_en
            do i = ikx_st, ikx_en
              ck(i,k,j) = zi*(kz_d(k)*u(i,k,j,ibx) - kx_d(i)*u(i,k,j,ibz))
            enddo
          enddo
        enddo
        !$omp end parallel do
      case default
        !$omp parallel do private(i, k) schedule(static)
        do j = iky_st, iky_en
          do k = ikz_st, ikz_en
            do i = ikx_st, ikx_en
              ck(i,k,j) = zi*(kx_d(i)*u(i,k,j,iby) - ky_d(j)*u(i,k,j,ibx))
            enddo
          enddo
        enddo
        !$omp end parallel do
      end select
      call nu_times(ck)
      !$omp parallel do private(i, k) schedule(static)
      do j = iky_st, iky_en
        do k = ikz_st, ikz_en
          do i = ikx_st, ikx_en
            reg_terms(i,k,j,ibx + n - 1) = rn*ck(i,k,j)
          enddo
        enddo
      enddo
      !$omp end parallel do
    enddo
    !$omp parallel do private(i, k, e1, e2, e3) schedule(static)
    do j = iky_st, iky_en
      do k = ikz_st, ikz_en
        do i = ikx_st, ikx_en
          e1 = reg_terms(i,k,j,ibx)
          e2 = reg_terms(i,k,j,iby)
          e3 = reg_terms(i,k,j,ibz)
          reg_terms(i,k,j,ibx) = -zi*(ky_d(j)*e3 - kz_d(k)*e2)
          reg_terms(i,k,j,iby) = -zi*(kz_d(k)*e1 - kx_d(i)*e3)
          reg_terms(i,k,j,ibz) = -zi*(kx_d(i)*e2 - ky_d(j)*e1)
        enddo
      enddo
    enddo
    !$omp end parallel do

    ! 4. density, form D: R_lnD = F^-1(sum_d i k_d rn F(nu F^-1(i k_d Dk)))/D, Dk = rn F(D)
    wr = D_r ! ftran may overwrite its input
    call p3dfft_ftran_r2c(wr, dk, 'fft')
    dk = rn*dk
    reg_terms(:,:,:,ilnD) = (0.d0, 0.d0)
    do d = 1, 3
      if(.not. act(d)) cycle
      call apply_ikd(dk, d, 1.d0, .false., ck)
      call nu_times(ck)
      call apply_ikd(ck, d, rn, .true., reg_terms(:,:,:,ilnD))
    enddo
    ck = reg_terms(:,:,:,ilnD) ! btran destroys its input
    call p3dfft_btran_c2r(ck, wr, 'tff')
    !$omp parallel do private(j, k) schedule(static)
    do i = ilx_st, ilx_en
      do k = ilz_st, ilz_en
        do j = ily_st, ily_en
          wr(j,k,i) = wr(j,k,i)/D_r(j,k,i)
        enddo
      enddo
    enddo
    !$omp end parallel do
    if(want_stats) then
      rmax = maxval(abs(wr))
      call max_allreduce(rmax)
      reg_rlnd_max = rmax
    endif
    call p3dfft_ftran_r2c(wr, reg_terms(:,:,:,ilnD), 'fft')
    reg_terms(:,:,:,ilnD) = rn*reg_terms(:,:,:,ilnD)

  end subroutine reg_rhs


!-----------------------------------------------!
!> @author  YK
!! @date    5 Dec 2026
!! @brief   reg_r(:,:,:,n) = F^-1(M_n reg_terms_n)
!!          with M_n the filter if filt_on(n), for
!!          the budget (7 btran). Call only after
!!          reg_rhs with reg_active = T and budget.
!-----------------------------------------------!
  subroutine reg_real_terms(filt_on)
    use grid, only: ikx_st, iky_st, ikz_st, ikx_en, iky_en, ikz_en
    use dealias, only: filter
    implicit none
    logical, intent(in) :: filt_on(nfields)
    real(r8) :: ff
    integer :: i, j, k, n

    do n = 1, nfields
      !$omp parallel do private(i, k, ff) schedule(static)
      do j = iky_st, iky_en
        do k = ikz_st, ikz_en
          do i = ikx_st, ikx_en
            ff = merge(filter(i,k,j), 1.d0, filt_on(n))
            ck(i,k,j) = ff*reg_terms(i,k,j,n)
          enddo
        enddo
      enddo
      !$omp end parallel do
      call p3dfft_btran_c2r(ck, reg_r(:,:,:,n), 'tff')
    enddo

  end subroutine reg_real_terms


!-----------------------------------------------!
!> @author  YK
!! @date    5 Dec 2026
!! @brief   b = i k_d a (accum = F) or
!!          b = b + i k_d (s a) (accum = T),
!!          d = 1, 2, 3 for x, y, z
!-----------------------------------------------!
  subroutine apply_ikd(a, d, s, accum, b)
    use grid, only: ikx_st, iky_st, ikz_st, ikx_en, iky_en, ikz_en
    use params, only: zi
    use srmhd_util, only: kx_d, ky_d, kz_d
    implicit none
    complex(r8), dimension(ikx_st:, ikz_st:, iky_st:), intent(in) :: a
    integer, intent(in) :: d
    real(r8), intent(in) :: s
    logical, intent(in) :: accum
    complex(r8), dimension(ikx_st:, ikz_st:, iky_st:), intent(inout) :: b
    real(r8) :: e(3), kk
    integer :: i, j, k

    ! kk = k_d exactly (the other two products are +0)
    e = 0.d0
    e(d) = 1.d0
    if(accum) then
      !$omp parallel do private(i, k, kk) schedule(static)
      do j = iky_st, iky_en
        do k = ikz_st, ikz_en
          do i = ikx_st, ikx_en
            kk = e(1)*kx_d(i) + e(2)*ky_d(j) + e(3)*kz_d(k)
            b(i,k,j) = b(i,k,j) + zi*kk*(s*a(i,k,j))
          enddo
        enddo
      enddo
      !$omp end parallel do
    else
      !$omp parallel do private(i, k, kk) schedule(static)
      do j = iky_st, iky_en
        do k = ikz_st, ikz_en
          do i = ikx_st, ikx_en
            kk = e(1)*kx_d(i) + e(2)*ky_d(j) + e(3)*kz_d(k)
            b(i,k,j) = zi*kk*a(i,k,j)
          enddo
        enddo
      enddo
      !$omp end parallel do
    endif

  end subroutine apply_ikd


!-----------------------------------------------!
!> @author  YK
!! @date    5 Dec 2026
!! @brief   c <- F(nu F^-1 c) (unnormalized
!!          ftran; one btran and one ftran)
!-----------------------------------------------!
  subroutine nu_times(c)
    use grid, only: ikx_st, iky_st, ikz_st
    use grid, only: ilx_st, ily_st, ilz_st, ilx_en, ily_en, ilz_en
    implicit none
    complex(r8), dimension(ikx_st:, ikz_st:, iky_st:), intent(inout) :: c
    integer :: i, j, k

    call p3dfft_btran_c2r(c, wr, 'tff')
    !$omp parallel do private(j, k) schedule(static)
    do i = ilx_st, ilx_en
      do k = ilz_st, ilz_en
        do j = ily_st, ily_en
          wr(j,k,i) = nu_r(j,k,i)*wr(j,k,i)
        enddo
      enddo
    enddo
    !$omp end parallel do
    call p3dfft_ftran_r2c(wr, c, 'fft')

  end subroutine nu_times


!-----------------------------------------------!
!> @author  YK
!! @date    5 Dec 2026
!! @brief   nu = reg_C2*Delta*<clip(2J - 1, 0, 1)>
!!          from ln rho (lrr is not changed)
!-----------------------------------------------!
  subroutine reg_nu(lrr, nu)
    use grid, only: ilx_st, ily_st, ilz_st
    use params, only: reg_C2
    use srmhd_util, only: active_x, active_y, active_z
    implicit none
    real(r8), dimension(ily_st:, ilz_st:, ilx_st:), intent(inout) :: lrr
    real(r8), dimension(ily_st:, ilz_st:, ilx_st:), intent(inout) :: nu
    character(len=1), parameter :: dirs(3) = (/'y', 'z', 'x'/)
    logical :: act(3)
    integer :: n

    act = (/active_y, active_z, active_x/)

    ! J: maximum over the active neighbors of |ln rho_nb - ln rho|
    nu = 0.d0
    do n = 1, 3
      if(act(n)) call pass_1d(lrr, dirs(n), 'j', nu)
    enddo

    ! phi = clip(2J - 1, 0, 1), then <phi>
    nu = min(max(2.d0*nu - 1.d0, 0.d0), 1.d0)
    do n = 1, 3
      if(act(n)) call pass_1d(nu, dirs(n), 'm')
    enddo
    do n = 1, 3
      if(act(n)) call pass_1d(nu, dirs(n), 's')
    enddo

    nu = (reg_C2*reg_delta)*nu

  end subroutine reg_nu


!-----------------------------------------------!
!> @author  YK
!! @date    5 Dec 2026
!! @brief   One 3-point pass in direction dir
!!          (copy of the parent's pass_1d with 'j')
!!          op = 'm': f_j <- max(f_{j-1}, f_j, f_{j+1})
!!          op = 's': f_j <- (f_{j-1} + 2 f_j + f_{j+1})/4,
!!                    evaluated as 0.5*(f_j + 0.5*(f_{j-1} + f_{j+1}))
!!                    so that a uniform field is kept exactly
!!          op = 'j': jm_j <- max(jm_j, |f_{j-1} - f_j|, |f_{j+1} - f_j|),
!!                    f unchanged
!-----------------------------------------------!
  subroutine pass_1d(f, dir, op, jm)
    use grid, only: ilx_st, ily_st, ilz_st, ilx_en, ily_en, ilz_en
    use srmhd_util, only: abort_run
    implicit none
    real(r8), dimension(ily_st:, ilz_st:, ilx_st:), intent(inout) :: f
    character(len=1), intent(in) :: dir, op
    real(r8), dimension(ily_st:, ilz_st:, ilx_st:), intent(inout), optional :: jm
    real(r8), allocatable, dimension(:,:,:) :: g
    integer :: i, j, k, dj, dk, di

    if(op == 'j' .and. .not. present(jm)) call abort_run('srmhd_reg: pass_1d: jm is missing')

    dj = 0; dk = 0; di = 0
    select case(dir)
    case('y')
      dj = 1
    case('z')
      dk = 1
    case('x')
      di = 1
    end select

    ! g = f extended by one halo layer in direction dir
    allocate(g(ily_st - dj:ily_en + dj, ilz_st - dk:ilz_en + dk, ilx_st - di:ilx_en + di))
    g(ily_st:ily_en, ilz_st:ilz_en, ilx_st:ilx_en) = f

    select case(dir)
    case('y') ! always local
      g(ily_st - 1, :, :) = f(ily_en, :, :)
      g(ily_en + 1, :, :) = f(ily_st, :, :)
    case('z')
      if(split_z) then
        call exchange_halo(f(:, ilz_st, :), f(:, ilz_en, :), g(:, ilz_st - 1, :), g(:, ilz_en + 1, :), &
                           proc_zlo, proc_zhi)
      else
        g(:, ilz_st - 1, :) = f(:, ilz_en, :)
        g(:, ilz_en + 1, :) = f(:, ilz_st, :)
      endif
    case('x')
      if(split_x) then
        call exchange_halo(f(:, :, ilx_st), f(:, :, ilx_en), g(:, :, ilx_st - 1), g(:, :, ilx_en + 1), &
                           proc_xlo, proc_xhi)
      else
        g(:, :, ilx_st - 1) = f(:, :, ilx_en)
        g(:, :, ilx_en + 1) = f(:, :, ilx_st)
      endif
    end select

    select case(op)
    case('m')
      do i = ilx_st, ilx_en
        do k = ilz_st, ilz_en
          do j = ily_st, ily_en
            f(j,k,i) = max(g(j-dj,k-dk,i-di), g(j,k,i), g(j+dj,k+dk,i+di))
          enddo
        enddo
      enddo
    case('s')
      do i = ilx_st, ilx_en
        do k = ilz_st, ilz_en
          do j = ily_st, ily_en
            f(j,k,i) = 0.5d0*(g(j,k,i) + 0.5d0*(g(j-dj,k-dk,i-di) + g(j+dj,k+dk,i+di)))
          enddo
        enddo
      enddo
    case('j')
      do i = ilx_st, ilx_en
        do k = ilz_st, ilz_en
          do j = ily_st, ily_en
            jm(j,k,i) = max(jm(j,k,i), abs(g(j-dj,k-dk,i-di) - g(j,k,i)), abs(g(j+dj,k+dk,i+di) - g(j,k,i)))
          enddo
        enddo
      enddo
    case default
      call abort_run('srmhd_reg: pass_1d: unknown op')
    end select

    deallocate(g)

  end subroutine pass_1d


!-----------------------------------------------!
!> @author  YK
!! @date    5 Dec 2026
!! @brief   Exchange one boundary plane with the
!!          neighbor ranks (periodic; copy of the
!!          parent's exchange_halo)
!!          face_lo/hi: own lowest/highest plane
!!          halo_lo/hi: plane below/above own range
!-----------------------------------------------!
  subroutine exchange_halo(face_lo, face_hi, halo_lo, halo_hi, proc_lo, proc_hi)
    implicit none
    real(r8), dimension(:,:), intent(in ) :: face_lo, face_hi
    real(r8), dimension(:,:), intent(out) :: halo_lo, halo_hi
    integer, intent(in) :: proc_lo, proc_hi
    real(r8), allocatable, dimension(:,:) :: sbuf, rbuf
    integer :: n, ierr
    integer :: status(MPI_STATUS_SIZE)

    n = size(face_lo)
    allocate(sbuf, mold=face_lo)
    allocate(rbuf, mold=face_lo)

    ! own highest plane -> lower halo of proc_hi
    sbuf = face_hi
    call MPI_Sendrecv(sbuf, n, MPI_DOUBLE_PRECISION, proc_hi, 1, &
                      rbuf, n, MPI_DOUBLE_PRECISION, proc_lo, 1, MPI_COMM_WORLD, status, ierr)
    halo_lo = rbuf

    ! own lowest plane -> upper halo of proc_lo
    sbuf = face_lo
    call MPI_Sendrecv(sbuf, n, MPI_DOUBLE_PRECISION, proc_lo, 2, &
                      rbuf, n, MPI_DOUBLE_PRECISION, proc_hi, 2, MPI_COMM_WORLD, status, ierr)
    halo_hi = rbuf

    deallocate(sbuf, rbuf)

  end subroutine exchange_halo


!-----------------------------------------------!
!> @author  YK
!! @date    5 Dec 2026
!! @brief   Self test (reg_selftest = T): nu of an
!!          analytic ln rho is gathered to proc0
!!          and written with ln rho to
!!          reg_selftest.dat (es25.17). Files from
!!          different decompositions must be
!!          identical.
!!          ln rho = 0.3 sin(x + 0.3) cos(2y + 1.1)
!!                 + 0.2 sin(3z + 0.5)
!!                 + a ball of radius 4.5 cells at the
!!                   centre of the box with a jump
!!                   0.5 + 0.4 sin(x + 0.3)
!!                   (J crosses 0.5 on its surface)
!!          (lx, ly, lz of the input must be integers)
!!                 + 1.5 on the column of the cells
!!                   i in {1, 2, nlx-1, nlx} and
!!                   k in {1, 2, nlz-1, nlz} (all j),
!!                   which wraps the periodic x and z
!!                   edges (phi = 1 on its surface)
!-----------------------------------------------!
  subroutine selftest
    use grid, only: nlx, nly, nlz, xx, yy, zz
    use grid, only: ilx_st, ily_st, ilz_st, ilx_en, ily_en, ilz_en
    use params, only: reg_C2
    use mp, only: proc0, sum_reduce
    use file, only: open_output_file
    implicit none
    real(r8), allocatable, dimension(:,:,:) :: l_all, n_all
    real(r8) :: ic, jc, kc, r2, v
    integer :: i, j, k, unit

    allocate(l_all(nly, nlz, nlx), source=0.d0)
    allocate(n_all(nly, nlz, nlx), source=0.d0)

    ic = 0.5d0*dble(nlx + 1)
    jc = 0.5d0*dble(nly + 1)
    kc = 0.5d0*dble(nlz + 1)
    do i = ilx_st, ilx_en
      do k = ilz_st, ilz_en
        do j = ily_st, ily_en
          v = 0.3d0*sin(xx(i) + 0.3d0)*cos(2.d0*yy(j) + 1.1d0) + 0.2d0*sin(3.d0*zz(k) + 0.5d0)
          r2 = (dble(i) - ic)**2 + (dble(j) - jc)**2 + (dble(k) - kc)**2
          if(r2 <= 20.25d0) v = v + 0.5d0 + 0.4d0*sin(xx(i) + 0.3d0)
          if((i <= 2 .or. i >= nlx - 1) .and. (k <= 2 .or. k >= nlz - 1)) v = v + 1.5d0
          lr(j,k,i) = v
        enddo
      enddo
    enddo

    call reg_nu(lr, nu_r)

    l_all(ily_st:ily_en, ilz_st:ilz_en, ilx_st:ilx_en) = lr
    n_all(ily_st:ily_en, ilz_st:ilz_en, ilx_st:ilx_en) = nu_r
    call sum_reduce(l_all, 0) ! exact: other ranks contribute 0
    call sum_reduce(n_all, 0)

    if(proc0) then
      call open_output_file(unit, 'reg_selftest.dat')
      write(unit, '(a)') '# 1:i 2:j 3:k 4:ln rho 5:nu (reg_C2*Delta*<clip(2J - 1, 0, 1)>)'
      do i = 1, nlx
        do k = 1, nlz
          do j = 1, nly
            write(unit, '(3i6, 2es25.17)') i, j, k, l_all(j,k,i), n_all(j,k,i)
          enddo
        enddo
      enddo
      close(unit)
      print '("  reg_selftest.dat written: max nu/(reg_C2 Delta) = ", es24.16, ", points with nu > 0: ", i10)', &
            maxval(n_all)/(reg_C2*reg_delta), count(n_all > 0.d0)
    endif

    deallocate(l_all, n_all)

  end subroutine selftest

end module srmhd_reg
