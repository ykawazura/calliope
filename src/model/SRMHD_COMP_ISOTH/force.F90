!*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*!
include "../../force_common.F90"
!*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*!

!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Forcing setting specific to SRMHD_COMP_ISOTH
!!          'force_common' supplies the stochastic process.
!!          The model projects its momentum forcing onto
!!          the transverse polarization about the z axis.
!-----------------------------------------------!
module force
  use force_common
  implicit none

  public get_force

  complex(r8), allocatable, dimension(:,:,:) :: fmx, fmx_old
  complex(r8), allocatable, dimension(:,:,:) :: fmy, fmy_old
  complex(r8), allocatable, dimension(:,:,:) :: fmz, fmz_old

contains


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Allocate the forcing arrays (zero)
!-----------------------------------------------!
  subroutine alloc_force
    use grid, only: ikx_st, iky_st, ikz_st, ikx_en, iky_en, ikz_en
    implicit none
    complex(r8), allocatable, dimension(:,:,:) :: src

    allocate(src(ikx_st:ikx_en, ikz_st:ikz_en, iky_st:iky_en), source=(0.d0,0.d0))
    allocate(fmx    , source=src)
    allocate(fmx_old, source=src)
    allocate(fmy    , source=src)
    allocate(fmy_old, source=src)
    allocate(fmz    , source=src)
    allocate(fmz_old, source=src)
    deallocate(src)
  end subroutine alloc_force


  ! Validate only the enabled path; old undriven inputs keep their semantics.
  subroutine init_srmhd_force
    use grid, only: nlx, nly, nlz
    use params, only: filter_mom
    use srmhd_util, only: abort_run, is_nonfinite
    implicit none
    integer :: i, j
    logical :: effective

    if(.not. driven) return
    if(fix_power) call abort_run('SRMHD_COMP_ISOTH: fix_power is not supported; set forcing amplitudes explicitly')
    if(elsasser) call abort_run('SRMHD_COMP_ISOTH: Elsasser forcing is not supported; use mx/my/mz')
    if(any(is_nonfinite(kmin)) .or. any(is_nonfinite(kmax))) &
      call abort_run('SRMHD_COMP_ISOTH: nonfinite forcing wavenumber band')
    if(any(kmin < 0.d0) .or. any(kmax < kmin)) &
      call abort_run('SRMHD_COMP_ISOTH: require 0 <= kmin <= kmax in each direction')
    if(nfields <= 0 .or. nk_stir <= 0) call abort_run('SRMHD_COMP_ISOTH: driven forcing has no fields or modes')
    effective = .false.
    do i = 1, nfields
      select case(trim(field_names(i)))
      case('mx', 'my', 'mz')
      case default
        call abort_run('SRMHD_COMP_ISOTH: forced_fields must use mx, my or mz')
      end select
      do j = 1, i-1
        if(trim(field_names(i)) == trim(field_names(j))) &
          call abort_run('SRMHD_COMP_ISOTH: duplicate forced field')
      enddo
      if(is_nonfinite(amplitudes(i))) call abort_run('SRMHD_COMP_ISOTH: nonfinite forcing amplitude')
      if(amplitudes(i) < 0.d0) call abort_run('SRMHD_COMP_ISOTH: forcing amplitudes must be nonnegative')
      if(is_nonfinite(real(frequencies(i),r8)) .or. is_nonfinite(aimag(frequencies(i)))) &
        call abort_run('SRMHD_COMP_ISOTH: nonfinite forcing frequency')
      if(aimag(frequencies(i)) > 0.d0) &
        call abort_run('SRMHD_COMP_ISOTH: forcing frequency must have nonpositive imaginary part')
      if(amplitudes(i) == 0.d0) cycle
      do j = 1, nk_stir
        if(filter_mom) then
          if(3*abs(kx_stir(i,j)) >= 2*(nlx/2) .or. 3*abs(ky_stir(i,j)) >= 2*(nly/2) .or. &
             3*abs(kz_stir(i,j)) >= 2*(nlz/2)) cycle
        endif
        if(trim(field_names(i)) == 'mx' .and. ky_stir(i,j) /= 0) effective = .true.
        if(trim(field_names(i)) == 'my' .and. kx_stir(i,j) /= 0) effective = .true.
      enddo
    enddo
    if(.not. effective) call abort_run('SRMHD_COMP_ISOTH: no effective transverse forcing modes')
  end subroutine init_srmhd_force


  ! Even, real projector P = e e^T, e = (-ky,kx,0)/|k_perp|.
  ! Using an odd real polarization times a Hermitian scalar would break reality.
  pure subroutine project_transverse_mode(kx, ky, fx, fy, fz)
    implicit none
    real(r8), intent(in) :: kx, ky
    complex(r8), intent(inout) :: fx, fy, fz
    real(r8) :: scale, ex, ey, norm2
    complex(r8) :: along

    ! A positive normal lower bound is needed even in fast-math: replacing
    ! zero by MERGE can be transformed into a division followed by a blend.
    ! For every nonzero normal wavenumber this is exactly max(|kx|,|ky|).
    scale = max(abs(kx), abs(ky), tiny(1.d0))
    ex = -ky/scale
    ey =  kx/scale
    ! At nonzero k_perp one normalized component has magnitude one; at zero
    ! both vanish. This clamp therefore changes no nonzero-mode projector.
    norm2 = max(ex*ex + ey*ey, 1.d0)
    along = (ex*fx + ey*fy)/norm2
    fx = ex*along
    fy = ey*along
    fz = (0.d0,0.d0)
  end subroutine project_transverse_mode


  ! Sample, but do not advance, the common forcing process. Missing field names
  ! leave get_force's argument untouched, so clear every component before reuse.
  subroutine sample_force
    use grid, only: kx, ky, ikx_st, iky_st, ikz_st, ikx_en, iky_en, ikz_en
    implicit none
    integer :: i, j, k

    fmx = (0.d0,0.d0)
    fmy = (0.d0,0.d0)
    fmz = (0.d0,0.d0)
    if(.not. driven) return
    call get_force('mx', fmx)
    call get_force('my', fmy)
    call get_force('mz', fmz)
    !$omp parallel do private(i,k) schedule(static)
    do j = iky_st, iky_en
      do k = ikz_st, ikz_en
        do i = ikx_st, ikx_en
          call project_transverse_mode(kx(i), ky(j), fmx(i,k,j), fmy(i,k,j), fmz(i,k,j))
        enddo
      enddo
    enddo
    !$omp end parallel do
  end subroutine sample_force

end module force
