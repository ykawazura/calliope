!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Field setting for SRMHD_COMP_ISOTH
!!          (copied from MHD_COMP_ISOTH and reduced).
!!
!! State (Fourier coefficients, layout (ikx, ikz, iky)):
!!   lnD        = ln D, D = rho W the lab-frame rest-mass density (D > 0 by construction)
!!   sx, sy, sz = S = w W^2 v + E x B, the momentum density (E = -v x B)
!!   bx, by, bz = B, the lab-frame magnetic field (k = 0: the mean field)
!! init_type: 'zero' (D = 1, S = 0, B = 0) or 'restart' (restart_dir/{lnD,sx,sy,sz,bx,by,bz}.dat and
!! time.dat, written by io.F90 save_restart or by tests/SRMHD_COMP_ISOTH/stages/gen_ic.py).
!-----------------------------------------------!
module fields
  use p3dfft
  implicit none

  public :: init_fields, finish_fields
  public :: lnD
  public :: sx, sy, sz
  public :: bx, by, bz
  public :: lnD_old
  public :: sx_old, sy_old, sz_old
  public :: bx_old, by_old, bz_old
  public :: nfields
  public :: ilnD
  public :: isx, isy, isz
  public :: ibx, iby, ibz

  private

  complex(r8), allocatable, dimension(:,:,:) :: lnD
  complex(r8), allocatable, dimension(:,:,:) :: sx, sy, sz
  complex(r8), allocatable, dimension(:,:,:) :: bx, by, bz
  complex(r8), allocatable, dimension(:,:,:) :: lnD_old
  complex(r8), allocatable, dimension(:,:,:) :: sx_old, sy_old, sz_old
  complex(r8), allocatable, dimension(:,:,:) :: bx_old, by_old, bz_old
  character(100) :: init_type

  ! Field index
  integer, parameter :: nfields = 7
  integer, parameter :: ilnD = 1
  integer, parameter :: isx  = 2, isy = 3, isz = 4
  integer, parameter :: ibx  = 5, iby = 6, ibz = 7

contains


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Initialization of fields
!-----------------------------------------------!
  subroutine init_fields
    use grid, only: ikx_st, iky_st, ikz_st, ikx_en, iky_en, ikz_en
    use params, only: inputfile
    implicit none
    complex(r8), allocatable, dimension(:,:,:) :: src

    allocate(src(ikx_st:ikx_en, ikz_st:ikz_en, iky_st:iky_en), source=(0.d0, 0.d0))
    allocate(lnD    , source=src)
    allocate(sx     , source=src)
    allocate(sy     , source=src)
    allocate(sz     , source=src)
    allocate(bx     , source=src)
    allocate(by     , source=src)
    allocate(bz     , source=src)
    allocate(lnD_old, source=src)
    allocate(sx_old , source=src)
    allocate(sy_old , source=src)
    allocate(sz_old , source=src)
    allocate(bx_old , source=src)
    allocate(by_old , source=src)
    allocate(bz_old , source=src)
    deallocate(src)

    call read_parameters(inputfile)

    if(init_type == 'zero') then
      call init_zero
    elseif(init_type == 'restart') then
      call restart
    else
      print *, 'SRMHD_COMP_ISOTH: unknown init_type (zero or restart): ', trim(init_type)
      error stop 1
    endif

  end subroutine init_fields


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Read inputfile for initial condition
!!          (a group that exists but cannot be read
!!          stops the run)
!-----------------------------------------------!
  subroutine read_parameters(filename)
    use file, only: get_unused_unit
    implicit none
    character(len=100), intent(in) :: filename
    integer  :: unit, ierr

    namelist /initial_condition/ init_type

    !vvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvv!
    !v    used only when the corresponding value   v!
    !v    does not exist in the input file         v!
    !vvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvv!
    init_type = 'zero'
    !^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^!

    call get_unused_unit (unit)
    open(unit=unit,file=filename,status='old')

    read(unit,nml=initial_condition,iostat=ierr)
    if (ierr < 0) write(*,*) "Reading initial_condition failed (not found; init_type = 'zero')"
    if (ierr > 0) then
      write(*,*) 'SRMHD_COMP_ISOTH: error in &initial_condition (iostat > 0)'
      error stop 1
    endif
    close(unit)

  end subroutine read_parameters


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Zero initialization: D = 1 (ln D = 0),
!!          S = 0, B = 0
!-----------------------------------------------!
  subroutine init_zero
    use mp, only: proc0
    implicit none

    if(proc0) then
      print *, 'Zero initialization'
    endif

    lnD = 0.d0 ! D = 1

    sx = 0.d0
    sy = 0.d0
    sz = 0.d0
    bx = 0.d0
    by = 0.d0
    bz = 0.d0

    lnD_old = lnD
    sx_old  = sx
    sy_old  = sy
    sz_old  = sz
    bx_old  = bx
    by_old  = by
    bz_old  = bz

  end subroutine init_zero


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Restart
!-----------------------------------------------!
  subroutine restart
    use mp, only: proc0
    use time, only: tt
    use grid, only: nkx, nky, nkz
    use grid, only: ikx_st, iky_st, ikz_st, ikx_en, iky_en, ikz_en
    use params, only: restart_dir
    use file, only: open_input_file, close_file
    use mpiio, only: mpiio_read_one
    use shearing_box, only: tsc
    implicit none
    integer :: time_unit
    integer, dimension(3) :: sizes, subsizes, starts

    if(proc0) then
      print *, 'Restart'
    endif

    !vvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvv!
    !v                   Read time                 v!
    !vvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvv!
    call open_input_file (time_unit, trim(restart_dir)//'time.dat')
    read (unit=time_unit, fmt=*)
    read (unit=time_unit, fmt="(100es30.21)") tt, tsc
    call close_file (time_unit)
    !^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^!

    !vvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvv!
    !v               Read Binary file              v!
    !vvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvv!
    sizes(1) = nkx
    sizes(2) = nkz
    sizes(3) = nky
    subsizes(1) = ikx_en - ikx_st + 1
    subsizes(2) = ikz_en - ikz_st + 1
    subsizes(3) = iky_en - iky_st + 1
    starts(1) = ikx_st - 1
    starts(2) = ikz_st - 1
    starts(3) = iky_st - 1

    call mpiio_read_one(lnD, sizes, subsizes, starts, trim(restart_dir)//'lnD.dat')
    call mpiio_read_one(sx , sizes, subsizes, starts, trim(restart_dir)//'sx.dat')
    call mpiio_read_one(sy , sizes, subsizes, starts, trim(restart_dir)//'sy.dat')
    call mpiio_read_one(sz , sizes, subsizes, starts, trim(restart_dir)//'sz.dat')
    call mpiio_read_one(bx , sizes, subsizes, starts, trim(restart_dir)//'bx.dat')
    call mpiio_read_one(by , sizes, subsizes, starts, trim(restart_dir)//'by.dat')
    call mpiio_read_one(bz , sizes, subsizes, starts, trim(restart_dir)//'bz.dat')

    lnD_old = lnD
    sx_old  = sx
    sy_old  = sy
    sz_old  = sz
    bx_old  = bx
    by_old  = by
    bz_old  = bz
  end subroutine restart


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Finalization of Fields
!-----------------------------------------------!
  subroutine finish_fields
    use srmhd_util, only: report_timers
    implicit none

    call report_timers

    deallocate(lnD)
    deallocate(sx)
    deallocate(sy)
    deallocate(sz)
    deallocate(bx)
    deallocate(by)
    deallocate(bz)
    deallocate(lnD_old)
    deallocate(sx_old)
    deallocate(sy_old)
    deallocate(sz_old)
    deallocate(bx_old)
    deallocate(by_old)
    deallocate(bz_old)

  end subroutine finish_fields

end module fields
