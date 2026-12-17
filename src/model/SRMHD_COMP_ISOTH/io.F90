!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   IO for SRMHD_COMP_ISOTH (copied from
!!          MHD_COMP_ISOTH and reduced): out3d and the
!!          restart files. No NetCDF and no 2D output
!!          in v1 (diagnostics.F90 stops the run if
!!          they are requested).
!!
!! out3d/{lnD,sx,sy,sz,bx,by,bz}.dat hold the state as it is evolved (Fourier, as the restart files;
!! mpiio_write_var leaves a gap of one record after each record, see gen_ic.py read_out3d), and
!! out3d/time.dat holds tt and tsc. The files are opened only if write_intvl_3D > 0.
!-----------------------------------------------!
module io
  use p3dfft
  use MPI
  implicit none

  public :: init_io, finish_io, loop_io_3D, save_restart

  private

  ! MPIIO for 3D
  integer, parameter :: nout3d = 7
  character(len=3), parameter :: out3d_name(nout3d) = [character(len=3) :: 'lnD', 'sx', 'sy', 'sz', &
                                                                          'bx', 'by', 'bz']
  integer :: fh(nout3d)
  integer (kind=MPI_OFFSET_KIND) :: disp(nout3d)
  integer :: out3d_time_unit
  logical :: out3d_open = .false.

contains


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Initialization of IO (out3d only if
!!          on3d; the directory out3d/ must exist)
!-----------------------------------------------!
  subroutine init_io(on3d)
    use mp, only: proc0
    use file, only: open_output_file
    implicit none
    logical, intent(in) :: on3d
    integer :: n, ierr

    if(.not. on3d) return

    do n = 1, nout3d
      call MPI_FILE_OPEN(MPI_COMM_WORLD, 'out3d/'//trim(out3d_name(n))//'.dat', &
                         MPI_MODE_CREATE+MPI_MODE_WRONLY, MPI_INFO_NULL, fh(n), ierr)
      call MPI_FILE_SET_SIZE(fh(n), 0_MPI_OFFSET_KIND, ierr)  ! guarantee overwriting
      disp(n) = 0_MPI_OFFSET_KIND
    enddo

    if(proc0) then
      call open_output_file (out3d_time_unit, 'out3d/time.dat')
    endif
    out3d_open = .true.
  end subroutine init_io


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Append 3D field via MPIIO
!-----------------------------------------------!
  subroutine loop_io_3D
    use fields, only: lnD, sx, sy, sz, bx, by, bz
    use mp, only: proc0
    use time, only: tt
    use grid, only: nkx, nky, nkz
    use grid, only: ikx_st, iky_st, ikz_st, ikx_en, iky_en, ikz_en
    use mpiio, only: mpiio_write_var
    use shearing_box, only: tsc
    use time_stamp, only: put_time_stamp, timer_io_total, timer_io_3D
    use srmhd_util, only: abort_run
    implicit none
    integer, dimension(3) :: sizes, subsizes, starts

    if(.not. out3d_open) call abort_run('SRMHD_COMP_ISOTH: loop_io_3D called without the out3d files')

    if (proc0) call put_time_stamp(timer_io_total)
    if (proc0) call put_time_stamp(timer_io_3D)

    sizes(1) = nkx
    sizes(2) = nkz
    sizes(3) = nky
    subsizes(1) = ikx_en - ikx_st + 1
    subsizes(2) = ikz_en - ikz_st + 1
    subsizes(3) = iky_en - iky_st + 1
    starts(1) = ikx_st - 1
    starts(2) = ikz_st - 1
    starts(3) = iky_st - 1

    call mpiio_write_var(fh(1), disp(1), sizes, subsizes, starts, lnD)
    call mpiio_write_var(fh(2), disp(2), sizes, subsizes, starts, sx )
    call mpiio_write_var(fh(3), disp(3), sizes, subsizes, starts, sy )
    call mpiio_write_var(fh(4), disp(4), sizes, subsizes, starts, sz )
    call mpiio_write_var(fh(5), disp(5), sizes, subsizes, starts, bx )
    call mpiio_write_var(fh(6), disp(6), sizes, subsizes, starts, by )
    call mpiio_write_var(fh(7), disp(7), sizes, subsizes, starts, bz )

    if(proc0) then
      write (unit=out3d_time_unit, fmt="(100es30.21)") tt, tsc
      flush (out3d_time_unit)
    endif

    if (proc0) call put_time_stamp(timer_io_total)
    if (proc0) call put_time_stamp(timer_io_3D)
  end subroutine loop_io_3D


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Save restart file via MPIIO
!-----------------------------------------------!
  subroutine save_restart
    use fields, only: lnD, sx, sy, sz, bx, by, bz
    use mp, only: proc0
    use grid, only: nkx, nky, nkz
    use grid, only: ikx_st, iky_st, ikz_st, ikx_en, iky_en, ikz_en
    use time, only: tt
    use params, only: restart_dir
    use file, only: open_output_file, close_file
    use mpiio, only: mpiio_write_one
    use shearing_box, only: tsc
    use time_stamp, only: put_time_stamp, timer_save_restart
    implicit none
    integer :: time_unit
    integer, dimension(3) :: sizes, subsizes, starts

    if (proc0) call put_time_stamp(timer_save_restart)

    sizes(1) = nkx
    sizes(2) = nkz
    sizes(3) = nky
    subsizes(1) = ikx_en - ikx_st + 1
    subsizes(2) = ikz_en - ikz_st + 1
    subsizes(3) = iky_en - iky_st + 1
    starts(1) = ikx_st - 1
    starts(2) = ikz_st - 1
    starts(3) = iky_st - 1

    call mpiio_write_one(lnD, sizes, subsizes, starts, trim(restart_dir)//'lnD.dat')
    call mpiio_write_one(sx , sizes, subsizes, starts, trim(restart_dir)//'sx.dat' )
    call mpiio_write_one(sy , sizes, subsizes, starts, trim(restart_dir)//'sy.dat' )
    call mpiio_write_one(sz , sizes, subsizes, starts, trim(restart_dir)//'sz.dat' )
    call mpiio_write_one(bx , sizes, subsizes, starts, trim(restart_dir)//'bx.dat' )
    call mpiio_write_one(by , sizes, subsizes, starts, trim(restart_dir)//'by.dat' )
    call mpiio_write_one(bz , sizes, subsizes, starts, trim(restart_dir)//'bz.dat' )

    if(proc0) then
      call open_output_file (time_unit, trim(restart_dir)//'time.dat')
      write (unit=time_unit, fmt="(3X, 'tt', 28X, 'tst')")
      write (unit=time_unit, fmt="(100es30.21)") tt, tsc
      call close_file (time_unit)
    endif

    if (proc0) call put_time_stamp(timer_save_restart)
  end subroutine save_restart


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Finalization of IO
!-----------------------------------------------!
  subroutine finish_io
    use mp, only: proc0
    use file, only: close_file
    implicit none
    integer :: n, ierr

    if(.not. out3d_open) return

    do n = 1, nout3d
      call MPI_FILE_CLOSE(fh(n), ierr)
    enddo
    if(proc0) then
      call close_file (out3d_time_unit)
    endif
    out3d_open = .false.

  end subroutine finish_io

end module io
