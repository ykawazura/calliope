!*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*!
include "../../diagnostics_common.F90"
!*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~*!

!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Diagnostics for SRMHD_COMP_ISOTH.
!!
!! v1 writes the time series (conservation.dat, budget.dat) from advance.F90 and the full state to
!! out3d/ (io.F90). The NetCDF time series and spectra (write_intvl), the 2D cuts (write_intvl_2D),
!! k_par, SF2, the shell-to-shell transfer and the series of modes are not implemented; a positive
!! interval for any of them stops the run at the start instead of being ignored.
!-----------------------------------------------!
module diagnostics
  use diagnostics_common
  use p3dfft
  implicit none

  public :: init_diagnostics, finish_diagnostics
  public :: loop_diagnostics, loop_diagnostics_2D, loop_diagnostics_kpar, loop_diagnostics_SF2
  public :: loop_diagnostics_nltrans

  private
contains


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Initialization of diagnostics
!-----------------------------------------------!
  subroutine init_diagnostics
    use params, only: inputfile
    use diagnostics_common, only: read_parameters
    use diagnostics_common, only: init_polar_spectrum_2d, init_polar_spectrum_3d
    use io, only: init_io
    use grid, only: nlz
    use srmhd_util, only: abort_run
    implicit none

    call read_parameters(inputfile)

    if(write_intvl > 0.d0) &
      call abort_run('SRMHD_COMP_ISOTH: write_intvl > 0 (NetCDF time series and spectra) is not implemented in v1')
    if(write_intvl_2D > 0.d0) &
      call abort_run('SRMHD_COMP_ISOTH: write_intvl_2D > 0 is not implemented in v1')
    if(write_intvl_kpar > 0.d0 .or. write_intvl_SF2 > 0.d0 .or. write_intvl_nltrans > 0.d0) &
      call abort_run('SRMHD_COMP_ISOTH: write_intvl_kpar, _SF2 and _nltrans are not implemented in v1')
    if(series_output) &
      call abort_run('SRMHD_COMP_ISOTH: output_modes (series of modes) is not implemented in v1')

    ! kpbin is deallocated by finish_diagnostics (diagnostics_common)
    if(nlz == 2) then
      call init_polar_spectrum_2d
    else
      call init_polar_spectrum_3d
    endif
    call init_io(write_intvl_3D > 0.d0)
  end subroutine init_diagnostics


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Not implemented (init_diagnostics stops
!!          the run if the interval is positive)
!-----------------------------------------------!
  subroutine loop_diagnostics
    use srmhd_util, only: abort_run
    implicit none
    call abort_run('SRMHD_COMP_ISOTH: loop_diagnostics is not implemented in v1')
  end subroutine loop_diagnostics

  subroutine loop_diagnostics_2D
    use srmhd_util, only: abort_run
    implicit none
    call abort_run('SRMHD_COMP_ISOTH: loop_diagnostics_2D is not implemented in v1')
  end subroutine loop_diagnostics_2D

  subroutine loop_diagnostics_SF2
    use srmhd_util, only: abort_run
    implicit none
    call abort_run('SRMHD_COMP_ISOTH: loop_diagnostics_SF2 is not implemented in v1')
  end subroutine loop_diagnostics_SF2

  subroutine loop_diagnostics_kpar
    use srmhd_util, only: abort_run
    implicit none
    call abort_run('SRMHD_COMP_ISOTH: loop_diagnostics_kpar is not implemented in v1')
  end subroutine loop_diagnostics_kpar

  subroutine loop_diagnostics_nltrans
    use srmhd_util, only: abort_run
    implicit none
    call abort_run('SRMHD_COMP_ISOTH: loop_diagnostics_nltrans is not implemented in v1')
  end subroutine loop_diagnostics_nltrans

end module diagnostics
