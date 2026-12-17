!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Model specific subroutines of
!!          SRMHD_COMP_ISOTH. Momentum forcing is transverse
!!          to the z axis; the shearing box is unsupported.
!-----------------------------------------------!
module model_specific
  use force_common
  implicit none

  public init_model_specific

contains


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Initialize model specific subroutines
!-----------------------------------------------!
  subroutine init_model_specific
    use force, only: init_force, alloc_force, init_srmhd_force
    use shearing_box, only: init_shearing_time
    use params, only: shear
    use srmhd_util, only: init_srmhd_util, abort_run
    implicit none

    call init_shearing_time
    call init_force
    call alloc_force
    call init_srmhd_util

    call init_srmhd_force
    if(shear)  call abort_run('SRMHD_COMP_ISOTH: shear = T (shearing box) is not supported in v1')

  end subroutine init_model_specific
end module model_specific
