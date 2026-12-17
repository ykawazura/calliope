! Compile dependency stubs with -DFORCING_STUBS, then the actual model
! force.F90 (including actual force_common.F90), then this driver without
! the macro. No MPI, FFT or solver execution is involved.
#ifdef FORCING_STUBS
module p3dfft
  implicit none
  integer, parameter :: r8 = kind(1.d0)
end module p3dfft

module MPI
  implicit none
end module MPI

module params
  use p3dfft, only: r8
  implicit none
  real(r8), parameter :: pi = acos(-1.d0)
  complex(r8), parameter :: zi = (0.d0,1.d0)
  logical :: filter_mom = .true.
  character(len=100) :: inputfile
end module params

module grid
  use p3dfft, only: r8
  use params, only: pi
  implicit none
  integer, parameter :: nkx=8, nky=5, nkz=8
  integer :: nlx=8, nly=8, nlz=8
  integer :: nlxc=8, nlyc=8, nlzc=8
  integer :: ikx_st=1, ikx_en=8, iky_st=1, iky_en=5, ikz_st=1, ikz_en=8
  integer :: ikx(8), iky(5), ikz(8)
  real(r8) :: kx(8), ky(5), kz(8), lz=2*pi
contains
  subroutine init_grid
    integer :: i
    do i=1,8
      ikx(i)=i-1
      if(i>5) ikx(i)=i-9
    enddo
    ikz=ikx
    iky=[0,1,2,3,4]
    kx=real(ikx,r8); ky=real(iky,r8); kz=real(ikz,r8)
  end subroutine init_grid
end module grid

module mp
  use p3dfft, only: r8
  implicit none
  logical :: proc0=.true.
  interface broadcast
    module procedure broadcast_integer, broadcast_real, broadcast_complex, broadcast_character
  end interface broadcast
contains
  subroutine broadcast_integer(x)
    integer, intent(inout) :: x(:)
  end subroutine broadcast_integer
  subroutine broadcast_real(x)
    real(r8), intent(inout) :: x(:)
  end subroutine broadcast_real
  subroutine broadcast_complex(x)
    complex(r8), intent(inout) :: x(:)
  end subroutine broadcast_complex
  subroutine broadcast_character(x)
    character(*), intent(inout) :: x(:)
  end subroutine broadcast_character
end module mp

module file
  implicit none
contains
  subroutine get_unused_unit(unit)
    integer, intent(out) :: unit
    logical :: opened
    do unit=20,200
      inquire(unit=unit,opened=opened)
      if(.not.opened) return
    enddo
    error stop 'stub file units exhausted'
  end subroutine get_unused_unit
  subroutine get_indexed_namelist_unit
  end subroutine get_indexed_namelist_unit
  subroutine open_output_file
  end subroutine open_output_file
end module file

module time
  use p3dfft, only: r8
  implicit none
  real(r8) :: tt=0.d0
end module time

module time_stamp
  implicit none
  integer, parameter :: timer_force=1
contains
  subroutine put_time_stamp(timer)
    integer, intent(in) :: timer
  end subroutine put_time_stamp
end module time_stamp

module srmhd_util
  use p3dfft, only: r8
  use, intrinsic :: iso_fortran_env, only: int64
  implicit none
contains
  elemental logical function is_nonfinite(x)
    real(r8), intent(in) :: x
    ! Bit classification works in the fast build, without NaN arithmetic.
    is_nonfinite=iand(transfer(x,0_int64),int(z'7ff0000000000000',int64)) == int(z'7ff0000000000000',int64)
  end function is_nonfinite
  subroutine abort_run(message)
    character(*), intent(in) :: message
    write(*,'(a)') 'ABORT '//trim(message)
    stop 1
  end subroutine abort_run
end module srmhd_util
#else
program forcing_driver
  use, intrinsic :: iso_fortran_env, only: int64
  use force
  use params, only: inputfile, filter_mom
  use grid, only: init_grid, kx, ky, kz, ikx_st, ikx_en, iky_st, iky_en, ikz_st, ikz_en
  implicit none
  character(len=64) :: mode, part
  complex(r8) :: x
  real(r8) :: trash(128), error, scale
  complex(r8), allocatable :: cx(:,:,:), cy(:,:,:), cz(:,:,:)
  integer :: i,j,k,ii,kk,n

  call get_command_argument(1,mode)
  call get_command_argument(2,inputfile)
  call get_command_argument(3,part)
  call init_grid
  if(trim(part)=='left') ikx_en=4
  if(trim(part)=='right') ikx_st=5
  if(trim(mode)=='projection') then
    call projection_checks
    stop
  endif
  call init_force
  call alloc_force
  ! These bit-pattern injections isolate actual validation from compiler
  ! differences in the namelist spelling of a nonfinite floating value.
  select case(trim(mode))
  case('nan_amplitude')
    amplitudes(1)=transfer(int(z'7ff8000000000001',int64),0.d0)
  case('inf_frequency_real')
    frequencies(1)=transfer([int(z'7ff0000000000000',int64),transfer(-1.d0,0_int64)],frequencies(1))
  case('nan_frequency_imag')
    frequencies(1)=transfer([0_int64,int(z'7ff8000000000001',int64)],frequencies(1))
  case('inf_band')
    kmax(1)=transfer(int(z'7ff0000000000000',int64),0.d0)
  case('sample_unfiltered')
    filter_mom=.false.
  case('off_invalid')
    driven=.false.
    fix_power=.true.
    amplitudes(1)=-1.d0
  end select
  call init_srmhd_force
  select case(trim(mode))
  case('validate','nan_amplitude','inf_frequency_real','nan_frequency_imag','inf_band','off_invalid')
    write(*,'(a)') 'OK validation'
  case('sample','sample_unfiltered','dump','cache')
    ! Nontrivial random amplitudes distinguish different global modes in the
    ! serial ownership reconstruction as well as testing the cached sample.
    call update_force(0.2d0)
    ! Pollute all cached components, including modes not in the forcing
    ! band. A correct sample must rebuild from zero, even with missing names.
    fmx=(71.d0,11.d0); fmy=(-35.d0,5.d0); fmz=(13.d0,-91.d0)
    call sample_force
    scale=max(maxval(abs(fmx)),maxval(abs(fmy)),maxval(abs(fmz)))
    call require(scale>0.d0,'sample is nonzero')
    error=0.d0
    do j=iky_st,iky_en
      do k=ikz_st,ikz_en
        do i=ikx_st,ikx_en
          error=max(error,abs(kx(i)*fmx(i,k,j)+ky(j)*fmy(i,k,j)+kz(k)*fmz(i,k,j)))
          call require(abs(fmz(i,k,j))==0.d0,'guide component vanishes')
          if(kx(i)==0.d0.and.ky(j)==0.d0) &
            call require(abs(fmx(i,k,j))+abs(fmy(i,k,j))==0.d0,'parallel and mean modes vanish')
          if(j==1) then
            ii=modulo(-(i-1),8)+1; kk=modulo(-(k-1),8)+1
            if(ii>=ikx_st.and.ii<=ikx_en) then
              call require(abs(fmx(ii,kk,j)-conjg(fmx(i,k,j)))<1.d-14*scale,'Hermitian x')
              call require(abs(fmy(ii,kk,j)-conjg(fmy(i,k,j)))<1.d-14*scale,'Hermitian y')
            endif
          endif
          if(trim(mode)=='dump') write(*,'(a,3i4,6es26.17e3)') 'MODE ',i,k,j, &
            real(fmx(i,k,j)),aimag(fmx(i,k,j)),real(fmy(i,k,j)),aimag(fmy(i,k,j)), &
            real(fmz(i,k,j)),aimag(fmz(i,k,j))
        enddo
      enddo
    enddo
    call require(error<1.d-14*scale,'solenoidal sample')
    if(trim(mode)=='cache') then
      allocate(cx,source=fmx); allocate(cy,source=fmy); allocate(cz,source=fmz)
      fmx=(-21.d0,37.d0); fmy=(8.d0,-3.d0); fmz=(91.d0,77.d0)
      call sample_force
      call require(all(fmx==cx).and.all(fmy==cy).and.all(fmz==cz),'missing-field cache reset')
    endif
    write(*,'(a)') 'OK sample'
  case('trace','trace_noise')
    do n=1,24
      if(trim(mode)=='trace_noise') then
        call random_seed
        call random_number(trash)
      endif
      call update_force(0.2d0)
      x=(a_force(1,1)+b_force(1,1))/sqrt(2.d0)
      write(*,'(a,i4,2es26.17e3)') 'TRACE ',n,real(x),aimag(x)
    enddo
  case('ou')
    call ou_statistics
  case default
    error stop 'unknown forcing driver mode'
  end select

contains
  subroutine require(condition,message)
    logical, intent(in) :: condition
    character(*), intent(in) :: message
    if(.not.condition) then
      write(*,'(a)') 'ASSERT '//message
      stop 2
    endif
  end subroutine require

  subroutine projection_checks
    complex(r8) :: a,b,c,aa,bb,cc
    real(r8) :: magnitude, scales(2)
    integer :: n
    a=(1.d0,2.d0); b=(3.d0,-1.d0); c=(2.d0,4.d0)
    call project_transverse_mode(3.d0,4.d0,a,b,c)
    call require(abs(a-cmplx(-.8d0,1.76d0,r8))<2.d-15,'analytic x projection')
    call require(abs(b-cmplx(.6d0,-1.32d0,r8))<2.d-15,'analytic y projection')
    call require(abs(c)==0.d0.and.abs(3*a+4*b)<3.d-15,'projected divergence and guide')
    aa=a; bb=b; cc=c
    call project_transverse_mode(3.d0,4.d0,aa,bb,cc)
    call require(abs(aa-a)+abs(bb-b)<3.d-15,'projector idempotence')
    aa=(1.d0,2.d0); bb=(3.d0,-1.d0); cc=(2.d0,4.d0)
    call project_transverse_mode(-3.d0,-4.d0,aa,bb,cc)
    call require(abs(aa-a)+abs(bb-b)<3.d-15,'projector is even')
    aa=(1.d0,-2.d0); bb=(3.d0,1.d0); cc=(2.d0,-4.d0)
    call project_transverse_mode(-3.d0,-4.d0,aa,bb,cc)
    call require(abs(aa-conjg(a))+abs(bb-conjg(b))<3.d-15,'projector preserves reality')
    scales=[1.d-150,1.d150]
    do n=1,size(scales)
      aa=(1.d0,2.d0); bb=(3.d0,-1.d0); cc=(2.d0,4.d0)
      call project_transverse_mode(3.d0*scales(n),4.d0*scales(n),aa,bb,cc)
      call require(abs(aa-a)+abs(bb-b)<3.d-15,'projector is invariant under wavenumber rescaling')
    enddo
    magnitude=abs(a)**2+abs(b)**2
    call require(magnitude<=5.d0+10.d0,'orthogonal projection cannot amplify')
    call project_transverse_mode(0.d0,0.d0,aa,bb,cc)
    call require(abs(aa)+abs(bb)+abs(cc)==0.d0,'undefined transverse direction is zero')
    write(*,'(a)') 'OK projection'
  end subroutine projection_checks

  subroutine ou_statistics
    ! At kz=1, lz=2pi and frequency=-i, actual common update gives
    ! alpha=exp(-dt); for f=a/sqrt(2), E|innovation|^2=dt*A^2.
    ! This is the discrete AR variance, not the continuous OU limit A^2/2.
    integer, parameter :: burn=5000, count=200000, lag=5
    real(r8), parameter :: delta=.2d0
    complex(r8), allocatable :: values(:)
    complex(r8) :: mean
    real(r8) :: variance,covariance
    integer :: it
    call require(abs(kz_stir(1,1))==1,'OU statistic mode kz=1')
    call require(frequency_real_is_zero(),'OU statistic frequency is purely damped')
    allocate(values(count))
    do it=1,burn+count
      call update_force(delta)
      if(it>burn) values(it-burn)=(a_force(1,1)+b_force(1,1))/sqrt(2.d0)
    enddo
    mean=sum(values)/count
    values=values-mean
    variance=sum(abs(values)**2)/count
    covariance=sum(real(values(lag+1:)*conjg(values(:count-lag))))/(count-lag)
    write(*,'(a,4es26.17e3)') 'OU ',real(mean),aimag(mean),variance,covariance/variance
  end subroutine ou_statistics

  logical function frequency_real_is_zero()
    frequency_real_is_zero=real(frequency_actual())==0.d0.and.aimag(frequency_actual())==-1.d0
  end function frequency_real_is_zero

  complex(r8) function frequency_actual()
    frequency_actual=f_frequency(1,1)
  end function frequency_actual
end program forcing_driver
#endif
