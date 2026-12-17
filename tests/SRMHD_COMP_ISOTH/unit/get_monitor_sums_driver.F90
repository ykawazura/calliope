! Actual get_monitor_sums is extracted unchanged into monitor_component.f90.
! Compile stubs first with -DMONITOR_STUBS, then actual recovery and extracted
! component, then this driver. Four logical ranks use capture/replay reductions;
! this tests the component, not an MPI implementation, FFT or time evolution.
#ifdef MONITOR_STUBS
module p3dfft
  implicit none
  integer, parameter :: r8=kind(1.d0)
end module p3dfft

module grid
  use p3dfft, only: r8
  implicit none
  integer, parameter :: nlx=128,nly=128,nlz=128
  ! STRIDE1 NP4/dims2x2: real storage (y128,z64,x64).
  integer, parameter :: ilx_st=1,ilx_en=64,ily_st=1,ily_en=128,ilz_st=1,ilz_en=64
  real(r8) :: dlx,dly,dlz
contains
  subroutine init_grid
    dlx=2.d0*acos(-1.d0)/dble(nlx);dly=dlx;dlz=dlx
  end subroutine init_grid
end module grid

module params
  use p3dfft, only: r8
  implicit none
  real(r8), parameter :: theta=.01d0
end module params

module monitor_test_state
  use p3dfft, only: r8
  use grid
  implicit none
  real(r8), allocatable :: D_r(:,:,:),lor_r(:,:,:),rho_r(:,:,:)
  real(r8), allocatable :: vx_r(:,:,:),vy_r(:,:,:),vz_r(:,:,:),w_r(:,:,:,:)
  integer, allocatable :: nit_r(:,:,:)
contains
  subroutine allocate_state
    allocate(D_r(128,64,64),lor_r(128,64,64),rho_r(128,64,64))
    allocate(vx_r(128,64,64),vy_r(128,64,64),vz_r(128,64,64),w_r(128,64,64,7),nit_r(128,64,64))
  end subroutine allocate_state
end module monitor_test_state

module mp
  use p3dfft, only: r8
  implicit none
  integer :: rank=1,phase=1,sum_calls=0,max_calls=0
  real(r8) :: captured_sm(16,4)=0.d0,captured_ext(7,4)=0.d0,global_sm(16),global_ext(7)
contains
  subroutine sum_allreduce(x)
    real(r8), intent(inout) :: x(:)
    if(size(x)/=16) error stop 'unexpected actual sum collective shape'
    sum_calls=sum_calls+1
    if(phase==1) then
      captured_sm(:,rank)=x
    else
      x=global_sm
    endif
  end subroutine sum_allreduce

  subroutine max_allreduce(x)
    real(r8), intent(inout) :: x(:)
    if(size(x)/=7) error stop 'unexpected actual max collective shape'
    max_calls=max_calls+1
    if(phase==1) then
      captured_ext(:,rank)=x
    else
      x=global_ext
    endif
  end subroutine max_allreduce

  subroutine combine_ranks
    global_sm=(captured_sm(:,1)+captured_sm(:,2))+(captured_sm(:,3)+captured_sm(:,4))
    global_ext=max(max(captured_ext(:,1),captured_ext(:,2)),max(captured_ext(:,3),captured_ext(:,4)))
  end subroutine combine_ranks
end module mp
#else
program get_monitor_sums_driver
  use omp_lib
  use p3dfft, only: r8
  use grid
  use params, only: theta
  use monitor_test_state
  use mp
  use monitor_component
  implicit none
  real(r8) :: mon(nmon),ext(nexm),saved(nmon),saved_ext(nexm)
  integer :: i,j,k,pass,unit,threads,expected_threads,ios
  real(r8) :: rho,v(3),B(3),S(3),W,h,B2,vB
  character(len=4096) :: mode,fixture,arg
  character(len=1) :: trailing
  call get_command_argument(1,mode);call get_command_argument(2,fixture);call get_command_argument(3,arg)
  read(arg,*,iostat=ios) expected_threads
  if(ios/=0.or..not.any(expected_threads==[1,2,4])) error stop 'invalid requested thread count'
  threads=0
  !$omp parallel
  !$omp single
  threads=omp_get_num_threads()
  !$omp end single
  !$omp end parallel
  if(threads/=expected_threads) error stop 'OpenMP disabled or thread request not honored'
  call init_grid;call allocate_state
  do pass=1,2
    phase=pass
    do rank=1,4
      if(trim(mode)=='original') then
        open(newunit=unit,file=trim(fixture)//'/rank'//achar(48+rank)//'.bin', &
             access='stream',form='unformatted',status='old',action='read')
        read(unit) D_r,lor_r,rho_r,vx_r,vy_r,vz_r,w_r,nit_r
        read(unit,iostat=ios) trailing
        if(ios>=0) error stop 'extra original fixture bytes'
        close(unit)
      else
        h=1.d0+4.d0*theta
        do i=1,64
          do k=1,64
            do j=1,128
              rho=1.d0;v=0.d0
              select case(trim(mode))
              case('guide')
                ! Dyadic control isolates exact-zero fluctuations. The original
                ! NPY fixture separately exercises nonbinary sqrt(10.4).
                B=[0.d0,0.d0,2.d0]
                nit_r(j,k,i)=0
              case('mixed','structured')
                B=[.125d0+.25d0*(-1.d0)**i,-.0625d0+.5d0*(-1.d0)**j,.25d0+2.d0*(-1.d0)**k]
                nit_r(j,k,i)=mod(i-1,4)
                if(trim(mode)=='structured') then
                  rho=1.d0+.125d0*dble(mod(i-1,4))
                  v=[.125d0*(-1.d0)**i,.0625d0*(-1.d0)**j,0.d0]
                endif
              case default
                error stop 'unknown analytic fixture'
              end select
              W=1.d0/sqrt(1.d0-sum(v*v));B2=sum(B*B);vB=sum(v*B)
              S=(h*rho*W*W+B2)*v-vB*B
              D_r(j,k,i)=rho*W;lor_r(j,k,i)=W;rho_r(j,k,i)=rho
              vx_r(j,k,i)=v(1);vy_r(j,k,i)=v(2);vz_r(j,k,i)=v(3)
              w_r(j,k,i,1)=log(rho*W);w_r(j,k,i,2:4)=S;w_r(j,k,i,5:7)=B
            enddo
          enddo
        enddo
      endif
      sum_calls=0;max_calls=0
      call get_monitor_sums(mon,ext)
      if(sum_calls/=1.or.max_calls/=1) error stop 'actual collective count differs'
      if(pass==2) then
        if(rank==1) then
          saved=mon;saved_ext=ext
        elseif(any(mon/=saved).or.any(ext/=saved_ext)) then
          error stop 'capture/replay global outputs differ by logical rank'
        endif
      endif
    enddo
    if(pass==1) call combine_ranks
  enddo
  write(*,'(a,1x,i0)') 'THREADS',threads
  write(*,'(a,15(1x,es26.17e3))') 'MON',mon
  write(*,'(a,7(1x,es26.17e3))') 'EXT',ext
  do rank=1,4
    write(*,'(a,1x,i0,16(1x,es26.17e3))') 'LOCAL_SM',rank,captured_sm(:,rank)
    write(*,'(a,1x,i0,7(1x,es26.17e3))') 'LOCAL_EXT',rank,captured_ext(:,rank)
  enddo
end program get_monitor_sums_driver
#endif
