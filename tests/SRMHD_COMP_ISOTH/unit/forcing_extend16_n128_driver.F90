! Dedicated N128 common-fixed-dt16TA evidence; old driver remains unchanged.
! Compile this file with -DFORCING_EXTEND16_N128_STUBS for dependencies, compile the
! unchanged model force.F90, then compile this file without the macro and link.
! The executable exercises forcing only: no MPI launcher, FFT, or MHD solver.
#ifdef FORCING_EXTEND16_N128_STUBS
module p3dfft
  implicit none
  integer, parameter :: r8=kind(1.d0)
end module p3dfft
module MPI
  implicit none
end module MPI
module params
  use p3dfft, only: r8
  implicit none
  real(r8), parameter :: pi=acos(-1.d0)
  complex(r8), parameter :: zi=(0.d0,1.d0)
  logical :: filter_mom=.true.
  character(len=4096) :: inputfile
end module params
module grid
  use p3dfft, only: r8
  use params, only: pi
  implicit none
  integer :: nkx,nky,nkz,nlx,nly,nlz,nlxc,nlyc,nlzc
  integer :: ikx_st,ikx_en,iky_st,iky_en,ikz_st,ikz_en
  integer, allocatable :: ikx(:),iky(:),ikz(:)
  real(r8), allocatable :: kx(:),ky(:),kz(:)
  real(r8) :: lx=2*pi,ly=2*pi,lz=2*pi
contains
  subroutine init_grid(n)
    integer,intent(in) :: n
    integer :: i
    nlx=n; nly=n; nlz=n; nlxc=n; nlyc=n; nlzc=n
    nkx=n; nky=n/2+1; nkz=n
    ikx_st=1; ikx_en=n; iky_st=1; iky_en=nky; ikz_st=1; ikz_en=n
    allocate(ikx(n),iky(nky),ikz(n),kx(n),ky(nky),kz(n))
    do i=1,n
      ikx(i)=i-1
      if(i>n/2+1) ikx(i)=i-n-1
      ikz(i)=ikx(i)
      kx(i)=2.d0*pi*dble(ikx(i))/lx
      kz(i)=2.d0*pi*dble(ikz(i))/lz
    enddo
    do i=1,nky
      iky(i)=i-1
      ky(i)=2.d0*pi*dble(iky(i))/ly
    enddo
  end subroutine init_grid
end module grid
module mp
  use p3dfft, only: r8
  implicit none
  logical :: proc0=.true.
  interface broadcast
    module procedure bcast_integer,bcast_real,bcast_complex,bcast_character
  end interface broadcast
contains
  subroutine bcast_integer(x)
    integer,intent(inout) :: x(:)
  end subroutine bcast_integer
  subroutine bcast_real(x)
    real(r8),intent(inout) :: x(:)
  end subroutine bcast_real
  subroutine bcast_complex(x)
    complex(r8),intent(inout) :: x(:)
  end subroutine bcast_complex
  subroutine bcast_character(x)
    character(*),intent(inout) :: x(:)
  end subroutine bcast_character
end module mp
module file
  implicit none
contains
  subroutine get_unused_unit(unit)
    integer,intent(out) :: unit
    logical :: opened
    do unit=20,200
      inquire(unit=unit,opened=opened)
      if(.not.opened) return
    enddo
    error stop 'no available stub file unit'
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
  integer,parameter :: timer_force=1
contains
  subroutine put_time_stamp(timer)
    integer,intent(in) :: timer
  end subroutine put_time_stamp
end module time_stamp
module srmhd_util
  use p3dfft, only: r8
  use,intrinsic :: iso_fortran_env, only: int64
  implicit none
contains
  elemental logical function is_nonfinite(x)
    real(r8),intent(in) :: x
    is_nonfinite=iand(transfer(x,0_int64),int(z'7ff0000000000000',int64)) == int(z'7ff0000000000000',int64)
  end function is_nonfinite
  subroutine abort_run(message)
    character(*),intent(in) :: message
    write(*,'(a)') 'ABORT '//trim(message)
    stop 1
  end subroutine abort_run
end module srmhd_util
#else
program forcing_extend16_n128_driver
  use,intrinsic :: iso_fortran_env, only: int32,int64
  use force
  use params, only: inputfile
  use grid, only: init_grid,nkx,nky,nkz,ikx,iky,ikz,kx,ky,kz,lz
  use srmhd_util, only: is_nonfinite
  implicit none
  character(len=4096) :: arg,trace_path,sample_path
  integer :: n,nstep,step,event,unit_trace,unit_sample,sample_count
  real(r8) :: delta
  complex(r8),allocatable :: cx(:,:,:),cy(:,:,:),cz(:,:,:)

  call get_command_argument(1,arg); read(arg,*) n
  call get_command_argument(2,inputfile)
  call get_command_argument(3,arg); read(arg,*) delta
  call get_command_argument(4,arg); read(arg,*) nstep
  call get_command_argument(5,trace_path)
  call get_command_argument(6,sample_path)
  call require(n==128,'only N128 is supported')
  call require(nstep==26624,'the complete fixed-dt16TA trace is required')
  call require(.not.is_nonfinite(delta),'finite step')
  call require(delta>0.d0,'positive step')
  call require(storage_size(0)==32.and.storage_size(0.d0)==64,'native 32-bit integer/64-bit real')
  call init_grid(n)
  call init_force
  call alloc_force
  call init_srmhd_force
  call require(size(fmx,1)==n.and.size(fmx,2)==n.and.size(fmx,3)==n/2+1,'actual dynamic grid allocation')
  write(*,'(a,6i8)') 'GRID ',n,n,n,nkx,nky,nkz
  call require(nfields==2.and.nk_stir==25,'two fields and all 25 raw modes')
  call require(trim(field_names(1))=='mx'.and.trim(field_names(2))=='my','ordered raw fields')
  call require(all(kx_stir(1,:)==kx_stir(2,:)).and.all(ky_stir(1,:)==ky_stir(2,:)) &
               .and.all(kz_stir(1,:)==kz_stir(2,:)),'same mode labels for both fields')
  call require(any(kx_stir(1,:)==0.and.ky_stir(1,:)==0),'zero-projector raw mode retained')
  open(newunit=unit_trace,file=trim(trace_path),access='stream',form='unformatted',status='new')
  open(newunit=unit_sample,file=trim(sample_path),access='stream',form='unformatted',status='new')
  call header(unit_trace,'FORCOU02',2*nstep+1)
  call header(unit_sample,'FORSMP02',7)
  allocate(cx,source=fmx); allocate(cy,source=fmy); allocate(cz,source=fmz)
  event=0; sample_count=0
  call record_raw
  call check_sample
  do step=1,nstep
    ! Same two updates as advance.solve. No RNG/OU implementation is copied.
    call update_force(2.d0/3.d0*delta)
    event=event+1
    call record_raw
    if(selected(step)) then
      call check_sample
      cx=fmx; cy=fmy; cz=fmz
    endif
    call update_force(1.d0/3.d0*delta)
    event=event+1
    call record_raw
    if(selected(step)) then
      call require(all(fmx==cx).and.all(fmy==cy).and.all(fmz==cz),'second update preserves cached stage2/3 sample')
      ! Probe the new internal OU state separately, after the cache check.
      ! This diagnostic sample is not a native solver stage or an OU update.
      call check_sample
    endif
  enddo
  call require(event==53248.and.sample_count==7,'raw and selected-sample event counts')
  close(unit_trace); close(unit_sample)
  write(*,'(a,4i8)') 'COUNTS ',event+1,event,3*nstep,sample_count
  write(*,'(a)') 'OK full raw OU trace; no FFT/MPI/solver/native-force-dump claim'
contains
  subroutine require(condition,message)
    logical,intent(in) :: condition
    character(*),intent(in) :: message
    if(.not.condition) then
      write(*,'(a)') 'ASSERT '//trim(message)
      stop 2
    endif
  end subroutine require

  logical function selected(index)
    integer,intent(in) :: index
    selected=index==1.or.index==13312.or.index==26624
  end function selected

  subroutine header(unit,magic,records)
    integer,intent(in) :: unit,records
    character(len=8),intent(in) :: magic
    ! Exclude N from the stream: identical physical mode headers and coefficient
    ! bytes can then be compared directly across grids within a compiler build.
    write(unit) magic,int(nfields,int32),int(nk_stir,int32),int(nseed,int32),int(nstep,int32),int(records,int32)
    write(unit) delta,lz,int(stir_seed,int32),amplitudes,frequencies,field_names
    write(unit) int(kx_stir,int32),int(ky_stir,int32),int(kz_stir,int32)
  end subroutine header

  subroutine record_raw
    call require(.not.any(is_nonfinite(real(a_force,r8))).and..not.any(is_nonfinite(aimag(a_force))), &
                 'finite raw a coefficients')
    call require(.not.any(is_nonfinite(real(b_force,r8))).and..not.any(is_nonfinite(aimag(b_force))), &
                 'finite raw b coefficients')
    write(unit_trace) int(event,int64),a_force,b_force,int(fin_seed,int32)
  end subroutine record_raw

  subroutine check_sample
    integer :: i,j,k,m,ix,iy,iz,jx,jz
    real(r8) :: scale,tol,kp2
    complex(r8) :: rawx,rawy,ex,ey
    complex(r8),allocatable :: saved_a(:,:),saved_b(:,:)
    integer,allocatable :: saved_seed(:)
    ! Actual sampling must clear absent components and old unforced modes.
    fmx=(73.d0,-11.d0); fmy=(-51.d0,19.d0); fmz=(31.d0,17.d0)
    allocate(saved_a,source=a_force);allocate(saved_b,source=b_force);allocate(saved_seed,source=fin_seed)
    call sample_force
    call require(all(a_force==saved_a).and.all(b_force==saved_b).and.all(fin_seed==saved_seed), &
                 'sampling leaves actual OU coefficients and RNG state unchanged')
    scale=max(maxval(abs(fmx)),maxval(abs(fmy)),tiny(1.d0))
    tol=64.d0*epsilon(1.d0)*scale
    call require(all(fmz==(0.d0,0.d0)),'guide component is zero')
    do j=1,nky
      do k=1,nkz
        do i=1,nkx
          if(abs(ikx(i))>2.or.iky(j)>2.or.abs(ikz(k))/=1.or.(ikx(i)==0.and.iky(j)==0)) then
            call require(fmx(i,k,j)==(0.d0,0.d0).and.fmy(i,k,j)==(0.d0,0.d0),'unforced/projector-zero modes reset')
          endif
        enddo
      enddo
    enddo
    write(unit_sample) int(event,int64)
    do m=1,nk_stir
      ix=modulo(kx_stir(1,m),nkx)+1; iy=ky_stir(1,m)+1; iz=modulo(kz_stir(1,m),nkz)+1
      rawx=(a_force(1,m)+b_force(1,m))/sqrt(2.d0)
      rawy=(a_force(2,m)+b_force(2,m))/sqrt(2.d0)
      ! Unconditional positive denominator also avoids a speculative 0/0 in
      ! optimized builds at kperp=0; both numerators are exactly zero there.
      kp2=max(kx(ix)**2+ky(iy)**2,tiny(1.d0))
      ! Analytic Cartesian projector, independent of production's scaled form.
      ex=(ky(iy)**2*rawx-kx(ix)*ky(iy)*rawy)/kp2
      ey=(kx(ix)**2*rawy-kx(ix)*ky(iy)*rawx)/kp2
      call require(abs(fmx(ix,iz,iy)-ex)<=tol.and.abs(fmy(ix,iz,iy)-ey)<=tol,'analytic projected low coefficients')
      call require(abs(kx(ix)*fmx(ix,iz,iy)+ky(iy)*fmy(ix,iz,iy))<=4.d0*tol,'transverse divergence')
      if(ky_stir(1,m)==0) then
        jx=modulo(-kx_stir(1,m),nkx)+1; jz=modulo(-kz_stir(1,m),nkz)+1
        call require(abs(fmx(jx,jz,1)-conjg(fmx(ix,iz,1)))<=tol,'Hermitian x partner')
        call require(abs(fmy(jx,jz,1)-conjg(fmy(ix,iz,1)))<=tol,'Hermitian y partner')
      endif
      write(unit_sample) fmx(ix,iz,iy),fmy(ix,iz,iy),fmz(ix,iz,iy)
    enddo
    sample_count=sample_count+1
  end subroutine check_sample
end program forcing_extend16_n128_driver
#endif
