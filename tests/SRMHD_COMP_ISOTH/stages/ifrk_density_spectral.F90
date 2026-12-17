! Isolated scalar spectral adapter: actual source kernels, direct DFT, no MHD evolution.
module spectral_support
  use iso_fortran_env, only: r8 => real64, int64, error_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer :: active_case = 0, output_unit = 0
  logical :: output_open = .false.
contains
  subroutine spectral_fail(message)
    character(len=*), intent(in) :: message
    if(output_open) then
      flush(output_unit)
      close(output_unit)
      output_open = .false.
    endif
    write(error_unit, '(a,i0,2a)') 'SPECTRAL_FAILED case ', active_case, ': ', message
    error stop 1
  end subroutine spectral_fail
end module spectral_support

! These procedure names preserve the extracted call sites, not the P3DFFT implementation.
! The scalar kx half-spectrum is not the production MPI pencil layout.
module p3dfft
  use spectral_support, only: r8, spectral_fail, ieee_is_finite
  implicit none
  private
  public :: r8, p3dfft_ftran_r2c, p3dfft_btran_c2r, initialize_dft
  real(r8) :: ct(0:8,0:15), st(0:8,0:15)
  logical :: initialized = .false.
contains
  subroutine initialize_dft()
    integer :: j,k
    real(r8) :: angle, pi
    pi = acos(-1.0_r8)
    do j=0,15
      do k=0,8
        angle = 2.0_r8*pi*real(k*j,r8)/16.0_r8
        ct(k,j) = cos(angle)
        st(k,j) = sin(angle)
      enddo
      ct(0,j) = 1.0_r8
      ct(8,j) = real((-1)**j,r8)
      st(0,j) = 0.0_r8
      st(8,j) = 0.0_r8
    enddo
    initialized = .true.
  end subroutine initialize_dft

  subroutine p3dfft_ftran_r2c(a,b,tag)
    real(r8), intent(inout) :: a(:,:,:)
    complex(r8), intent(out) :: b(:,:,:)
    character(len=*), intent(in) :: tag
    integer :: j,k
    if(.not. initialized .or. tag /= 'fft') call spectral_fail('forward DFT contract')
    if(any(shape(a) /= [1,1,16]) .or. any(shape(b) /= [9,1,1])) &
        call spectral_fail('forward DFT shape')
    if(.not. all(ieee_is_finite(a))) call spectral_fail('nonfinite forward DFT input')
    b = cmplx(0.0_r8,0.0_r8,r8)
    do k=0,8
      do j=0,15
        b(k+1,1,1) = b(k+1,1,1) + a(1,1,j+1)*cmplx(ct(k,j),-st(k,j),r8)
      enddo
    enddo
    a = 0.0_r8 ! Exercise the source's copy-before-transform scratch contract.
  end subroutine p3dfft_ftran_r2c

  subroutine p3dfft_btran_c2r(b,a,tag)
    complex(r8), intent(inout) :: b(:,:,:)
    real(r8), intent(out) :: a(:,:,:)
    character(len=*), intent(in) :: tag
    integer :: j,k
    if(.not. initialized .or. tag /= 'tff') call spectral_fail('inverse DFT contract')
    if(any(shape(a) /= [1,1,16]) .or. any(shape(b) /= [9,1,1])) &
        call spectral_fail('inverse DFT shape')
    if(.not. all(ieee_is_finite(real(b,r8))) .or. .not. all(ieee_is_finite(aimag(b)))) &
        call spectral_fail('nonfinite inverse DFT input')
    do j=0,15
      a(1,1,j+1) = real(b(1,1,1),r8) + real(b(9,1,1),r8)*ct(8,j)
      do k=1,7
        a(1,1,j+1) = a(1,1,j+1) + 2.0_r8*real(b(k+1,1,1)*cmplx(ct(k,j),st(k,j),r8),r8)
      enddo
    enddo
    b = cmplx(0.0_r8,0.0_r8,r8) ! Production inverse transforms may destroy input.
  end subroutine p3dfft_btran_c2r
end module p3dfft

module grid
  use p3dfft, only: r8
  implicit none
  integer, parameter :: nlx=16, nly=1, nlz=1
  integer, parameter :: ikx_st=1, ikx_en=9, iky_st=1, iky_en=1, ikz_st=1, ikz_en=1
  integer, parameter :: ilx_st=1, ilx_en=16, ily_st=1, ily_en=1, ilz_st=1, ilz_en=1
  real(r8), parameter :: k2_max=64.0_r8
  real(r8), parameter :: kx(9)=[0.0_r8,1.0_r8,2.0_r8,3.0_r8,4.0_r8,5.0_r8,6.0_r8,7.0_r8,8.0_r8]
  real(r8), parameter :: ky(1)=[0.0_r8], kz(1)=[0.0_r8]
end module grid

module mp
  implicit none
  logical, parameter :: proc0=.true.
contains
  subroutine sum_allreduce(n)
    integer, intent(inout) :: n
    ! A serial scalar adapter, not a test of MPI collectives.
    if(n < 0) error stop 1
  end subroutine sum_allreduce
end module mp

module time_stamp
  implicit none
  integer, parameter :: timer_fft=1
contains
  subroutine put_time_stamp(timer)
    integer, intent(in) :: timer
    if(timer /= timer_fft) error stop 1
  end subroutine put_time_stamp
end module time_stamp

module srmhd_util
  use spectral_support, only: r8, ieee_is_finite
  implicit none
contains
  elemental logical function is_nonfinite(x)
    real(r8), intent(in) :: x
    is_nonfinite = .not. ieee_is_finite(x)
  end function is_nonfinite
end module srmhd_util

module spectral_ifrk_methods
  use p3dfft, only: r8
  implicit none
  real(r8) :: dt
contains
  include 'ifrk_source_methods.inc'
end module spectral_ifrk_methods

module spectral_density_model
  use p3dfft
  use grid
  use spectral_support, only: spectral_fail
  implicit none
  integer, parameter :: nfields=1, ilnD=1
  real(r8) :: dcoef(1), dcoef_h(1)
  integer :: dcoef_exp(1)
  real(r8) :: D_r(1,1,16), f_r(1,1,16,1), g_r(1,1,16,1)
  real(r8) :: density_correction_r(1,1,16)
  complex(r8) :: density_correction_k(9,1,1), exp_terms(9,1,1,1)
contains
  include 'density_source_methods.inc'

  subroutine report_density_diffusion_failures(istage,nfail)
    integer, intent(in) :: istage,nfail
    character(len=100) :: text
    write(text,'(a,i0,a,i0)') 'actual correction nonfinite at stage ',istage,', count ',nfail
    call spectral_fail(trim(text))
  end subroutine report_density_diffusion_failures
end module spectral_density_model

program ifrk_density_spectral
  use spectral_support
  use p3dfft, only: initialize_dft, p3dfft_ftran_r2c, p3dfft_btran_c2r
  use grid, only: kx
  use spectral_ifrk_methods, only: dt, eSSPIFRK1, eSSPIFRK2, eSSPIFRK3
  use spectral_density_model, only: dcoef, dcoef_h, dcoef_exp, D_r, g_r, exp_terms, &
      add_density_diffusion_correction, get_imp_terms_tintg
  implicit none
  integer, parameter :: ncases=58
  integer(int64), parameter :: planned_steps=25312_int64
  type :: case_input
    integer :: id,method,profile,nstep
    real(r8) :: rate,duration
  end type case_input
  type(case_input) :: cases(ncases), expected
  complex(r8) :: u0(9,1,1,1), u1(9,1,1,1), u2(9,1,1,1), unew(9,1,1,1)
  complex(r8) :: n0(9,1,1,1), n1(9,1,1,1), n2(9,1,1,1), first_n(9,1,1,1), scratch_k(9,1,1)
  real(r8) :: s0(1,1,16), sf(1,1,16), df(1,1,16), nfirst(1,1,16), raw_s(1,1,16)
  real(r8) :: imp0,imp1,imp2,imp3,t,m0,mfinal,min_D,max_abs_s,max_semimass_scaled
  real(r8) :: max_DFT_roundtrip,startup_roundtrip,max_selfconjugate_imag,pi,x
  integer :: input_unit,ios,count_cases,icase,step,k,j,rhs_calls,completed
  integer(int64) :: total_steps
  character(len=4096) :: line
  logical :: exists

  call allocation_guard()
  if(command_argument_count() /= 0) call spectral_fail('no command arguments accepted')
  if(storage_size(1.0_r8) /= 64 .or. radix(1.0_r8) /= 2 .or. digits(1.0_r8) /= 53) &
      call spectral_fail('binary64 required')
  inquire(file='spectral_output.dat',exist=exists)
  if(exists) call spectral_fail('output already exists')
  open(newunit=input_unit,file='spectral_cases.dat',status='old',action='read',iostat=ios)
  if(ios /= 0) call spectral_fail('fixed case input missing')
  read(input_unit,'(a)',iostat=ios) line
  if(ios /= 0 .or. token_count(line) /= 1) call spectral_fail('case count record invalid')
  read(line,*,iostat=ios) count_cases
  if(ios /= 0) call spectral_fail('case count not integer')
  if(count_cases /= ncases) call spectral_fail('exact58 cases required')
  total_steps = 0_int64
  do icase=1,ncases
    active_case = icase
    read(input_unit,'(a)',iostat=ios) line
    if(ios /= 0 .or. token_count(line) /= 6) call spectral_fail('exact six input columns required')
    read(line,*,iostat=ios) cases(icase)%id,cases(icase)%method,cases(icase)%profile, &
        cases(icase)%nstep,cases(icase)%rate,cases(icase)%duration
    if(ios /= 0) call spectral_fail('case input invalid')
    expected = fixed_case(icase)
    call validate_case(cases(icase),expected)
    total_steps = total_steps + int(cases(icase)%nstep,int64)
  enddo
  if(total_steps /= planned_steps) call spectral_fail('fixed25312 steps required')
  do
    read(input_unit,'(a)',iostat=ios) line
    if(ios < 0) exit
    if(ios /= 0) call spectral_fail('trailing input read failed')
    if(len_trim(line) /= 0) call spectral_fail('unexpected trailing input')
  enddo
  close(input_unit)

  active_case = 0
  call initialize_dft()
  pi = acos(-1.0_r8)
  startup_roundtrip = 0.0_r8
  raw_s = 2.0_r8
  call measure_roundtrip(raw_s,startup_roundtrip)
  do j=1,16
    x = 2.0_r8*pi*real(j-1,r8)/16.0_r8
    raw_s(1,1,j) = cos(3.0_r8*x)
  enddo
  call measure_roundtrip(raw_s,startup_roundtrip)
  do j=1,16
    raw_s(1,1,j) = real((-1)**(j-1),r8)
  enddo
  call measure_roundtrip(raw_s,startup_roundtrip)

  open(newunit=output_unit,file='spectral_output.dat',status='new',action='write',iostat=ios)
  if(ios /= 0) call spectral_fail('fresh output creation failed')
  output_open = .true.
  write(output_unit,'(a)') '# ifrk_density_spectral_v1'
  write(output_unit,'(a,i0,a,i0,a,es26.17e3)') '# real_bits ',storage_size(1.0_r8), &
      ' precision ',precision(1.0_r8),' epsilon ',epsilon(1.0_r8)
  flush(output_unit)

  do icase=1,ncases
    active_case = icase
    dcoef = 0.0_r8
    dcoef_h = cases(icase)%rate
    dcoef_exp = 4
    dt = cases(icase)%duration/real(cases(icase)%nstep,r8)
    if(.not. ieee_is_finite(dt) .or. dt <= 0.0_r8) call spectral_fail('invalid timestep')
    do j=1,16
      x = 2.0_r8*pi*real(j-1,r8)/16.0_r8
      select case(cases(icase)%profile)
      case(0)
        df(1,1,j) = 2.0_r8
      case(1)
        df(1,1,j) = 1.0_r8+0.7_r8*cos(x)
      case(2)
        df(1,1,j) = 1.0_r8+0.7_r8*cos(7.0_r8*x)
      case(3)
        df(1,1,j) = 1.0_r8+0.4_r8*cos(2.0_r8*x)+0.3_r8*cos(8.0_r8*x)
      end select
    enddo
    if(.not. all(ieee_is_finite(df)) .or. any(df <= 0.0_r8)) call spectral_fail('invalid initial D')
    raw_s = log(df)
    max_DFT_roundtrip = startup_roundtrip
    call measure_roundtrip(raw_s,max_DFT_roundtrip)
    sf = raw_s
    call p3dfft_ftran_r2c(sf,scratch_k,'fft')
    u0(:,:,:,1) = scratch_k/16.0_r8
    min_D = huge(1.0_r8)
    max_abs_s = 0.0_r8
    max_semimass_scaled = 0.0_r8
    max_selfconjugate_imag = 0.0_r8
    call inspect_state(u0,s0,df)
    m0 = sum(df)/16.0_r8
    rhs_calls = 0
    completed = 0
    t = 0.0_r8
    do step=1,cases(icase)%nstep
      call nonlinear(u0,cases(icase)%method,1,n0)
      if(step == 1) first_n = n0
      do k=1,9
        call integrals(k,t,imp0,imp1,imp2,imp3)
        call eSSPIFRK1(u1(k,1,1,1),u0(k,1,1,1),n0(k,1,1,1),imp1,imp0)
      enddo
      call nonlinear(u1,cases(icase)%method,2,n1)
      do k=1,9
        call integrals(k,t,imp0,imp1,imp2,imp3)
        call eSSPIFRK2(u2(k,1,1,1),u1(k,1,1,1),u0(k,1,1,1),n1(k,1,1,1),imp2,imp0)
      enddo
      call nonlinear(u2,cases(icase)%method,3,n2)
      do k=1,9
        call integrals(k,t,imp0,imp1,imp2,imp3)
        call eSSPIFRK3(unew(k,1,1,1),u2(k,1,1,1),u0(k,1,1,1), &
            n2(k,1,1,1),n0(k,1,1,1),imp3,imp2,imp0)
      enddo
      call inspect_state(unew,sf,df)
      u0 = unew
      t = t+dt
      completed = step
    enddo
    if(rhs_calls /= 3*cases(icase)%nstep) call spectral_fail('three actual RHS stages required')
    scratch_k = first_n(:,:,:,1)
    call p3dfft_btran_c2r(scratch_k,nfirst,'tff')
    mfinal = sum(df)/16.0_r8
    if(.not. all(ieee_is_finite([cases(icase)%rate,dt,t,min_D,max_abs_s,max_semimass_scaled, &
        m0,mfinal,max_DFT_roundtrip,max_selfconjugate_imag])) .or. .not. all(ieee_is_finite(nfirst))) &
        call spectral_fail('nonfinite output diagnostic')
    write(output_unit,'(a,1x,4(i0,1x),3(es26.17e3,1x),2(i0,1x),7(es26.17e3,1x))') &
        'CASE',cases(icase)%id,cases(icase)%method,cases(icase)%profile,cases(icase)%nstep, &
        cases(icase)%rate,dt,t,rhs_calls,completed,min_D,max_abs_s,max_semimass_scaled, &
        m0,mfinal,max_DFT_roundtrip,max_selfconjugate_imag
    write(output_unit,'(a,16(1x,es26.17e3))') 'S0',s0
    write(output_unit,'(a,16(1x,es26.17e3))') 'S',sf
    write(output_unit,'(a,16(1x,es26.17e3))') 'D',df
    write(output_unit,'(a,16(1x,es26.17e3))') 'N0',nfirst
    flush(output_unit)
  enddo
  close(output_unit)
  output_open = .false.
  write(*,'(a,i0)') 'SPECTRAL_COMPLETE ',ncases

contains
  subroutine allocation_guard()
    character(len=256) :: value
    integer :: status,length,env_ios
    integer(int64) :: job
    call get_environment_variable('NSLOTS',value,length=length,status=status)
    if(status /= 0 .or. length /= 1) call spectral_fail('allocated4slots required')
    if(value(1:1) /= '4') call spectral_fail('allocated4slots required')
    call get_environment_variable('NHOSTS',value,length=length,status=status)
    if(status /= 0 .or. length /= 1) call spectral_fail('allocated1host required')
    if(value(1:1) /= '1') call spectral_fail('allocated1host required')
    call get_environment_variable('JOB_ID',value,length=length,status=status)
    if(status /= 0 .or. length < 1 .or. length > len(value)) call spectral_fail('positive job identifier required')
    if(index('123456789',value(1:1)) == 0) call spectral_fail('positive job identifier required')
    if(verify(value(1:length),'0123456789') /= 0) call spectral_fail('positive job identifier required')
    read(value(1:length),*,iostat=env_ios) job
    if(env_ios /= 0) call spectral_fail('positive job identifier required')
    if(job <= 0_int64) call spectral_fail('positive job identifier required')
  end subroutine allocation_guard

  integer function token_count(text) result(count)
    character(len=*), intent(in) :: text
    integer :: i
    logical :: inside,whitespace
    count = 0
    inside = .false.
    do i=1,len_trim(text)
      whitespace = text(i:i) == ' ' .or. text(i:i) == achar(9)
      if(.not. whitespace .and. .not. inside) count = count+1
      inside = .not. whitespace
    enddo
  end function token_count

  type(case_input) function fixed_case(id) result(c)
    integer, intent(in) :: id
    integer :: v,which_rate
    c%id = id
    c%duration = 1.0_r8
    if(id <= 6) then
      c%method = 0
      c%profile = (id-1)/2+1
      which_rate = mod(id-1,2)
      c%nstep = 128
    elseif(id <= 54) then
      v = id-7
      c%method = 1
      c%profile = v/16+1
      which_rate = mod(v,16)/8
      c%nstep = 16*2**mod(v,8)
    else
      c%method = (id-55)/2
      c%nstep = 16
      c%profile = 0
      which_rate = 1
      if(mod(id-55,2) == 1) then
        c%profile = 3
        which_rate = -1
      endif
    endif
    c%rate = 1.0_r8
    if(which_rate == 1) c%rate = 128.0_r8
    if(which_rate == -1) c%rate = 0.0_r8
  end function fixed_case

  subroutine validate_case(c,wanted)
    type(case_input), intent(in) :: c,wanted
    if(.not. all(ieee_is_finite([c%rate,c%duration]))) call spectral_fail('nonfinite case metadata')
    if(c%id /= wanted%id .or. c%method /= wanted%method .or. c%profile /= wanted%profile &
        .or. c%nstep /= wanted%nstep .or. c%rate /= wanted%rate .or. c%duration /= wanted%duration) &
        call spectral_fail('case outside prescribed ordered matrix')
  end subroutine validate_case

  subroutine measure_roundtrip(original,maximum)
    real(r8), intent(in) :: original(1,1,16)
    real(r8), intent(inout) :: maximum
    real(r8) :: input(1,1,16),back(1,1,16)
    complex(r8) :: coeff(9,1,1)
    input = original
    call p3dfft_ftran_r2c(input,coeff,'fft')
    coeff = coeff/16.0_r8
    call p3dfft_btran_c2r(coeff,back,'tff')
    maximum = max(maximum,maxval(abs(back-original)))
  end subroutine measure_roundtrip

  subroutine inspect_state(u,s,d)
    complex(r8), intent(in) :: u(9,1,1,1)
    real(r8), intent(out) :: s(1,1,16),d(1,1,16)
    complex(r8) :: copy(9,1,1)
    if(.not. all(ieee_is_finite(real(u,r8))) .or. .not. all(ieee_is_finite(aimag(u)))) &
        call spectral_fail('nonfinite Fourier state')
    max_selfconjugate_imag = max(max_selfconjugate_imag,abs(aimag(u(1,1,1,1))),abs(aimag(u(9,1,1,1))))
    copy = u(:,:,:,1)
    call p3dfft_btran_c2r(copy,s,'tff')
    if(.not. all(ieee_is_finite(s))) call spectral_fail('nonfinite log state')
    if(maxval(s) >= log(huge(1.0_r8))) call spectral_fail('density exponent not representable')
    d = exp(s)
    if(.not. all(ieee_is_finite(d)) .or. any(d <= 0.0_r8)) call spectral_fail('nonpositive/nonfinite D; no repair')
    min_D = min(min_D,minval(d))
    max_abs_s = max(max_abs_s,maxval(abs(s)))
  end subroutine inspect_state

  subroutine integrals(mode,time,im0,im1,im2,im3)
    integer, intent(in) :: mode
    real(r8), intent(in) :: time
    real(r8), intent(out) :: im0,im1,im2,im3
    call get_imp_terms_tintg(im0,time,kx(mode),0.0_r8,0.0_r8,0.0_r8,dcoef_h(1),4)
    call get_imp_terms_tintg(im1,time+2.0_r8/3.0_r8*dt,kx(mode),0.0_r8,0.0_r8,0.0_r8,dcoef_h(1),4)
    call get_imp_terms_tintg(im2,time+2.0_r8/3.0_r8*dt,kx(mode),0.0_r8,0.0_r8,0.0_r8,dcoef_h(1),4)
    call get_imp_terms_tintg(im3,time+dt,kx(mode),0.0_r8,0.0_r8,0.0_r8,dcoef_h(1),4)
  end subroutine integrals

  subroutine nonlinear(u,method,stage,nout)
    complex(r8), intent(in) :: u(9,1,1,1)
    integer, intent(in) :: method,stage
    complex(r8), intent(out) :: nout(9,1,1,1)
    real(r8) :: s(1,1,16),ls(1,1,16),nr(1,1,16),d(1,1,16),im,semimass,scale
    complex(r8) :: copy(9,1,1)
    integer :: mode
    call inspect_state(u,s,d)
    D_r = d
    exp_terms = cmplx(0.0_r8,0.0_r8,r8)
    if(method == 1) then
      call add_density_diffusion_correction(u,stage)
      ls = g_r(:,:,:,1)
    else
      do mode=1,9
        call get_imp_terms_tintg(im,1.0_r8,kx(mode),0.0_r8,0.0_r8,0.0_r8,dcoef_h(1),4)
        copy(mode,1,1) = im*u(mode,1,1,1)
      enddo
      call p3dfft_btran_c2r(copy,ls,'tff')
    endif
    nout = exp_terms
    max_selfconjugate_imag = max(max_selfconjugate_imag,abs(aimag(nout(1,1,1,1))),abs(aimag(nout(9,1,1,1))))
    copy = nout(:,:,:,1)
    call p3dfft_btran_c2r(copy,nr,'tff')
    ! Measure the passed modal RHS after its inverse, not the pre-forward real C.
    semimass = sum(d*(ls+nr))
    scale = max(1.0_r8,sum(abs(d*ls))+sum(abs(d*nr)))
    if(.not. ieee_is_finite(semimass) .or. .not. ieee_is_finite(scale)) call spectral_fail('nonfinite semimass')
    max_semimass_scaled = max(max_semimass_scaled,abs(semimass)/scale)
    rhs_calls = rhs_calls+1
  end subroutine nonlinear
end program ifrk_density_spectral
