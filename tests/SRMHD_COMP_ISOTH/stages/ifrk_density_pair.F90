! Isolated two-cell source-method diagnostic. No MHD state or production source is changed.
module ifrk_pair_methods
  use iso_fortran_env, only: r8 => real64
  implicit none
  private
  public :: r8, dt, eSSPIFRK1, eSSPIFRK2, eSSPIFRK3
  real(r8) :: dt = 0.0_r8
contains
  ! The driver extracts these three complete routines verbatim from the pinned source.
  include 'ifrk_source_methods.inc'
end module ifrk_pair_methods

program ifrk_density_pair
  use iso_fortran_env, only: error_unit, int64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use ifrk_pair_methods, only: r8, dt, eSSPIFRK1, eSSPIFRK2, eSSPIFRK3
  implicit none
  integer, parameter :: ncases = 112, max_steps = 4096
  integer(int64), parameter :: planned_steps = 98176_int64
  type :: case_input
    integer :: id, method, nstep
    real(r8) :: lambda, delta, mean_D, duration
  end type case_input
  type(case_input) :: cases(ncases)
  complex(r8) :: u0(2), u1(2), u2(2), unew(2), n0(2), n1(2), n2(2), first_n(2)
  real(r8) :: rates(2), imp0(2), imp1(2), imp2(2), imp3(2)
  real(r8) :: t, m0, a0, dplus, dminus, min_D, max_s, max_imag
  real(r8) :: max_semimass, max_semimass_scaled, real_columns(18)
  integer :: input_unit, output_unit, ios, icase, jcase, step, mode, count_cases
  integer :: rhs_calls, steps_completed, active_case = 0
  integer(int64) :: sum_steps
  character(len=4096) :: line
  logical :: output_open = .false., exists

  call allocation_guard()
  if(command_argument_count() /= 0) call fail('no command arguments accepted')
  if(storage_size(1.0_r8) /= 64 .or. radix(1.0_r8) /= 2 .or. digits(1.0_r8) /= 53) &
      call fail('binary64 arithmetic required')
  inquire(file='pair_output.dat', exist=exists)
  if(exists) call fail('output already exists')
  open(newunit=input_unit, file='pair_cases.dat', status='old', action='read', iostat=ios)
  if(ios /= 0) call fail('cannot open fixed case input')
  read(input_unit, '(a)', iostat=ios) line
  if(ios /= 0) call fail('case count record missing')
  if(token_count(line) /= 1) call fail('one case-count token required')
  read(line, *, iostat=ios) count_cases
  if(ios /= 0) call fail('invalid case count')
  if(count_cases /= ncases) call fail('exact112 cases required')
  sum_steps = 0_int64
  do icase = 1, ncases
    active_case = icase
    read(input_unit, '(a)', iostat=ios) line
    if(ios /= 0) call fail('case input record missing')
    if(token_count(line) /= 7) call fail('exact seven input columns required')
    read(line, *, iostat=ios) cases(icase)%id, cases(icase)%method, cases(icase)%nstep, &
        cases(icase)%lambda, cases(icase)%delta, cases(icase)%mean_D, cases(icase)%duration
    if(ios /= 0) call fail('invalid case input record')
    call validate_case(cases(icase), icase)
    do jcase = 1, icase - 1
      if(same_case(cases(icase), cases(jcase))) call fail('duplicate physical case')
    enddo
    sum_steps = sum_steps + int(cases(icase)%nstep, int64)
  enddo
  if(sum_steps /= planned_steps) call fail('fixed total98176 steps required')
  do
    read(input_unit, '(a)', iostat=ios) line
    if(ios < 0) exit
    if(ios /= 0) call fail('trailing input read failed')
    if(len_trim(line) /= 0) call fail('unexpected trailing input')
  enddo
  close(input_unit)

  open(newunit=output_unit, file='pair_output.dat', status='new', action='write', iostat=ios)
  if(ios /= 0) call fail('fresh output creation failed')
  output_open = .true.
  write(output_unit, '(a)') '# ifrk_density_pair_v1'
  write(output_unit, '(a,i0,a,i0,a,es26.17e3)') '# real_bits ', storage_size(1.0_r8), &
      ' precision ', precision(1.0_r8), ' epsilon ', epsilon(1.0_r8)
  flush(output_unit)

  do icase = 1, ncases
    active_case = icase
    dt = cases(icase)%duration/real(cases(icase)%nstep, r8)
    if(.not. ieee_is_finite(dt) .or. dt <= 0.0_r8) call fail('invalid fixed timestep')
    ! Initial logs are formed directly from real D. The independent Python oracle
    ! uses log1p/atanh, and is not duplicated in this executable.
    dplus = cases(icase)%mean_D*(1.0_r8 + cases(icase)%delta)
    dminus = cases(icase)%mean_D*(1.0_r8 - cases(icase)%delta)
    m0 = 0.5_r8*(log(dplus) + log(dminus))
    a0 = 0.5_r8*(log(dplus) - log(dminus))
    u0 = [cmplx(m0, 0.0_r8, r8), cmplx(a0, 0.0_r8, r8)]
    rates = [0.0_r8, cases(icase)%lambda]
    t = 0.0_r8
    min_D = huge(1.0_r8)
    max_s = 0.0_r8
    max_imag = 0.0_r8
    max_semimass = 0.0_r8
    max_semimass_scaled = 0.0_r8
    rhs_calls = 0
    steps_completed = 0
    first_n = cmplx(0.0_r8, 0.0_r8, r8)
    do step = 1, cases(icase)%nstep
      ! Same stage timestamps and damping integrals as the native source.
      imp0 = -rates*t
      imp1 = -rates*(t + 2.0_r8/3.0_r8*dt)
      imp2 = imp1
      imp3 = -rates*(t + dt)
      call nonlinear(u0, cases(icase), n0)
      if(step == 1) first_n = n0
      do mode = 1, 2
        call eSSPIFRK1(u1(mode), u0(mode), n0(mode), imp1(mode), imp0(mode))
      enddo
      call nonlinear(u1, cases(icase), n1)
      do mode = 1, 2
        call eSSPIFRK2(u2(mode), u1(mode), u0(mode), n1(mode), imp2(mode), imp0(mode))
      enddo
      ! Stages2 and3 have the same time but different states; never reuse n1.
      call nonlinear(u2, cases(icase), n2)
      do mode = 1, 2
        call eSSPIFRK3(unew(mode), u2(mode), u0(mode), n2(mode), n0(mode), &
            imp3(mode), imp2(mode), imp0(mode))
      enddo
      call inspect_state(unew, dplus, dminus)
      u0 = unew
      t = t + dt
      steps_completed = step
    enddo
    if(rhs_calls /= 3*cases(icase)%nstep) call fail('three RHS stages per step required')
    real_columns = [cases(icase)%lambda, cases(icase)%delta, cases(icase)%mean_D, &
        cases(icase)%duration, dt, t, m0, a0, real(u0(1), r8), real(u0(2), r8), &
        dplus, dminus, real(first_n(1), r8), real(first_n(2), r8), min_D, max_s, &
        max_semimass, max_semimass_scaled]
    if(.not. all(ieee_is_finite(real_columns)) .or. .not. ieee_is_finite(max_imag)) &
        call fail('nonfinite output diagnostic')
    write(output_unit, '(3i10,18es26.17e3,2i12,es26.17e3)') cases(icase)%id, &
        cases(icase)%method, cases(icase)%nstep, real_columns, rhs_calls, steps_completed, max_imag
    flush(output_unit)
  enddo
  close(output_unit)
  output_open = .false.
  write(*, '(a,i0)') 'PAIR_COMPLETE ', ncases

contains

  subroutine fail(message)
    character(len=*), intent(in) :: message
    if(output_open) then
      flush(output_unit)
      close(output_unit)
      output_open = .false.
    endif
    write(error_unit, '(a,i0,2a)') 'PAIR_FAILED case ', active_case, ': ', message
    error stop 1
  end subroutine fail

  subroutine allocation_guard()
    character(len=256) :: value
    integer :: status, length, env_ios
    integer(int64) :: job
    call get_environment_variable('NSLOTS', value, length=length, status=status)
    if(status /= 0 .or. length /= 1) call fail('allocated4slots required')
    if(value(1:1) /= '4') call fail('allocated4slots required')
    call get_environment_variable('NHOSTS', value, length=length, status=status)
    if(status /= 0 .or. length /= 1) call fail('allocated1host required')
    if(value(1:1) /= '1') call fail('allocated1host required')
    call get_environment_variable('JOB_ID', value, length=length, status=status)
    if(status /= 0 .or. length < 1 .or. length > len(value)) call fail('positive job identifier required')
    if(index('123456789', value(1:1)) == 0) call fail('positive job identifier required')
    if(verify(value(1:length), '0123456789') /= 0) call fail('positive job identifier required')
    read(value(1:length), *, iostat=env_ios) job
    if(env_ios /= 0) call fail('positive job identifier required')
    if(job <= 0_int64) call fail('positive job identifier required')
  end subroutine allocation_guard

  integer function token_count(text) result(count)
    character(len=*), intent(in) :: text
    integer :: i
    logical :: in_token, whitespace
    count = 0
    in_token = .false.
    do i = 1, len_trim(text)
      whitespace = text(i:i) == ' ' .or. text(i:i) == achar(9)
      if(.not. whitespace .and. .not. in_token) count = count + 1
      in_token = .not. whitespace
    enddo
  end function token_count

  subroutine validate_case(c, expected_id)
    type(case_input), intent(in) :: c
    integer, intent(in) :: expected_id
    logical :: ordinary, uniform, zero_rate
    if(c%id /= expected_id .or. (c%method /= 0 .and. c%method /= 1)) call fail('case id/method not canonical')
    if(.not. all(ieee_is_finite([c%lambda,c%delta,c%mean_D,c%duration]))) call fail('nonfinite input')
    if(c%nstep < 16 .or. c%nstep > max_steps) call fail('nstep outside fixed bounds')
    if(iand(c%nstep,c%nstep-1) /= 0) call fail('power-of-two nstep required')
    if(c%lambda < 0.0_r8 .or. abs(c%delta) >= 1.0_r8 .or. c%mean_D <= 0.0_r8 &
        .or. c%duration /= 1.0_r8) call fail('input domain differs')
    ordinary = any(c%lambda == [1.0_r8,16.0_r8,128.0_r8]) .and. &
        any(c%delta == [0.2_r8,0.7_r8]) .and. c%mean_D == 1.0_r8
    uniform = c%lambda == 128.0_r8 .and. c%delta == 0.0_r8 .and. c%mean_D == 2.0_r8 .and. c%nstep == 16
    zero_rate = c%lambda == 0.0_r8 .and. c%delta == 0.7_r8 .and. c%mean_D == 1.0_r8 .and. c%nstep == 16
    if(.not. (ordinary .or. uniform .or. zero_rate)) call fail('input is outside the fixed matrix')
  end subroutine validate_case

  logical function same_case(a,b) result(same)
    type(case_input), intent(in) :: a,b
    same = a%method == b%method .and. a%nstep == b%nstep .and. a%lambda == b%lambda &
        .and. a%delta == b%delta .and. a%mean_D == b%mean_D .and. a%duration == b%duration
  end function same_case

  subroutine inspect_state(u, dp, dm)
    complex(r8), intent(in) :: u(2)
    real(r8), intent(out) :: dp,dm
    real(r8) :: sp,sm
    if(.not. all(ieee_is_finite(real(u,r8))) .or. .not. all(ieee_is_finite(aimag(u)))) &
        call fail('nonfinite Fourier state')
    sp = real(u(1),r8) + real(u(2),r8)
    sm = real(u(1),r8) - real(u(2),r8)
    if(.not. ieee_is_finite(sp) .or. .not. ieee_is_finite(sm)) call fail('nonfinite log state')
    if(max(sp,sm) >= log(huge(1.0_r8))) call fail('density exponent not representable')
    dp = exp(sp)
    dm = exp(sm)
    if(.not. ieee_is_finite(dp) .or. .not. ieee_is_finite(dm)) call fail('nonfinite density')
    if(dp <= 0.0_r8 .or. dm <= 0.0_r8) call fail('nonpositive density; no repair')
    min_D = min(min_D,dp,dm)
    max_s = max(max_s,abs(sp),abs(sm))
    max_imag = max(max_imag,maxval(abs(aimag(u))))
  end subroutine inspect_state

  subroutine nonlinear(u,c,nout)
    complex(r8), intent(in) :: u(2)
    type(case_input), intent(in) :: c
    complex(r8), intent(out) :: nout(2)
    real(r8) :: dp,dm,lsplus,lsminus,ldplus,ldminus,cp,cm,fp,fm,semimass,scale
    call inspect_state(u,dp,dm)
    lsplus = -c%lambda*real(u(2),r8)
    lsminus = c%lambda*real(u(2),r8)
    if(c%method == 0) then
      cp = 0.0_r8
      cm = 0.0_r8
    else
      ldplus = 0.5_r8*c%lambda*(dm-dp)
      ldminus = 0.5_r8*c%lambda*(dp-dm)
      cp = ldplus/dp - lsplus
      cm = ldminus/dm - lsminus
    endif
    if(.not. ieee_is_finite(cp) .or. .not. ieee_is_finite(cm)) call fail('nonfinite correction')
    nout(1) = cmplx(0.5_r8*(cp+cm),0.0_r8,r8)
    nout(2) = cmplx(0.5_r8*(cp-cm),0.0_r8,r8)
    ! Diagnose the RHS actually passed to the integrator after the two-mode DFT.
    fp = lsplus + real(nout(1)+nout(2),r8)
    fm = lsminus + real(nout(1)-nout(2),r8)
    semimass = dp*fp + dm*fm
    scale = max(1.0_r8,abs(dp*fp)+abs(dm*fm))
    if(.not. ieee_is_finite(semimass) .or. .not. ieee_is_finite(scale)) call fail('nonfinite mass diagnostic')
    max_semimass = max(max_semimass,abs(semimass))
    max_semimass_scaled = max(max_semimass_scaled,abs(semimass)/scale)
    rhs_calls = rhs_calls + 1
  end subroutine nonlinear
end program ifrk_density_pair
