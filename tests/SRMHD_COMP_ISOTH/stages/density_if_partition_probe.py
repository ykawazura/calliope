"""Pure byte-pinned source transformation for the isolated IF partition probe.

This module does not import scientific packages, build, execute or access donors.
The caller owns source/archive authority, exclusive output paths and execution.
"""
import hashlib
from collections.abc import Mapping

ADVANCE = 'src/model/SRMHD_COMP_ISOTH/advance.F90'
MAIN = 'src/calliope.F90'
ORIGINAL_SHA256 = {
    ADVANCE: '50902cf58c6eadf94c74db61b46d8998103e8bfaa0995a1f3f18475fe500ce1e',
    MAIN: 'e3b046194669fe50a9e096e59b2ae93817090a14c5a2a450532ea08f4df615aa',
}
SELECTED_DESIGN_SHA256 = 'e65d3f69f221d9dc2cdeb6d80fb23d1fc3b9bf6249d67c862084e574198608f5'
OUTPUT_FILE = 'partition_probe.txt'
OUTPUT_SCHEMA = 'density_if_partition_probe_v1'

# All additions below exist only in an authenticated, generated test copy.
DECLARATIONS = '''
  ! Isolated component test state; alpha1 is the unchanged normal solve path.
  real(r8) :: ifp_alpha = 1.d0, ifp_dt_adv = 0.d0
  logical :: ifp_capture = .false.
  real(r8) :: ifp_loc(nbgt) = 0.d0, ifp_density(2) = 0.d0
  complex(r8), allocatable :: ifp_cold(:,:,:)
'''

NATIVE = r'''
  ! Field-aware IF adapter: original expression first, alpha1 has no new multiply.
  subroutine ifp_get_imp(value, t, ax, ay, az, coeff, coeff_h, nexp, field)
    implicit none
    real(r8), intent(out) :: value
    real(r8), intent(in) :: t, ax, ay, az, coeff, coeff_h
    integer, intent(in) :: nexp, field
    call get_imp_terms_tintg(value, t, ax, ay, az, coeff, coeff_h, nexp)
    if(field == ilnD .and. ifp_alpha /= 1.d0) value = ifp_alpha*value
  end subroutine ifp_get_imp

  ! Invoked only by the exact, root-read component mode. No time step is accepted.
  subroutine if_partition_probe
    use iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use grid, only: nlx, nly, nlz, nkx, nkz, nky, kx, ky, kz, ikx, iky, ikz
    use grid, only: ikx_st, ikx_en, ikz_st, ikz_en, iky_st, iky_en
    use grid, only: ilx_st, ilx_en, ily_st, ily_en, ilz_st, ilz_en, k2_max
    use time, only: tt, dt
    use shearing_box, only: tsc
    use params, only: budget, reg_on
    use force, only: driven
    use mp, only: proc0, nproc, broadcast, sum_allreduce, max_allreduce, min_allreduce
    use srmhd_util, only: abort_run, tmr_on, tmr_off, itmr_step
    implicit none
    real(r8), parameter :: alphas(3) = (/1.d0, .5d0, 0.d0/)
    integer, parameter :: nc = 56
    complex(r8), allocatable :: base(:,:,:,:), refn(:,:,:,:), lin(:,:,:,:)
    complex(r8), allocatable :: actualif(:,:,:,:), before_n(:,:,:,:), before_c(:,:,:)
    complex(r8), allocatable :: projected(:,:,:), work_k(:,:,:), cold_ref(:,:,:)
    real(r8), allocatable :: work_r(:,:,:)
    real(r8) :: t0, s0, dt0, rn, coeff, lam, dre, dimag, before_re, before_im, after_re, after_im
    real(r8) :: err(nc), scale(nc), ratio(nc), at_scale(nc), localerr(nc), localscale(nc)
    real(r8) :: aerr, ascale, aratio, allowance, rr, vals(4), lhs, rhs
    real(r8) :: ref_loc(nbgt), ref_den(2), mass_rate_scale, energy_rate_scale, locrates(4), refrates(4)
    real(r8) :: relevant(4), rate_allow, rate_res, rate_ratio, naive_res, naive_scale, naive_allow, naive_ratio
    real(r8) :: raw_change, rhs_change, correction_change, state_delta, projected_imag, lu_imag
    complex(r8) :: diff, wrongn, wrongtotal, reftotal
    integer :: bad(nc), number(nc), arg(nc), localarg(nc), own, owners, fixture, ios, uf, iu
    integer :: a, i, j, k, n, part, group, channel, code, ai, ak, aj, rawbad, budgetbad, clockbad, scratchbad, naivebad
    logical :: groups(4), has_adjust, bits_ok, finite_ok
    character(len=256) :: line, extra, env

    call get_environment_variable('NSLOTS', env, status=ios)
    if(ios /= 0 .or. trim(env) /= '4') call abort_run('partition probe requires four allocated slots')
    call get_environment_variable('NHOSTS', env, status=ios)
    if(ios /= 0 .or. trim(env) /= '1') call abort_run('partition probe requires one allocated host')
    call get_environment_variable('JOB_ID', env, status=ios)
    if(ios /= 0 .or. len_trim(env) == 0) call abort_run('partition probe requires positive job identity')
    do i = 1, len_trim(env)
      if(env(i:i) < '0' .or. env(i:i) > '9') call abort_run('partition probe job identity malformed')
    enddo
    read(env, *, iostat=ios) i
    if(ios /= 0 .or. i <= 0) call abort_run('partition probe job identity invalid')
    fixture = 0
    if(proc0) then
      open(newunit=iu, file='partition_probe.mode', status='old', action='read', iostat=ios)
      if(ios /= 0) call abort_run('partition probe mode missing')
      read(iu, '(a)', iostat=ios) line
      if(ios /= 0) call abort_run('partition probe mode malformed')
      select case(trim(line))
      case('1'); fixture = 1
      case('2'); fixture = 2
      case('3'); fixture = 3
      case('4'); fixture = 4
      case default; call abort_run('partition probe mode must be one fixed enum')
      end select
      read(iu, '(a)', iostat=ios) extra
      close(iu)
      if(ios >= 0) call abort_run('partition probe mode has extra rows')
    endif
    call broadcast(fixture)
    if(nproc /= 4 .or. nly /= nlx .or. nlz /= nlx) call abort_run('partition probe allocation/grid differs')
    if((fixture <= 3 .and. nlx /= 16) .or. (fixture == 4 .and. nlx /= 64)) &
      call abort_run('partition probe fixture/grid mismatch')
    if(.not. budget .or. reg_on .or. driven) call abort_run('partition probe requires budget and forcing/RJD off')
    inquire(file='dt_adjust', exist=has_adjust)
    if(has_adjust) call abort_run('partition probe forbids dt adjustment')
    if(ifp_capture .or. counter /= 0 .or. istep_adv /= 0) call abort_run('partition probe is single invocation')
    call tmr_on(itmr_step) ! component timer, not accepted evolution steps
    call init_work_fields
    if(.not. density_split_active .or. filt_on(ilnD)) call abort_run('partition probe requires active unfiltered split density')
    call pack_state(u0)
    counter = 1 ! match original solve initialization; still zero accepted steps
    allocate(base(ikx_st:ikx_en,ikz_st:ikz_en,iky_st:iky_en,nfields))
    allocate(refn(ikx_st:ikx_en,ikz_st:ikz_en,iky_st:iky_en,nfields))
    allocate(lin(ikx_st:ikx_en,ikz_st:ikz_en,iky_st:iky_en,nfields))
    allocate(actualif(ikx_st:ikx_en,ikz_st:ikz_en,iky_st:iky_en,nfields))
    allocate(before_n(ikx_st:ikx_en,ikz_st:ikz_en,iky_st:iky_en,nfields))
    allocate(projected(ikx_st:ikx_en,ikz_st:ikz_en,iky_st:iky_en))
    allocate(work_k(ikx_st:ikx_en,ikz_st:ikz_en,iky_st:iky_en))
    allocate(before_c(ikx_st:ikx_en,ikz_st:ikz_en,iky_st:iky_en))
    allocate(cold_ref(ikx_st:ikx_en,ikz_st:ikz_en,iky_st:iky_en))
    allocate(ifp_cold(ikx_st:ikx_en,ikz_st:ikz_en,iky_st:iky_en))
    base = u0
    allocate(work_r(ily_st:ily_en, ilz_st:ilz_en, ilx_st:ilx_en))
    rn = 1.d0/(dble(nlx)*dble(nly)*dble(nlz))
    t0 = tt; s0 = tsc; dt0 = dt
    if(.not. all(ieee_is_finite((/t0,s0,dt0/))) .or. dt0 <= 0.d0 .or. t0 /= 0.d0 .or. s0 /= 0.d0) &
      call abort_run('partition probe requires finite zero clocks and fixed positive dt')
    dre = 0.d0; dimag = 0.d0
    if(fixture == 2 .or. fixture == 3) dre = .005d0
    if(fixture == 3) dimag = .001d0
    own = 0; before_re = 0.d0; before_im = 0.d0; after_re = 0.d0; after_im = 0.d0; lam = 0.d0
    i = nlx/2+1; k = 1; j = 1
    if(i >= ikx_st .and. i <= ikx_en .and. k >= ikz_st .and. k <= ikz_en .and. j >= iky_st .and. j <= iky_en) then
      own = 1
      if(ikx(i) /= nlx/2 .or. ikz(k) /= 0 .or. iky(j) /= 0) call abort_run('partition target mode is not self conjugate')
      before_re = real(base(i,k,j,ilnD),r8); before_im = aimag(base(i,k,j,ilnD))
      if(dre /= 0.d0 .or. dimag /= 0.d0) base(i,k,j,ilnD) = base(i,k,j,ilnD)+cmplx(dre,dimag,r8)
      after_re = real(base(i,k,j,ilnD),r8); after_im = aimag(base(i,k,j,ilnD))
      call get_imp_terms_tintg(coeff, 1.d0, kx(i), ky(j), kz(k), dcoef(ilnD), dcoef_h(ilnD), dcoef_exp(ilnD))
      lam = -coeff
    endif
    owners = own; call sum_allreduce(owners)
    call sum_allreduce(before_re); call sum_allreduce(before_im); call sum_allreduce(after_re); call sum_allreduce(after_im)
    call sum_allreduce(lam)
    if(owners /= 1 .or. .not. ieee_is_finite(lam) .or. lam <= 0.d0) &
      call abort_run('diagnostic_inconclusive: partition target owner/rate')
    do j = iky_st, iky_en
      do k = ikz_st, ikz_en
        do i = ikx_st, ikx_en
          do n = 1, nfields
            call get_imp_terms_tintg(coeff,1.d0,kx(i),ky(j),kz(k),dcoef(n),dcoef_h(n),dcoef_exp(n))
            lin(i,k,j,n) = coeff*base(i,k,j,n)
          enddo
        enddo
      enddo
    enddo
    work_k = lin(:,:,:,ilnD)
    call p3dfft_btran_c2r(work_k, work_r, 'tff')
    call p3dfft_ftran_r2c(work_r, projected, 'fft')
    projected = rn*projected ! scratch-only P Lu, never applied to the actual RHS
    projected_imag = 0.d0; lu_imag = 0.d0
    if(own == 1) then
      projected_imag = aimag(projected(nlx/2+1,1,1)); lu_imag = aimag(lin(nlx/2+1,1,1,ilnD))
    endif
    call sum_allreduce(projected_imag); call sum_allreduce(lu_imag)
    if(proc0) then
      open(newunit=uf,file='partition_probe.txt',status='new',action='write',iostat=ios)
      if(ios /= 0) call abort_run('partition probe output must be fresh')
      write(uf,'(a)') '# density_if_partition_probe_v1'
      write(uf,'(a,5(1x,i0),1x,es26.17e3)') 'META',fixture,nlx,nproc,storage_size(1.d0),precision(1.d0),epsilon(1.d0)
      write(uf,'(a,4(1x,i0),7(1x,es26.17e3))') 'INJECTION',nlx/2+1,1,1,owners,lam,before_re,before_im,after_re,after_im,dre,dimag
      flush(uf)
    endif
    ifp_capture = .true.
    do a = 1, 3
      ifp_alpha = alphas(a)
      bgt = 0.d0; bgt_density = 0.d0; bgt_pending = .false.
      ifp_loc = 0.d0; ifp_density = 0.d0; ifp_dt_adv = 0.d0
      call get_nonlinear_terms(base,1)
      before_n = exp_terms; before_c = density_correction_k
      if(a == 1) then
        refn = exp_terms; cold_ref = ifp_cold
      endif
      do j = iky_st, iky_en
        do k = ikz_st, ikz_en
          do i = ikx_st, ikx_en
            do n = 1, nfields
              call ifp_get_imp(coeff,1.d0,kx(i),ky(j),kz(k),dcoef(n),dcoef_h(n),dcoef_exp(n),n)
              actualif(i,k,j,n) = coeff*base(i,k,j,n)
            enddo
          enddo
        enddo
      enddo
      finite_ok = all(ieee_is_finite(real(exp_terms,r8))) .and. all(ieee_is_finite(aimag(exp_terms))) &
          .and. all(ieee_is_finite(real(actualif,r8))) .and. all(ieee_is_finite(aimag(actualif))) &
          .and. all(ieee_is_finite(real(lin,r8))) .and. all(ieee_is_finite(aimag(lin))) &
          .and. all(ieee_is_finite(real(ifp_cold,r8))) .and. all(ieee_is_finite(aimag(ifp_cold))) &
          .and. all(ieee_is_finite(real(projected,r8))) .and. all(ieee_is_finite(aimag(projected)))
      if(.not. finite_ok) call abort_run('partition probe captured nonfinite raw coefficient')
      raw_change = maxval(abs(ifp_cold-cold_ref)); call max_allreduce(raw_change)
      if(raw_change /= 0.d0) call abort_run('partition original Cold changed across alpha')
      err = 0.d0; scale = 0.d0; ratio = 0.d0; bad = 0; number = 0; arg = huge(1); at_scale = 0.d0
      do j = iky_st, iky_en
        do k = ikz_st, ikz_en
          do i = ikx_st, ikx_en
            groups = (/.true.,ikx(i)==0.and.ikz(k)==0.and.iky(j)==0, &
              abs(ikx(i))==nlx/2.or.abs(ikz(k))==nlz/2.or.iky(j)==0.or.iky(j)==nly/2, &
              i==nlx/2+1.and.k==1.and.j==1/)
            code = i+nkx*((k-1)+nkz*(j-1))
            do n = 1, nfields
              diff = (exp_terms(i,k,j,n)+actualif(i,k,j,n))-(refn(i,k,j,n)+lin(i,k,j,n))
              do part = 1, 2
                if(part == 1) then
                  rr = real(diff,r8)
                  vals = (/real(exp_terms(i,k,j,n),r8),real(actualif(i,k,j,n),r8),real(refn(i,k,j,n),r8),real(lin(i,k,j,n),r8)/)
                else
                  rr = aimag(diff)
                  vals = (/aimag(exp_terms(i,k,j,n)),aimag(actualif(i,k,j,n)),aimag(refn(i,k,j,n)),aimag(lin(i,k,j,n))/)
                endif
                aerr = abs(rr); ascale = sum(abs(vals)); allowance = 64.d0*epsilon(1.d0)*ascale
                if(.not. all(ieee_is_finite((/rr,ascale,allowance/)))) call abort_run('partition raw metric nonfinite')
                aratio = 0.d0
                if(allowance > 0.d0) then
                  if(aerr > 0.d0 .and. allowance < aerr/huge(1.d0)) then
                    aratio = huge(1.d0)
                  else
                    aratio = aerr/allowance
                  endif
                elseif(aerr > 0.d0) then
                  aratio = huge(1.d0)
                endif
                do group = 1, 4
                  if(.not. groups(group)) cycle
                  channel = ((group-1)*nfields+(n-1))*2+part
                  number(channel) = number(channel)+1
                  if(aerr > allowance) bad(channel) = bad(channel)+1
                  if(arg(channel)==huge(1) .or. aerr>err(channel)) then
                    err(channel) = aerr; arg(channel) = code; at_scale(channel) = ascale
                  endif
                  scale(channel) = max(scale(channel),ascale); ratio(channel) = max(ratio(channel),aratio)
                enddo
              enddo
            enddo
          enddo
        enddo
      enddo
      localerr = err; localarg = arg; localscale = at_scale
      call max_allreduce(err); call max_allreduce(scale); call max_allreduce(ratio)
      where(localerr /= err) arg = huge(1)
      call min_allreduce(arg)
      at_scale = 0.d0
      where(localerr == err .and. localarg == arg) at_scale = localscale
      call sum_allreduce(at_scale); call sum_allreduce(bad); call sum_allreduce(number)
      rawbad = sum(bad)
      if(proc0) then
        do group = 1, 4
          do n = 1, nfields
            do part = 1, 2
              channel = ((group-1)*nfields+(n-1))*2+part
              code=arg(channel)-1;ai=mod(code,nkx)+1;ak=mod(code/nkx,nkz)+1;aj=code/(nkx*nkz)+1
              write(uf,'(a,1x,es26.17e3,3(1x,i0),3(1x,es26.17e3),5(1x,i0),1x,es26.17e3)') &
                'RAW',ifp_alpha,group,n,part,err(channel),scale(channel),ratio(channel),bad(channel),number(channel),ai,ak,aj,at_scale(channel)
            enddo
          enddo
        enddo
      endif
      naive_res=0.d0;naive_scale=0.d0;naive_allow=0.d0;naive_ratio=0.d0;naivebad=0
      if(own == 1) then
        i=nlx/2+1;k=1;j=1
        wrongn = refn(i,k,j,ilnD)
        if(ifp_alpha /= 1.d0) wrongn = wrongn+(1.d0-ifp_alpha)*projected(i,k,j)
        wrongtotal = wrongn+actualif(i,k,j,ilnD); reftotal=refn(i,k,j,ilnD)+lin(i,k,j,ilnD)
        naive_res=aimag(wrongtotal-reftotal)
        naive_scale=abs(aimag(wrongn))+abs(aimag(actualif(i,k,j,ilnD)))+abs(aimag(refn(i,k,j,ilnD)))+abs(aimag(lin(i,k,j,ilnD)))
        naive_allow=64.d0*epsilon(1.d0)*naive_scale
        if(naive_allow>0.d0) then
          if(abs(naive_res)>0.d0.and.naive_allow<abs(naive_res)/huge(1.d0)) then
            naive_ratio=huge(1.d0)
          else
            naive_ratio=abs(naive_res)/naive_allow
          endif
        elseif(naive_res/=0.d0) then
          naive_ratio=huge(1.d0)
        endif
        if(abs(naive_res)>naive_allow) naivebad=1
      endif
      call sum_allreduce(naive_res);call sum_allreduce(naive_scale);call sum_allreduce(naive_allow)
      call sum_allreduce(naive_ratio);call sum_allreduce(naivebad)
      if(.not. all(ieee_is_finite((/naive_res,naive_scale,naive_allow,naive_ratio,projected_imag,lu_imag/)))) &
        call abort_run('partition naive metric nonfinite')
      if(proc0) write(uf,'(a,8(1x,es26.17e3),1x,i0)') 'NAIVE',ifp_alpha,naive_res,naive_scale,naive_allow,naive_ratio,lam,projected_imag,lu_imag,naivebad
      call stage_budget(1,base) ! capture loc/rates BEFORE b_rk=1/4 weighting
      rhs_change=maxval(abs(exp_terms-before_n)); correction_change=maxval(abs(density_correction_k-before_c))
      call max_allreduce(rhs_change);call max_allreduce(correction_change)
      bits_ok=all(transfer(exp_terms,(/0_int64/),2*size(exp_terms))==transfer(before_n,(/0_int64/),2*size(before_n))) &
        .and. all(transfer(density_correction_k,(/0_int64/),2*size(density_correction_k))==transfer(before_c,(/0_int64/),2*size(before_c)))
      scratchbad=0
      if(.not. bits_ok) scratchbad=1
      call sum_allreduce(scratchbad)
      state_delta=maxval(abs(base-u0));call max_allreduce(state_delta)
      bits_ok=all(transfer(base,(/0_int64/),2*size(base))==transfer(u0,(/0_int64/),2*size(u0)))
      ! u0 is restored to the injected frozen input below before all alpha calls.
      clockbad=0
      if(.not. bits_ok .or. tt/=t0 .or. tsc/=s0 .or. dt/=dt0 .or. istep_adv/=0) clockbad=1
      call sum_allreduce(clockbad)
      if(.not. all(ieee_is_finite(ifp_loc)) .or. .not. all(ieee_is_finite(ifp_density)) .or. &
        .not. all(ieee_is_finite((/mon_pre(imon_M),mon_pre(imon_E),ifp_dt_adv,rhs_change,correction_change,state_delta/))) &
        .or. ifp_dt_adv<=0.d0) call abort_run('partition budget/state metric nonfinite')
      if(a==1) then
        ref_loc=ifp_loc;ref_den=ifp_density
      endif
      locrates=(/ifp_loc(1)+ifp_loc(2),ifp_loc(3)+ifp_loc(5),ifp_loc(4),ifp_loc(3)-ifp_loc(4)-ifp_density(2)/)
      refrates=(/ref_loc(1)+ref_loc(2),ref_loc(3)+ref_loc(5),ref_loc(4),ref_loc(3)-ref_loc(4)-ref_den(2)/)
      relevant=(/abs(ifp_loc(1))+abs(ifp_loc(2))+abs(ref_loc(1))+abs(ref_loc(2)), &
        abs(ifp_loc(3))+abs(ifp_loc(5))+abs(ref_loc(3))+abs(ref_loc(5)), &
        abs(ifp_loc(4))+abs(ref_loc(4)), &
        abs(ifp_loc(3))+abs(ifp_loc(4))+abs(ifp_density(2))+abs(ref_loc(3))+abs(ref_loc(4))+abs(ref_den(2))/)
      mass_rate_scale=abs(mon_pre(imon_M))/ifp_dt_adv;energy_rate_scale=abs(mon_pre(imon_E))/ifp_dt_adv
      budgetbad=0
      if(proc0) then
        write(uf,'(a,5(1x,es26.17e3))') 'STATE',ifp_alpha,tt,tsc,dt,state_delta
        write(uf,'(a,21(1x,es26.17e3))') 'CAPTURE',ifp_alpha,ifp_loc,ifp_density,mon_pre(imon_M),mon_pre(imon_E),ifp_dt_adv
        write(uf,'(a,4(1x,es26.17e3),1x,i0)') 'SCRATCH',ifp_alpha,state_delta,rhs_change,correction_change,scratchbad
      endif
      do n=1,4
        rate_allow=1.d-11*max(merge(mass_rate_scale,energy_rate_scale,n==1),relevant(n))
        rate_res=locrates(n)-refrates(n);rate_ratio=0.d0
        if(rate_allow>0.d0) then
          if(abs(rate_res)>0.d0.and.rate_allow<abs(rate_res)/huge(1.d0)) then
            rate_ratio=huge(1.d0)
          else
            rate_ratio=abs(rate_res)/rate_allow
          endif
        elseif(rate_res/=0.d0) then
          rate_ratio=huge(1.d0)
        endif
        ios=0
        if(abs(rate_res)>rate_allow) ios=1
        budgetbad=budgetbad+ios
        if(.not. all(ieee_is_finite((/locrates(n),refrates(n),rate_allow,rate_res,rate_ratio/)))) &
          call abort_run('partition rate metric nonfinite')
        if(proc0) write(uf,'(a,1x,es26.17e3,1x,i0,5(1x,es26.17e3),1x,i0)') &
          'RATE',ifp_alpha,n,locrates(n),refrates(n),rate_allow,rate_res,rate_ratio,ios
      enddo
      if(proc0) then
        write(uf,'(a,1x,es26.17e3,5(1x,i0))') 'END_ALPHA',ifp_alpha,rawbad,budgetbad,clockbad,scratchbad,naivebad
        flush(uf)
      endif
      if(rawbad/=0.or.budgetbad/=0.or.clockbad/=0.or.scratchbad/=0) call abort_run('partition component validity gate failed')
      if(a==1.and.naivebad/=0) call abort_run('partition naive alpha1 gate failed')
      if(fixture==3.and.a>1.and.naivebad/=1) call abort_run('diagnostic_inconclusive: naive target signal unresolved')
    enddo
    ifp_alpha=1.d0;ifp_capture=.false.
    bgt=0.d0;bgt_density=0.d0;bgt_pending=.false.
    call tmr_off(itmr_step)
    if(proc0) then
      write(uf,'(a,3(1x,i0))') 'COMPONENT_COMPLETE',fixture,3,0
      flush(uf);close(uf)
    endif
    deallocate(base,refn,lin,actualif,before_n,before_c,projected,work_k,work_r,cold_ref,ifp_cold)
  end subroutine if_partition_probe
'''


def _once(text, old, new):
    if text.count(old) != 1:
        raise ValueError('source anchor is not unique')
    return text.replace(old, new, 1)


def transform_sources(mapping):
    """Return a new full mapping, modifying exactly two authenticated byte leaves."""
    if not isinstance(mapping, Mapping) or any(type(k) is not str or type(v) is not bytes for k,v in mapping.items()):
        raise ValueError('mapping of relative source names to bytes required')
    for name, digest in ORIGINAL_SHA256.items():
        if name not in mapping or hashlib.sha256(mapping[name]).hexdigest() != digest:
            raise ValueError('original source authority mismatch: '+name)
    result = dict(mapping)
    advance = mapping[ADVANCE].decode('utf-8')
    advance = _once(advance, '  public :: solve, allocate_advance, deallocate_advance\n',
                    '  public :: solve, allocate_advance, deallocate_advance, if_partition_probe\n')
    advance = _once(advance, '\ncontains\n', DECLARATIONS+'\ncontains\n')
    # All seven actual solve calls use the field-aware adapter, original function retained.
    if advance.count('call get_imp_terms_tintg(imp') != 7:
        raise ValueError('seven original IF calls required')
    advance = advance.replace('call get_imp_terms_tintg(imp', 'call ifp_get_imp(imp')
    if advance.count('dcoef(n), dcoef_h(n), dcoef_exp(n))') != 7:
        raise ValueError('seven field-aware IF argument sites required')
    advance = advance.replace('dcoef(n), dcoef_h(n), dcoef_exp(n))', 'dcoef(n), dcoef_h(n), dcoef_exp(n), n)')
    advance = _once(advance, '    density_correction_k = rn*density_correction_k\n', '''    density_correction_k = rn*density_correction_k
    if(ifp_capture) ifp_cold = density_correction_k
    if(ifp_alpha /= 1.d0) then
      do j = iky_st, iky_en
        do k = ikz_st, ikz_en
          do i = ikx_st, ikx_en
            k2r = (kx(i)**2 + ky(j)**2 + kz(k)**2)/k2_max
            rate = dcoef(ilnD)*k2r + dcoef_h(ilnD)*k2r**dcoef_exp(ilnD)
            density_correction_k(i,k,j) = density_correction_k(i,k,j) + &
              (1.d0-ifp_alpha)*(-rate*u(i,k,j,ilnD))
          enddo
        enddo
      enddo
    endif
''')
    anchor='              f(i,k,j,n) = -(dcoef(n)*k2r + dcoef_h(n)*k2r**dcoef_exp(n))*u(i,k,j,n)\n'
    advance = _once(advance,anchor,anchor+'              if(n == ilnD .and. ifp_alpha /= 1.d0) f(i,k,j,n) = ifp_alpha*f(i,k,j,n)\n')
    anchor='    ! Retain the old ten-entry accumulation, including its undriven shape.\n'
    advance = _once(advance,anchor,'''    if(ifp_capture) then
      ifp_loc = 0.d0
      ifp_loc(1:10) = loc(1:10) ! unweighted native stage rates
      if(driven) ifp_loc(11:15) = loc(11:15)
    endif
'''+anchor)
    anchor='      call density_diffusion_budget(density_rates)\n'
    advance = _once(advance,anchor,anchor+'      if(ifp_capture) ifp_density = density_rates ! before b_rk weighting\n')
    anchor='      if(proc0) then\n        write (unit=cfl_unit,'
    advance = _once(advance,anchor,'      if(ifp_capture) ifp_dt_adv = dt_adv\n'+anchor)
    advance = _once(advance,'end module advance\n',NATIVE+'\nend module advance\n')
    # The injected base is the frozen input against which every evaluation is checked.
    advance = _once(advance,'    ifp_capture = .true.\n','    u0 = base\n    ifp_capture = .true.\n')
    main = mapping[MAIN].decode('utf-8')
    main = _once(main,'  use mp, only: init_mp, finish_mp, proc0\n','  use mp, only: init_mp, finish_mp, proc0, broadcast\n')
    main = _once(main,'  use advance, only :solve, allocate_advance, deallocate_advance\n',
                 '  use advance, only :solve, allocate_advance, deallocate_advance, if_partition_probe\n')
    main = _once(main,'  integer :: istep\n','  integer :: istep\n  logical :: partition_mode\n')
    anchor='  if (proc0) write(*, \'("Initialization done")\')\n'
    hook='''
  partition_mode = .false.
  if(proc0) inquire(file='partition_probe.mode', exist=partition_mode)
  call broadcast(partition_mode)
  if(partition_mode) then
    call if_partition_probe
    call deallocate_advance
    call finish_diagnostics
    call finish_fields
    call finish_mp
    stop 0
  endif
'''
    main = _once(main,anchor,anchor+hook)
    result[ADVANCE] = advance.encode('utf-8')
    result[MAIN] = main.encode('utf-8')
    return result


def transformation_receipt(before, after):
    """Pure metadata proof; does not build or execute transformed sources."""
    expected = transform_sources(before)
    if dict(after) != expected:
        raise ValueError('transformed mapping differs from deterministic generator')
    changes = [name for name in before if before[name] != after[name]]
    if set(changes) != {ADVANCE, MAIN}:
        raise ValueError('exactly two transformed leaves required')
    return dict(schema='srmhd-if-partition-source-transform-v1',changed=sorted(changes),
                original_sha256={n:hashlib.sha256(before[n]).hexdigest() for n in changes},
                transformed_sha256={n:hashlib.sha256(after[n]).hexdigest() for n in changes},
                unchanged_leaves=len(before)-2,selected_design_sha256=SELECTED_DESIGN_SHA256,
                scientific_execution=False)

# The committed specification is independent of deployment controls and source maps.
import json
from pathlib import Path
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SPEC = HERE/'density_if_partition_probe_spec.json'
SPEC_SHA256 = '0e187dde4d57f9136bd9275d435c9b4224292fb356cc30dfa3f80636f47ab9bb'

def read_spec():
    if any(p.is_symlink() for p in (SPEC, *SPEC.parents)):
        raise ValueError('aliased specification path')
    payload=SPEC.read_bytes()
    if hashlib.sha256(payload).hexdigest()!=SPEC_SHA256:
        raise ValueError('committed specification changed')
    def pairs(items):
        out={}
        for k,v in items:
            if k in out:raise ValueError('duplicate specification key')
            out[k]=v
        return out
    spec=json.loads(payload,object_pairs_hook=pairs,parse_constant=lambda x:(_ for _ in ()).throw(ValueError('nonfinite specification')))
    if spec['selected_design_sha256']!=SELECTED_DESIGN_SHA256:
        raise ValueError('selected design identity changed')
    return spec


"""Private orchestration fragment; joined after the pure source generator.

Requires only ROOT, HERE, read_spec(), and transform_sources(mapping) from that
generator.  Importing this fragment performs no I/O or execution.
"""
import hashlib
import json
import math
import os
from pathlib import Path, PurePosixPath
import platform
import re
import shlex
import shutil
import signal
import subprocess
import sys
import time


def _dipp_need(ok, message):
    if not ok:
        raise ValueError(message)


def _dipp_plain(path):
    p = Path(os.path.abspath(path))
    _dipp_need(not any(q.is_symlink() for q in (p, *p.parents)), 'aliased required path')
    return p


def _dipp_rel(name):
    p = PurePosixPath(name)
    _dipp_need(type(name) is str and bool(name) and bool(p.parts) and not p.is_absolute()
               and p.as_posix() == name and '..' not in p.parts and '\\' not in name,
               'unsafe relative artifact name')
    return p


def _dipp_desc(path):
    p = _dipp_plain(path)
    _dipp_need(p.is_file(), 'regular artifact required')
    h, m, size = hashlib.sha256(), hashlib.md5(), 0
    with p.open('rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block); m.update(block); size += len(block)
    return dict(size_bytes=size, sha256=h.hexdigest(), md5=m.hexdigest())


def _dipp_normal(d):
    size = d['size_bytes'] if 'size_bytes' in d else d['size']
    _dipp_need(type(size) is int and size >= 0, 'invalid descriptor size')
    _dipp_need(type(d['sha256']) is str and re.fullmatch('[0-9a-f]{64}', d['sha256'])
               and type(d['md5']) is str and re.fullmatch('[0-9a-f]{32}', d['md5']),
               'invalid descriptor digests')
    return dict(size_bytes=size, sha256=d['sha256'], md5=d['md5'])


def _dipp_finite(value):
    if type(value) is float:
        _dipp_need(math.isfinite(value), 'nonfinite JSON value')
    elif type(value) is dict:
        for v in value.values():
            _dipp_finite(v)
    elif type(value) is list:
        for v in value:
            _dipp_finite(v)


def _dipp_read(path, pin=None):
    p = _dipp_plain(path)
    if pin is not None:
        _dipp_need(re.fullmatch('[0-9a-f]{64}', pin) is not None
                   and _dipp_desc(p)['sha256'] == pin, 'external JSON pin differs')
    def pairs(items):
        result = {}
        for k, v in items:
            _dipp_need(k not in result, 'duplicate JSON key')
            result[k] = v
        return result
    d = json.loads(p.read_text(), object_pairs_hook=pairs,
                   parse_constant=lambda x: (_ for _ in ()).throw(ValueError('nonfinite JSON')))
    _dipp_need(type(d) is dict, 'JSON object required')
    _dipp_finite(d)
    return d


def _dipp_write(path, value):
    _dipp_finite(value)
    with _dipp_plain(path).open('x') as f:
        f.write(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + '\n')


def _dipp_copy(source, target):
    source, target = _dipp_plain(source), _dipp_plain(target)
    _dipp_need(source.is_file() and not target.exists(), 'copy requires fresh regular target')
    with source.open('rb') as a, target.open('xb') as b:
        shutil.copyfileobj(a, b)
    _dipp_need(_dipp_desc(source) == _dipp_desc(target), 'copied bytes differ')


def _dipp_guard(s):
    r = _dipp_plain(ROOT)
    _dipp_need(sys.flags.isolated == 1 and sys.dont_write_bytecode,
               'workflow requires Python -I -B')
    _dipp_need(platform.system() == 'Linux' and str(r) == s['remote_root']
               and _dipp_plain(Path.cwd()) == r, 'dedicated allocated Linux root required')
    _dipp_need(os.environ.get('NSLOTS') == '4' and os.environ.get('NHOSTS') == '1'
               and re.fullmatch('[1-9][0-9]*', os.environ.get('JOB_ID', '')),
               'allocated4slots/1host required')
    return r


def _dipp_inventory(root, resource):
    count = size = 0
    for parent, dirs, files in os.walk(root, followlinks=False):
        for name in dirs:
            _dipp_need(not (Path(parent)/name).is_symlink(), 'aliased output directory')
        for name in files:
            p = Path(parent)/name
            _dipp_need(not p.is_symlink() and p.is_file(), 'nonregular output artifact')
            count += 1; size += p.stat().st_size
            _dipp_need(count <= resource['hard_file_count']
                       and size <= resource['hard_payload_bytes'], 'hard inventory cap exceeded')
    return dict(files=count, bytes=size)


def _dipp_sources(root, path, pin, s):
    source = _dipp_read(path, pin)
    previous = s['previous_runtime_sources']
    _dipp_need(len(previous) == 372 and len(source) == 376
               and set(source) == set(previous) | set(s['new_exact_paths'])
               and not set(previous) & set(s['new_exact_paths']), 'runtime372+4 partition differs')
    _dipp_need(all(source[n] == h for n, h in previous.items()), 'previous runtime changed')
    for n, h in source.items():
        _dipp_rel(n)
        _dipp_need(Path(n).suffix.lower() not in ('.o', '.mod', '.a') and Path(n).name != 'calliope'
                   and type(h) is str and re.fullmatch('[0-9a-f]{64}', h)
                   and _dipp_desc(root/n)['sha256'] == h, 'runtime source changed')
    return source


def _dipp_origin(rule, snapshot):
    origin = _dipp_plain(rule['root'])
    mp = origin/_dipp_rel(rule['manifest'])
    mf = _dipp_read(mp, rule['manifest_sha256'])
    _dipp_need(all(mf.get(k) == v for k, v in rule['identity'].items()),
               'original manifest identity differs')
    snapshot[str(mp)] = _dipp_desc(mp)
    return origin, mf


def _dipp_bound_leaf(origin, mf, leaf, snapshot, expected=None):
    p = origin/_dipp_rel(leaf)
    d = _dipp_desc(p)
    _dipp_need(d == _dipp_normal(mf['files'][leaf]), 'original leaf differs from manifest')
    if expected is not None:
        _dipp_need(d == _dipp_normal(expected), 'fixed original leaf descriptor differs')
    snapshot[str(p)] = d
    return p


def _dipp_authenticate(s):
    snapshot = {}
    a = s['compiled_authority']; origin, mf = _dipp_origin(a, snapshot)
    sp = _dipp_bound_leaf(origin, mf, a['source_manifest'], snapshot)
    sources = _dipp_read(sp, a['source_manifest_sha256'])
    _dipp_need(len(sources) == a['source_count'] == 332, 'compiled source332 required')
    for n, h in sources.items():
        _dipp_rel(n)
        _dipp_need(Path(n).suffix.lower() not in ('.o', '.mod', '.a')
                   and Path(n).name != 'calliope', 'compiled artifact in source map')
        p = _dipp_bound_leaf(origin, mf, n, snapshot)
        _dipp_need(_dipp_desc(p)['sha256'] == h, 'compiled source differs')
    bp = _dipp_bound_leaf(origin, mf, a['build_receipt'], snapshot)
    built = _dipp_read(bp, a['build_receipt_sha256'])
    _dipp_need(built['pass_'] is True and built['source_unchanged'] is True
               and built['dependencies_unchanged'] is True and built['serial'] is True
               and built['source_files'] == 332 and built['source_manifest_sha256'] == a['source_manifest_sha256']
               and built['compile_flags'] == s['compiler']['flags']
               and built['dependencies'] == s['dependencies']
               and built['build_command']['argv'] == s['compiler']['make_argv']
               and all(x['argv'] == [s['compiler']['mpif90'],x['argv'][-1]] for x in built['compiler']),
               'compiled build receipt/tool argv differs')
    _dipp_bound_leaf(origin, mf, a['binary']['path'], snapshot, a['binary'])
    rules = {'compatibility': s['compatibility'], **s['fixture_authorities']}
    providers = {}
    for name, rule in rules.items():
        old, oldmf = _dipp_origin(rule, snapshot); prefix = str(_dipp_rel(rule['case_prefix']))
        _dipp_bound_leaf(old, oldmf, prefix+'/calliope.in', snapshot, rule['calliope_in'])
        _dipp_bound_leaf(old, oldmf, prefix+'/case.json', snapshot, rule['case_json'])
        _dipp_need(len(s['fields']) == 8 and set(rule['ic_descriptors']) == set(s['fields']),
                   'exact original IC8 required')
        for leaf, desc in rule['ic_descriptors'].items():
            _dipp_bound_leaf(old, oldmf, prefix+'/ic/'+leaf, snapshot, desc)
        if name == 'compatibility':
            wanted = {'restart/'+f for f in s['fields']} | {'conservation.dat','budget.dat','cfl.dat'}
            _dipp_need(set(rule['descriptors']) == wanted, 'exact compatibility11 required')
            for leaf, desc in rule['descriptors'].items():
                _dipp_need(_dipp_normal(oldmf['files'][prefix+'/'+leaf]) == _dipp_normal(desc),
                           'compatibility descriptor differs from original MF')
        providers[name] = (old, rule)
    for name, expected in s['dependencies'].items():
        reported = Path(expected['reported_path'])
        resolved = reported.resolve(strict=True)
        _dipp_need(str(resolved) == expected['resolved_path'], 'installed dependency target changed')
        _dipp_need(_dipp_desc(resolved) == _dipp_normal(expected), 'installed dependency changed')
        snapshot[str(resolved)] = _dipp_desc(resolved)
    return sources, built, providers, snapshot


def _dipp_snapshot_ok(snapshot):
    changed = []
    for p, d in snapshot.items():
        try:
            same = _dipp_desc(p) == d
        except (OSError, ValueError):
            same = False
        if not same:
            changed.append(p)
    return dict(pass_=not changed, changed=changed, files=len(snapshot))


def _dipp_environment():
    env = dict(os.environ)
    for n in ('MAKEFLAGS','MFLAGS','MAKEOVERRIDES','GNUMAKEFLAGS','MAKEFILES','GCC_EXEC_PREFIX',
              'COMPILER_PATH','LIBRARY_PATH','CPATH','C_INCLUDE_PATH','CPLUS_INCLUDE_PATH',
              'FC','F77','F90','CC','CXX','FFLAGS','F90FLAGS','LDFLAGS','LIBS','P3DFFT_HOME'):
        env.pop(n, None)
    for n in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
        env[n] = '1'
    env['LC_ALL'] = 'C'
    return env


def _dipp_run(argv, cwd, log, cap, reserve, deadline, root, resource):
    remaining = min(cap, deadline-time.monotonic()-reserve)
    _dipp_need(remaining > 0, 'shared deadline exhausted')
    started = time.monotonic(); child = None; pending = None
    def stop():
        if child is None:
            return
        try:
            os.killpg(child.pid, signal.SIGTERM)
        except ProcessLookupError:
            pass
        try:
            child.wait(timeout=2)
        except subprocess.TimeoutExpired:
            try:
                os.killpg(child.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            child.wait()
    def cancel(signum, frame):
        nonlocal pending
        if child is None:
            pending = signum
            return
        stop(); raise SystemExit(128+signum)
    old = {sig:signal.signal(sig,cancel) for sig in (signal.SIGTERM,signal.SIGINT)}
    timed_out = False; failure = None
    try:
        with _dipp_plain(log).open('x') as handle:
            child = subprocess.Popen(argv, cwd=cwd, env=_dipp_environment(), stdout=handle,
                                     stderr=subprocess.STDOUT, start_new_session=True)
            if pending is not None:
                cancel(pending,None)
            try:
                while child.poll() is None:
                    _dipp_inventory(root,resource)
                    wait = min(.5, remaining-(time.monotonic()-started))
                    if wait <= 0:
                        timed_out = True; stop(); break
                    try:
                        child.wait(timeout=wait)
                    except subprocess.TimeoutExpired:
                        pass
            except BaseException:
                stop(); raise
    except (Exception,SystemExit,KeyboardInterrupt) as error:
        failure = dict(type=type(error).__name__,message=str(error)[:240])
    finally:
        for sig,handler in old.items():
            signal.signal(sig,handler)
    status = child.returncode if child is not None else None
    record = dict(argv=list(argv),status=status,timed_out=timed_out,error=failure,
                  elapsed_s=time.monotonic()-started,log=_dipp_desc(log) if Path(log).is_file() else None)
    _dipp_write(Path(str(log)+'.process.json'),record)
    _dipp_need(failure is None and status == 0 and not timed_out,'process failed: '+Path(log).name)
    _dipp_inventory(root,resource)
    return record


def _dipp_prepare_run(out, name, provider, mode, s):
    run = out/name; _dipp_need(not run.exists(), 'run already exists'); run.mkdir()
    origin, rule = provider; old = origin/rule['case_prefix']
    for folder in ('ic','restart','out1d','out2d','out3d'):
        (run/folder).mkdir()
    for leaf, desc in rule['ic_descriptors'].items():
        _dipp_copy(old/'ic'/leaf,run/'ic'/leaf)
        _dipp_need(_dipp_desc(run/'ic'/leaf) == _dipp_normal(desc),'new IC differs')
        _dipp_copy(run/'ic'/leaf,run/'restart'/leaf)
    _dipp_copy(old/'calliope.in',run/'calliope.in')
    _dipp_copy(old/'case.json',run/'original_case.json')
    _dipp_need(_dipp_desc(run/'calliope.in') == _dipp_normal(rule['calliope_in'])
               and _dipp_desc(run/'original_case.json') == _dipp_normal(rule['case_json']),
               'original input metadata changed during copying')
    # Native max_wall_time is measured in HOURS. Preserve all original input
    # bytes; the parent process caps of60/30 seconds enforce this probe's limits.
    _dipp_copy(run/'calliope.in',run/'calliope_run.in')
    if mode is not None:
        _dipp_need(type(mode) is int and 1 <= mode <= 4,'fixed fixture enum required')
        with (run/s['selected_design']['mode_file']).open('x') as f:
            f.write(str(mode)+'\n')
    return run


def _dipp_native(binary):
    return ['mpirun','-x','LD_LIBRARY_PATH','-x','OMP_NUM_THREADS','-x','OMP_STACKSIZE',
            '--mca','coll_hcoll_enable','0','--map-by','core','--bind-to','core',
            '-n','4',str(binary),'calliope_run']


def _dipp_validate_probe(path, enum, fixture):
    """Validate the complete native scalar contract; no field/FFT calculation."""
    text = _dipp_plain(path).read_text()
    rows = text.splitlines()
    _dipp_need(len(rows) == 199 and rows[0] == '# density_if_partition_probe_v1',
               'complete native component schema required')
    cursor = 1
    def take(tag, length):
        nonlocal cursor
        parts = rows[cursor].split(); cursor += 1
        _dipp_need(len(parts) == length and parts[0] == tag, 'native record order/shape differs: '+tag)
        return parts[1:]
    def integer(token):
        _dipp_need(re.fullmatch('[0-9]+',token) is not None,'unsigned integer token required')
        return int(token)
    def real(token):
        _dipp_need(re.fullmatch(r'[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eEdD][+-]?[0-9]+)?',token) is not None,
                   'real token required')
        value=float(token.replace('D','E').replace('d','e'))
        _dipp_need(math.isfinite(value),'finite native scalar required')
        return value
    eps=sys.float_info.epsilon
    def near(x,y,scale=None):
        scale=abs(x)+abs(y) if scale is None else scale
        _dipp_need(math.isfinite(scale) and scale>=0 and abs(x-y)<=64*eps*scale,
                   'native scalar arithmetic identity differs')
    meta=take('META',7)
    n=fixture['N']
    _dipp_need([integer(v) for v in meta[:5]] == [enum,n,4,64,15]
               and real(meta[5])==eps,'native fixture/precision differs')
    inj=take('INJECTION',12)
    _dipp_need([integer(v) for v in inj[:4]]==[n//2+1,1,1,1],
               'single self-conjugate target owner required')
    lam,bre,bim,are,aim,dre,dimag=map(real,inj[4:])
    _dipp_need(lam>0 and dre==fixture['real_lnD_nyquist_add']
               and dimag==fixture['imag_lnD_nyquist_add'],'native injection/rate differs')
    near(are,bre+dre,abs(are)+abs(bre)+abs(dre))
    near(aim,bim+dimag,abs(aim)+abs(bim)+abs(dimag))
    expected_counts={1:n*n*(n//2+1),2:1,
                     3:n*n*(n//2+1)-(n-1)*(n-1)*(n//2-1),4:1}
    first_state=None; first_capture=None; evaluations=[]
    for alpha in (1.,.5,0.):
        raw=[]
        for group in range(1,5):
            for field in range(1,8):
                for part in range(1,3):
                    row=take('RAW',14)
                    _dipp_need(real(row[0])==alpha and [integer(v) for v in row[1:4]]==[group,field,part],
                               'raw group/field/part coverage differs')
                    err,scale,ratio=map(real,row[4:7]); bad,count=map(integer,row[7:9]); idx=list(map(integer,row[9:12])); at=real(row[12])
                    i,k,j=idx
                    _dipp_need(min(err,scale,ratio,at)>=0 and bad==0 and count==expected_counts[group]
                               and ratio<=1 and at<=scale and err<=64*eps*at,'positive raw identity gate failed')
                    _dipp_need(1<=i<=n and 1<=k<=n and 1<=j<=n//2+1,'raw argmax out of grid')
                    if group==2:_dipp_need(idx==[1,1,1],'zero-mode argmax differs')
                    if group==3:_dipp_need(i==n//2+1 or k==n//2+1 or j in (1,n//2+1),'boundary argmax differs')
                    if group==4:_dipp_need(idx==[n//2+1,1,1],'target argmax differs')
                    raw.append(dict(group=group,field=field,part=part,max_abs_residual=err,
                        max_operand_scale=scale,max_scaled_ratio=ratio,violations=bad,samples=count,
                        argmax=idx,operand_scale_at_argmax=at))
        row=take('NAIVE',10); vals=list(map(real,row[:8])); neg=integer(row[8])
        _dipp_need(vals[0]==alpha and neg in (0,1),'naive control alpha/count differs')
        _,res,scale,allow,ratio,rate,proj,lin=vals
        _dipp_need(min(scale,allow,ratio)>=0 and rate==lam,'negative control scale/rate differs')
        near(allow,64*eps*scale);near(lin,-lam*aim)
        near(res,(1-alpha)*(proj-lin),scale+abs(proj)+abs(lin))
        _dipp_need(neg==int(abs(res)>allow),'negative control violation flag differs')
        if alpha==1:_dipp_need(neg==0 and ratio<=1,'naive default identity failed')
        if enum==3 and alpha!=1:
            _dipp_need(neg==1 and ratio>1 and abs((1-alpha)*(proj-lin))>allow,
                       'diagnostic_inconclusive: negative control signal unresolved')
        naive=dict(alpha=alpha,signed_residual=res,operand_scale=scale,allowance=allow,
                   scaled_ratio=ratio,lambda_=rate,projected_Lu_imag=proj,raw_Lu_imag=lin,violations=neg)
        state=list(map(real,take('STATE',6)))
        _dipp_need(state[0]==alpha and state[1:3]==[0.,0.] and state[3]>0 and state[4]==0,
                   'component clock/input state changed')
        if first_state is None:first_state=state[1:]
        _dipp_need(state[1:]==first_state,'component clocks/dt differ across alpha')
        capture=list(map(real,take('CAPTURE',22)))
        _dipp_need(capture[0]==alpha,'capture alpha differs')
        loc=capture[1:16]; den=capture[16:18]; mass,energy,dtadv=capture[18:21]
        _dipp_need(mass>0 and energy>0 and dtadv>0 and loc[8:]==[0.]*7,
                   'native admissibility or forcing/RJD-off capture differs')
        if first_capture is None:first_capture=capture[1:]
        ref=first_capture[:15];refden=first_capture[15:17]
        for x,y in zip((mass,energy,dtadv),first_capture[17:20]):near(x,y)
        scratch=take('SCRATCH',6)
        _dipp_need(real(scratch[0])==alpha and list(map(real,scratch[1:4]))==[0.,0.,0.]
                   and integer(scratch[4])==0,'budget scratch/input clobber detected')
        actual=[loc[0]+loc[1],loc[2]+loc[4],loc[3],loc[2]-loc[3]-den[1]]
        reference=[ref[0]+ref[1],ref[2]+ref[4],ref[3],ref[2]-ref[3]-refden[1]]
        relevant=[abs(loc[0])+abs(loc[1])+abs(ref[0])+abs(ref[1]),
            abs(loc[2])+abs(loc[4])+abs(ref[2])+abs(ref[4]),abs(loc[3])+abs(ref[3]),
            abs(loc[2])+abs(loc[3])+abs(den[1])+abs(ref[2])+abs(ref[3])+abs(refden[1])]
        budgets=[]
        for metric in range(1,5):
            row=take('RATE',9)
            _dipp_need(real(row[0])==alpha and integer(row[1])==metric,'rate metric coverage differs')
            got,base,allow,res,ratio=map(real,row[2:7]);bad=integer(row[7])
            scale=max(abs(mass if metric==1 else energy)/dtadv,relevant[metric-1])
            near(got,actual[metric-1],relevant[metric-1]);near(base,reference[metric-1],relevant[metric-1])
            near(allow,1e-11*scale);near(res,got-base,abs(got)+abs(base))
            _dipp_need(allow>=0 and ratio>=0 and ratio<=1 and bad==0 and abs(res)<=allow,'fixed-state budget gate failed')
            budgets.append(dict(metric=metric,actual=got,reference=base,allowance=allow,
                                signed_residual=res,scaled_ratio=ratio,violations=bad))
        row=take('END_ALPHA',7)
        _dipp_need(real(row[0])==alpha and list(map(integer,row[1:]))==[0,0,0,0,neg],
                   'native aggregate gates failed')
        evaluations.append(dict(alpha=alpha,raw=raw,naive=naive,clock=state[1:],
            unweighted_native_loc=loc,unweighted_actual_correction=den,
            M0=mass,E0=energy,dt_adv=dtadv,rates=budgets))
    _dipp_need(list(map(integer,take('COMPONENT_COMPLETE',4)))==[enum,3,0] and cursor==len(rows),
               'zero-advance native completion required')
    return dict(pass_=True,fixture=fixture['name'],fixture_enum=enum,N=n,alpha_evaluations=3,
        accepted_steps=0,observed=_dipp_desc(path),injection=dict(indices=[n//2+1,1,1],owners=1,
        lambda_=lam,before=[bre,bim],after=[are,aim],delta=[dre,dimag]),evaluations=evaluations,
        scope='Native fixed-state raw algebra and budget validity only; raw groups overlap',
        scientific_verdict='not_assessed',production_adoption=False)


def _dipp_parse_probe(path, enum, fixture):
    try:
        return _dipp_validate_probe(path,enum,fixture)
    except (Exception,SystemExit) as exc:
        return dict(pass_=False,fixture=fixture['name'],fixture_enum=enum,
            notes=[dict(type=type(exc).__name__,message=str(exc)[:240])],
            scope='Native scalar contract invalid or incomplete; no successful component verdict',
            scientific_verdict='not_assessed',production_adoption=False)


def workflow(args):
    """One bounded build, default compatibility, then four zero-advance probes."""
    s = read_spec(); root = _dipp_guard(s); resource = s['selected_design']['resource']
    start, deadline = args.started_monotonic,args.deadline_monotonic
    _dipp_need(type(start) in (int,float) and type(deadline) in (int,float)
               and math.isfinite(start) and math.isfinite(deadline)
               and deadline-start == 540 and 0 <= time.monotonic()-start < 540,
               'externally supplied workflow clock invalid')
    audit = root/'audit'; out = root/_dipp_rel(s['output'])
    _dipp_need(audit.is_dir() and not out.exists(),'fresh dedicated output required')
    for actual,wanted in ((args.source_manifest,audit/'source_sha256.json'),
                          (args.approval,audit/'authorization.json'),(args.policy,audit/'official_policy.json')):
        _dipp_need(_dipp_plain(actual) == wanted,'canonical external control required')
    sources = _dipp_sources(root,args.source_manifest,args.source_sha256,s)
    approval = _dipp_read(args.approval,args.approval_sha256)
    expected = dict(approved=True,mode='density_if_partition_probe',max_jobs=1,resource='cpu_4',
        slots=4,hosts=1,h_rt_s=600,workflow_timeout_s=540,points_upper=.002,core_h_upper='2/3',
        build_attempts_max=1,native_solver_runs_max=5,native_advanced_steps_max=128,
        component_rhs_budget_evaluations_max=12,nondefault_advanced_steps_max=0,
        retry=False,resume=False,resource_increase=False,source_commit=args.commit,
        source_manifest_sha256=args.source_sha256)
    _dipp_need(re.fullmatch('[0-9a-f]{40}',args.commit) is not None and set(approval) == set(expected)
               and all(type(approval[k]) is type(v) and approval[k] == v for k,v in expected.items()),
               'explicit authorization differs')
    policy = _dipp_read(args.policy,args.policy_sha256)
    _dipp_need(all(policy.get(k) is True for k in ('pass_','single_actor','serialized_scheduler'))
               and policy['source_manifest_sha256'] == args.source_sha256,
               'serialized policy binding differs')
    _dipp_need(all(type(policy.get(k)) is type(expected[k]) and policy[k] == expected[k]
                  for k in ('resource','slots','hosts','h_rt_s','core_h_upper','points_upper')),
               'policy resource differs')
    _dipp_need(type(policy['checked_unix']) in (int,float)
               and 0 <= time.time()-policy['checked_unix'] < 86400,'policy check expired')
    controls = {str(_dipp_plain(p)):pin for p,pin in
                ((args.source_manifest,args.source_sha256),(args.approval,args.approval_sha256),
                 (args.policy,args.policy_sha256))}
    _dipp_need(deadline-time.monotonic() > 500,'500s admission required before build preparation')
    _dipp_inventory(root,resource)
    _dipp_write(audit/'job_started.json',dict(job_id=int(os.environ['JOB_ID']),source_commit=args.commit,
        source_manifest_sha256=args.source_sha256,approval_sha256=args.approval_sha256,
        policy_sha256=args.policy_sha256,started_monotonic=start,deadline_monotonic=deadline,
        native_programs_max=5,native_advanced_steps_max=128,nondefault_advanced_steps_max=0,
        component_rhs_budget_evaluations_max=12,build_attempts_max=1))
    out.mkdir(); snapshot = {}; generated = {}; generated_dependencies = {}; attempts = []; completed = []
    build_attempts = 0; status = 1; error = None; compatibility = None
    summary = dict(schema=s['result_schema'],pass_=False,fixtures=[],notes=[],
        source_commit=args.commit,source_manifest_sha256=args.source_sha256,
        scientific_verdict='not_assessed',production_adoption=False,nondefault_advanced_steps=0)
    work = root/'build_density_if_partition_probe'
    def checkpoint(phase, details):
        _dipp_write(audit/('phase_%02d_%s.json'%(len(completed)+1,phase)),details)
        completed.append(phase)
        _dipp_inventory(root,resource)
    def interrupted(signum,frame):
        raise SystemExit(128+signum)
    old_signals = {sig:signal.signal(sig,interrupted) for sig in (signal.SIGTERM,signal.SIGINT)}
    try:
        compiled,built,providers,snapshot = _dipp_authenticate(s)
        _dipp_write(audit/'origin_before.json',snapshot)
        _dipp_write(audit/'runtime_source_before.json',sources)
        _dipp_need(shutil.disk_usage(root).free >= resource['fresh_free_bytes'],'fresh1GiB required')
        _dipp_need(not work.exists(),'fresh buildtree required'); work.mkdir()
        donor = _dipp_plain(s['compiled_authority']['root'])
        for n,h in compiled.items():
            target = work/_dipp_rel(n); target.parent.mkdir(parents=True,exist_ok=True)
            _dipp_copy(donor/n,target)
        before = {n:(work/n).read_bytes() for n in s['selected_design']['source_transform_paths']}
        after = transform_sources(dict(before))
        _dipp_need(type(after) is dict and set(after) == set(before)
                   and all(type(after[n]) is bytes and after[n] != before[n] for n in before),
                   'exact2path transformation required')
        for n,payload in after.items():
            with (work/n).open('wb') as f:
                f.write(payload)
        generated = {n:_dipp_desc(work/n)['sha256'] for n in compiled}
        _dipp_need({n for n in compiled if compiled[n] != generated[n]} == set(before),
                   'generated source changes beyond2paths')
        _dipp_write(audit/'generated_source_before.json',compiled)
        _dipp_write(audit/'generated_source_after.json',generated)
        checkpoint('transform',dict(pass_=True,paths={n:dict(before=compiled[n],after=generated[n]) for n in before},
            original_source_files=332,generated_source_files=332,generator_sha256=_dipp_desc(Path(__file__))['sha256']))
        (work/'arch').mkdir(exist_ok=True)
        _dipp_copy(s['dependencies']['arch']['resolved_path'],work/'arch/tsubame.in')
        generated_dependencies['arch/tsubame.in'] = _dipp_normal(s['dependencies']['arch'])
        _dipp_need(_dipp_desc(work/'arch/tsubame.in') == generated_dependencies['arch/tsubame.in'],
                   'copied architecture differs')
        _dipp_write(audit/'generated_dependencies.json',generated_dependencies)
        for option in ('--version','--showme','--showme:command'):
            log = audit/('compiler_'+option.replace('-','').replace(':','_')+'.log')
            result = _dipp_run([s['compiler']['mpif90'],option],work,log,15,200,deadline,root,resource)
            original = next(x['stdout'] for x in built['compiler'] if x['argv'][-1] == option)
            _dipp_need(log.read_text() == original,'compiler/backend identity differs')
        variables = s['compiler']['make_argv'][2:]
        _dipp_need(s['compiler']['make_argv'][:2] == ['/usr/bin/make','-j1'],'fixed serial make required')
        shown = audit/'make_variables.log'
        _dipp_run(['/usr/bin/make','-s','--no-print-directory','-C','src',*variables,'print'],work,shown,15,200,deadline,root,resource)
        values = dict(line.split(' = ',1) for line in shown.read_text().splitlines() if ' = ' in line)
        oldvalues = dict(line.split(' = ',1) for line in built['effective_make_variables']['stdout'].splitlines() if ' = ' in line)
        _dipp_need(values == oldvalues and shlex.split(values['F90FLAGS']) == s['compiler']['flags'],
                   'effective flags/objects/link variables differ')
        _dipp_need(deadline-time.monotonic() > 500,'500s admission required immediately before build')
        build_attempts += 1
        _dipp_write(audit/'build_attempt.json',dict(ordinal=1,retry=False,generated_source_files=332))
        result = _dipp_run(s['compiler']['make_argv'],work,audit/'build.log',120,80,deadline,root,resource)
        binary = work/'calliope'; binary_desc = _dipp_desc(binary)
        _dipp_need(os.access(binary,os.X_OK),'new binary not executable')
        checkpoint('build',dict(pass_=True,result=result,binary=dict(path=str(binary),**binary_desc),
            compile_flags=s['compiler']['flags'],serial=True,build_attempts=1))
        run = _dipp_prepare_run(out,'compatibility',providers['compatibility'],None,s)
        _dipp_need(deadline-time.monotonic() > 60+80,'insufficient compatibility admission')
        attempts.append(dict(name='compatibility',mode=None,advanced_steps_max=128))
        _dipp_write(run/'attempt.json',attempts[-1])
        result = _dipp_run(_dipp_native(binary),run,run/'calliope.out.std',60,80,deadline,root,resource)
        text = (run/'calliope.out.std').read_text(errors='replace')
        _dipp_need(re.findall(r'^\s*# of steps advanced\s+(\d+)\s*$',text,re.M) == ['128'],
                   'compatibility native steps differ')
        observed = {}
        for leaf,d in s['compatibility']['descriptors'].items():
            observed[leaf] = _dipp_desc(run/_dipp_rel(leaf))
        compatibility = dict(pass_=all(observed[n] == _dipp_normal(d) for n,d in s['compatibility']['descriptors'].items()),
            observed=observed,original_manifest_sha256=s['compatibility']['manifest_sha256'],
            original_raw_outputs_reread=False,native_advanced_steps=128)
        _dipp_write(run/'compatibility.json',compatibility)
        _dipp_need(compatibility['pass_'],'default compatibility unresolved; probes not attempted')
        checkpoint('compatibility',compatibility)
        for enum,fixture in enumerate(s['selected_design']['fixtures'],1):
            name = fixture['name']; reserve = 200 if enum == 4 else 80
            run = _dipp_prepare_run(out,name,providers[name],enum,s)
            _dipp_need(deadline-time.monotonic() > 30+reserve,'insufficient zero-advance probe admission')
            attempts.append(dict(name=name,mode=enum,advanced_steps_max=0))
            _dipp_write(run/'attempt.json',attempts[-1])
            _dipp_need(_dipp_desc(binary) == binary_desc,'new binary changed')
            result = _dipp_run(_dipp_native(binary),run,run/'calliope.out.std',30,reserve,deadline,root,resource)
            proof = _dipp_parse_probe(run/'partition_probe.txt',enum,fixture)
            _dipp_write(run/'postcheck.json',proof); summary['fixtures'].append(proof)
            _dipp_need(proof['pass_'] is True,'component proof failed')
            checkpoint('probe_'+name,proof)
        _dipp_need(_dipp_desc(binary) == binary_desc,'new binary changed after probes')
        _dipp_need(all(_dipp_desc(work/n)['sha256'] == h for n,h in generated.items()),
                   'generated sources changed during build/probes')
        summary.update(pass_=True,compatibility=compatibility,native_programs=5,native_advanced_steps=128,
                       component_rhs_budget_evaluations=12,build_attempts=1)
        status = 0
    except (Exception,SystemExit,KeyboardInterrupt) as exc:
        error = dict(type=type(exc).__name__,message=str(exc)[:240]); summary['notes'].append(error)
    finally:
        for sig,handler in old_signals.items():
            signal.signal(sig,handler)
    origin_after = _dipp_snapshot_ok(snapshot) if snapshot else dict(pass_=False,reason='authentication not completed')
    # Check all runtime hashes independently, including missing files.
    changed = []
    for n,h in sources.items():
        try:
            same = _dipp_desc(root/n)['sha256'] == h
        except (OSError,ValueError):
            same = False
        if not same:
            changed.append(n)
    generated_changed = []
    for n,h in generated.items():
        try:
            same = _dipp_desc(work/n)['sha256'] == h
        except (OSError,ValueError):
            same = False
        if not same:
            generated_changed.append(n)
    controls_changed = []
    for p,pin in controls.items():
        try:
            same = _dipp_desc(p)['sha256'] == pin
        except (OSError,ValueError):
            same = False
        if not same:
            controls_changed.append(p)
    generated_dependency_changed = []
    for n,d in generated_dependencies.items():
        try:
            same = _dipp_desc(work/n) == d
        except (OSError,ValueError):
            same = False
        if not same:
            generated_dependency_changed.append(n)
    try:
        inventory = _dipp_inventory(root,resource)
    except (OSError,ValueError) as exc:
        inventory = dict(pass_=False,error=str(exc)[:180]); status = 1
    _dipp_write(audit/'origin_after.json',origin_after)
    # This is the decision sample immediately before final publication, not a
    # bound on filesystem latency. Leave a conservative second for two records;
    # the scheduler600s cap is separate from this540s admission/decision clock.
    decision_time = time.monotonic()
    within = decision_time < deadline-1.
    status = status if origin_after['pass_'] and not changed and not generated_changed and not generated_dependency_changed and not controls_changed and within else 1
    summary.update(pass_=status == 0,native_attempts=attempts,completed_phases=completed,
        build_attempts=build_attempts,compatibility=compatibility,runtime_sources_unchanged=not changed,
        generated_sources_unchanged=not generated_changed,origin_selected_leaves_unchanged=origin_after['pass_'],
        external_controls_unchanged=not controls_changed,generated_dependencies_unchanged=not generated_dependency_changed,
        within_workflow_deadline=within,workflow_decision_elapsed_s=decision_time-start)
    terminal = dict(status=status,error=error,source_commit=args.commit,source_manifest_sha256=args.source_sha256,
        runtime_sources_unchanged=not changed,changed_runtime_sources=changed,
        generated_sources_unchanged=not generated_changed,changed_generated_sources=generated_changed,
        generated_dependencies_unchanged=not generated_dependency_changed,
        changed_generated_dependencies=generated_dependency_changed,
        external_controls_unchanged=not controls_changed,changed_external_controls=controls_changed,
        origin_selected_leaves_unchanged=origin_after['pass_'],native_solver_runs=len(attempts),
        native_programs=len(attempts),native_attempted_cases=[x['name'] for x in attempts],
        native_advanced_steps_max=sum(x['advanced_steps_max'] for x in attempts),
        nondefault_advanced_steps=0,build_attempts=build_attempts,component_probes_completed=len(summary['fixtures']),
        workflow_elapsed_s=decision_time-start,within_workflow_deadline=within,inventory=inventory,
        final_publication_margin_s=1.,deadline_scope='Decision sample before final two JSON writes; not a filesystem write-latency bound',
        retry=False,resume=False,resource_increase=False,qsub_calls=0,scientific_verdict='not_assessed',production_adoption=False)
    _dipp_write(out/'summary_density_if_partition_probe.json',summary)
    _dipp_write(audit/'workflow_exit.json',terminal)
    return terminal


import argparse

def main(argv=None):
    parser=argparse.ArgumentParser(description='One isolated IF partition component pilot; no submission or retry.')
    sub=parser.add_subparsers(dest='command',required=True)
    w=sub.add_parser('workflow')
    for name in ('source-manifest','approval','policy'):
        w.add_argument('--'+name,type=Path,required=True)
    for name in ('source-sha256','approval-sha256','policy-sha256','commit'):
        w.add_argument('--'+name,required=True)
    for name in ('started-monotonic','deadline-monotonic'):
        w.add_argument('--'+name,type=float,required=True)
    args=parser.parse_args(argv)
    result=workflow(args)
    print(json.dumps({k:result[k] for k in ('status','native_programs','build_attempts','nondefault_advanced_steps','scientific_verdict')}))
    return result['status']

if __name__=='__main__':raise SystemExit(main())
