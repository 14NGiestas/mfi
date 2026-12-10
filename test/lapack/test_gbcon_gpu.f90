  program test_gbcon_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sgbcon, dgbcon, cgbcon, zgbcon
  implicit none
block
    integer :: t_n, t_i, t_stat
    real :: t_t1, t_t2, t_sum, t_sum2, t_tmin, t_tmax, t_sig
    real, allocatable :: t_dt(:)
    character(16) :: t_mu, t_ms, t_mn, t_mx
    character(32) :: t_env
    call get_environment_variable('MFI_TEST_SAMPLES', value=t_env, status=t_stat)
    if (t_stat == 0 .and. len_trim(t_env) > 0) then
        read(t_env, '(I10)', iostat=t_stat) t_n
    else
        t_n = 3
    end if
    if (t_n < 1) t_n = 1
    allocate(t_dt(t_n))
    t_tmin = huge(1.0)
    t_tmax = -huge(1.0)
    t_sum  = 0.0
    t_sum2 = 0.0
    do t_i = 1, t_n
        call cpu_time(t_t1)
 call test_sgbcon_gpu 
        call cpu_time(t_t2)
        t_dt(t_i) = t_t2 - t_t1
        t_tmin = min(t_tmin, t_dt(t_i))
        t_tmax = max(t_tmax, t_dt(t_i))
        t_sum  = t_sum  + t_dt(t_i)
        t_sum2 = t_sum2 + t_dt(t_i)**2
    end do
    deallocate(t_dt)
    t_sig = sqrt(max(t_sum2/t_n - (t_sum/t_n)**2, 0.0))
    call fmt_time(t_sum/t_n, t_mu)
    call fmt_time(t_sig, t_ms)
    call fmt_time(t_tmin, t_mn)
    call fmt_time(t_tmax, t_mx)
    print '(A,"  μ=",A16," σ=",A16," min=",A16," max=",A16,"  (",I0," runs)")', &
        "testing [31ms[0m mfi_gbcon ([32mGPU[0m) against [31msgbcon[0m", t_mu, t_ms, t_mn, t_mx, t_n
end block
block
    integer :: t_n, t_i, t_stat
    real :: t_t1, t_t2, t_sum, t_sum2, t_tmin, t_tmax, t_sig
    real, allocatable :: t_dt(:)
    character(16) :: t_mu, t_ms, t_mn, t_mx
    character(32) :: t_env
    call get_environment_variable('MFI_TEST_SAMPLES', value=t_env, status=t_stat)
    if (t_stat == 0 .and. len_trim(t_env) > 0) then
        read(t_env, '(I10)', iostat=t_stat) t_n
    else
        t_n = 3
    end if
    if (t_n < 1) t_n = 1
    allocate(t_dt(t_n))
    t_tmin = huge(1.0)
    t_tmax = -huge(1.0)
    t_sum  = 0.0
    t_sum2 = 0.0
    do t_i = 1, t_n
        call cpu_time(t_t1)
 call test_dgbcon_gpu 
        call cpu_time(t_t2)
        t_dt(t_i) = t_t2 - t_t1
        t_tmin = min(t_tmin, t_dt(t_i))
        t_tmax = max(t_tmax, t_dt(t_i))
        t_sum  = t_sum  + t_dt(t_i)
        t_sum2 = t_sum2 + t_dt(t_i)**2
    end do
    deallocate(t_dt)
    t_sig = sqrt(max(t_sum2/t_n - (t_sum/t_n)**2, 0.0))
    call fmt_time(t_sum/t_n, t_mu)
    call fmt_time(t_sig, t_ms)
    call fmt_time(t_tmin, t_mn)
    call fmt_time(t_tmax, t_mx)
    print '(A,"  μ=",A16," σ=",A16," min=",A16," max=",A16,"  (",I0," runs)")', &
        "testing [32md[0m mfi_gbcon ([32mGPU[0m) against [32mdgbcon[0m", t_mu, t_ms, t_mn, t_mx, t_n
end block
block
    integer :: t_n, t_i, t_stat
    real :: t_t1, t_t2, t_sum, t_sum2, t_tmin, t_tmax, t_sig
    real, allocatable :: t_dt(:)
    character(16) :: t_mu, t_ms, t_mn, t_mx
    character(32) :: t_env
    call get_environment_variable('MFI_TEST_SAMPLES', value=t_env, status=t_stat)
    if (t_stat == 0 .and. len_trim(t_env) > 0) then
        read(t_env, '(I10)', iostat=t_stat) t_n
    else
        t_n = 3
    end if
    if (t_n < 1) t_n = 1
    allocate(t_dt(t_n))
    t_tmin = huge(1.0)
    t_tmax = -huge(1.0)
    t_sum  = 0.0
    t_sum2 = 0.0
    do t_i = 1, t_n
        call cpu_time(t_t1)
 call test_cgbcon_gpu 
        call cpu_time(t_t2)
        t_dt(t_i) = t_t2 - t_t1
        t_tmin = min(t_tmin, t_dt(t_i))
        t_tmax = max(t_tmax, t_dt(t_i))
        t_sum  = t_sum  + t_dt(t_i)
        t_sum2 = t_sum2 + t_dt(t_i)**2
    end do
    deallocate(t_dt)
    t_sig = sqrt(max(t_sum2/t_n - (t_sum/t_n)**2, 0.0))
    call fmt_time(t_sum/t_n, t_mu)
    call fmt_time(t_sig, t_ms)
    call fmt_time(t_tmin, t_mn)
    call fmt_time(t_tmax, t_mx)
    print '(A,"  μ=",A16," σ=",A16," min=",A16," max=",A16,"  (",I0," runs)")', &
        "testing [34mc[0m mfi_gbcon ([32mGPU[0m) against [34mcgbcon[0m", t_mu, t_ms, t_mn, t_mx, t_n
end block
block
    integer :: t_n, t_i, t_stat
    real :: t_t1, t_t2, t_sum, t_sum2, t_tmin, t_tmax, t_sig
    real, allocatable :: t_dt(:)
    character(16) :: t_mu, t_ms, t_mn, t_mx
    character(32) :: t_env
    call get_environment_variable('MFI_TEST_SAMPLES', value=t_env, status=t_stat)
    if (t_stat == 0 .and. len_trim(t_env) > 0) then
        read(t_env, '(I10)', iostat=t_stat) t_n
    else
        t_n = 3
    end if
    if (t_n < 1) t_n = 1
    allocate(t_dt(t_n))
    t_tmin = huge(1.0)
    t_tmax = -huge(1.0)
    t_sum  = 0.0
    t_sum2 = 0.0
    do t_i = 1, t_n
        call cpu_time(t_t1)
 call test_zgbcon_gpu 
        call cpu_time(t_t2)
        t_dt(t_i) = t_t2 - t_t1
        t_tmin = min(t_tmin, t_dt(t_i))
        t_tmax = max(t_tmax, t_dt(t_i))
        t_sum  = t_sum  + t_dt(t_i)
        t_sum2 = t_sum2 + t_dt(t_i)**2
    end do
    deallocate(t_dt)
    t_sig = sqrt(max(t_sum2/t_n - (t_sum/t_n)**2, 0.0))
    call fmt_time(t_sum/t_n, t_mu)
    call fmt_time(t_sig, t_ms)
    call fmt_time(t_tmin, t_mn)
    call fmt_time(t_tmax, t_mx)
    print '(A,"  μ=",A16," σ=",A16," min=",A16," max=",A16,"  (",I0," runs)")', &
        "testing [33mz[0m mfi_gbcon ([32mGPU[0m) against [33mzgbcon[0m", t_mu, t_ms, t_mn, t_mx, t_n
end block
  contains

  subroutine fmt_time(t, out)
      real, intent(in) :: t
      character(*), intent(out) :: out
      if (t < 1.0e-3) then
          write(out, '(F12.3,"µs")') t * 1.0e6
      else if (t < 1.0) then
          write(out, '(F12.3,"ms")') t * 1.0e3
      else
          write(out, '(F12.3,"s ")') t
      end if
  end subroutine fmt_time
subroutine test_sgbcon_gpu
    use f77_lapack, only: sgbcon, f77_gbcon, sgbtrf
    use mfi_blas
    use mfi_lapack, only: mfi_gbcon, mfi_sgbcon

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 5, KL = 1, KU = 1, LDAB = 2*KL+KU+1
    real(REAL32) :: F(N,N), AB(LDAB,N), AB_f(LDAB,N)
    real(REAL32) :: work(3*N)
    integer :: iwork(N)
    integer :: IPIV(N), info, info_rf, info_mfi, i, j
    real(REAL32) :: anorm, anorm1, rcond_rf, rcond_mfi, rcond1_rf

    call mfi_force_gpu()

    ! Full symmetric positive definite matrix with dominant diagonal
    F = 0.0_wp
    do i = 1, N
        F(i,i) = 100.0_wp
        if (i < N) then
            F(i,i+1) = real(i, wp)
            F(i+1,i) = -real(i, wp)**2
        end if
    end do
    anorm1 = maxval(sum(abs(F), dim=1))
    anorm = anorm1

    ! Band storage of F
    AB = 0.0_wp
    do j = 1, N
        do i = max(1,j-KU), min(N,j+KL)
            AB(KL+KU+1+i-j, j) = F(i,j)
        end do
    end do

    ! Factorize
    AB_f = AB
    call sgbtrf(N, N, KL, KU, AB_f, LDAB, IPIV, info)
    call assert(info == 0, "f77 sgbtrf failed")

    ! Test f77 interface
    call sgbcon('1', N, KL, KU, AB_f, LDAB, IPIV, anorm, rcond_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 sgbcon failed")
    call assert(rcond_rf > 0.0_wp .and. rcond_rf <= 1.0_wp, "unexpected rcond from f77 sgbcon")
    rcond1_rf = rcond_rf

    ! Test mfi interface
    call mfi_sgbcon(AB_f, IPIV, anorm, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_sgbcon")

    ! Generic entry point with the infinity norm
    anorm = maxval(sum(abs(F), dim=2))
    call f77_gbcon('I', N, KL, KU, AB_f, LDAB, IPIV, anorm, rcond_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 sgbcon failed for infinity norm")
    call assert(abs(anorm - anorm1) > 0.0_wp .and. abs(rcond_rf - rcond1_rf) > 0.0_wp, &
        "the infinity-norm case is indistinguishable from the 1-norm case")
    call mfi_gbcon(AB_f, IPIV, anorm, rcond_mfi, norm='I', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "infinity-norm results differ for mfi_gbcon")

    ! n=0 and error paths
    block
        real(REAL32) :: AB0(0,0), AB_bad(0,2), AB2(6,N), AB2_rf(6,N)
        integer :: IP0(0), IP1(1), IP2(2), IP_bad(1), info0
        real(REAL32) :: rc2, rc2_rf
        IP0 = 0
        IP1 = 0
        IP2 = 0
        IP_bad = 0
        call mfi_sgbcon(AB0, IP0, 0.0_wp, rcond_mfi, info=info0)
        call assert(info0 == 0 .and. abs(rcond_mfi - 1.0_wp) < epsilon(1.0_wp), &
            "n=0 should succeed for mfi_sgbcon")
        call mfi_sgbcon(AB_bad, IP2, 0.0_wp, rcond_mfi, info=info0)
        call assert(info0 == -1001, "empty band not rejected by mfi_sgbcon")
        call mfi_sgbcon(AB_f, IPIV, anorm, rcond_mfi, norm='X', info=info0)
        call assert(info0 == -1001, "invalid norm not rejected by mfi_sgbcon")
        call mfi_sgbcon(AB_f, IPIV, anorm, rcond_mfi, kl=-1, info=info0)
        call assert(info0 == -1001, "negative kl not rejected by mfi_sgbcon")
        call mfi_sgbcon(AB_f, IPIV, anorm, rcond_mfi, kl=2, info=info0)
        call assert(info0 == -1001, "oversized kl not rejected by mfi_sgbcon")
        call mfi_sgbcon(AB_f, IP_bad, anorm, rcond_mfi, info=info0)
        call assert(info0 == -1001, "short ipiv not rejected by mfi_sgbcon")

        ! kl=2, ku=1 explicit
        AB2 = 0.0_wp
        do j = 1, N
            do i = max(1,j-1), min(N,j+2)
                AB2(2+1+1+i-j, j) = F(i,j)   ! kl=2, ku=1 -> ldab=6
            end do
        end do
        AB2_rf = AB2
        call sgbtrf(N, N, 2, 1, AB2_rf, 6, IPIV, info)
        call assert(info == 0, "f77 sgbtrf failed (kl=2)")
        call sgbcon('1', N, 2, 1, AB2_rf, 6, IPIV, anorm1, rc2_rf, work, iwork, info)
        call mfi_sgbcon(AB2_rf, IPIV, anorm1, rc2, kl=2, ku=1, info=info0)
        call assert(info0 == info .and. abs(rc2 - rc2_rf) < sqrt(epsilon(1.0_wp)), &
            "kl=2 results differ for mfi_sgbcon")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dgbcon_gpu
    use f77_lapack, only: dgbcon, f77_gbcon, dgbtrf
    use mfi_blas
    use mfi_lapack, only: mfi_gbcon, mfi_dgbcon

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 5, KL = 1, KU = 1, LDAB = 2*KL+KU+1
    real(REAL64) :: F(N,N), AB(LDAB,N), AB_f(LDAB,N)
    real(REAL64) :: work(3*N)
    integer :: iwork(N)
    integer :: IPIV(N), info, info_rf, info_mfi, i, j
    real(REAL64) :: anorm, anorm1, rcond_rf, rcond_mfi, rcond1_rf

    call mfi_force_gpu()

    ! Full symmetric positive definite matrix with dominant diagonal
    F = 0.0_wp
    do i = 1, N
        F(i,i) = 100.0_wp
        if (i < N) then
            F(i,i+1) = real(i, wp)
            F(i+1,i) = -real(i, wp)**2
        end if
    end do
    anorm1 = maxval(sum(abs(F), dim=1))
    anorm = anorm1

    ! Band storage of F
    AB = 0.0_wp
    do j = 1, N
        do i = max(1,j-KU), min(N,j+KL)
            AB(KL+KU+1+i-j, j) = F(i,j)
        end do
    end do

    ! Factorize
    AB_f = AB
    call dgbtrf(N, N, KL, KU, AB_f, LDAB, IPIV, info)
    call assert(info == 0, "f77 dgbtrf failed")

    ! Test f77 interface
    call dgbcon('1', N, KL, KU, AB_f, LDAB, IPIV, anorm, rcond_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 dgbcon failed")
    call assert(rcond_rf > 0.0_wp .and. rcond_rf <= 1.0_wp, "unexpected rcond from f77 dgbcon")
    rcond1_rf = rcond_rf

    ! Test mfi interface
    call mfi_dgbcon(AB_f, IPIV, anorm, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_dgbcon")

    ! Generic entry point with the infinity norm
    anorm = maxval(sum(abs(F), dim=2))
    call f77_gbcon('I', N, KL, KU, AB_f, LDAB, IPIV, anorm, rcond_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 dgbcon failed for infinity norm")
    call assert(abs(anorm - anorm1) > 0.0_wp .and. abs(rcond_rf - rcond1_rf) > 0.0_wp, &
        "the infinity-norm case is indistinguishable from the 1-norm case")
    call mfi_gbcon(AB_f, IPIV, anorm, rcond_mfi, norm='I', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "infinity-norm results differ for mfi_gbcon")

    ! n=0 and error paths
    block
        real(REAL64) :: AB0(0,0), AB_bad(0,2), AB2(6,N), AB2_rf(6,N)
        integer :: IP0(0), IP1(1), IP2(2), IP_bad(1), info0
        real(REAL64) :: rc2, rc2_rf
        IP0 = 0
        IP1 = 0
        IP2 = 0
        IP_bad = 0
        call mfi_dgbcon(AB0, IP0, 0.0_wp, rcond_mfi, info=info0)
        call assert(info0 == 0 .and. abs(rcond_mfi - 1.0_wp) < epsilon(1.0_wp), &
            "n=0 should succeed for mfi_dgbcon")
        call mfi_dgbcon(AB_bad, IP2, 0.0_wp, rcond_mfi, info=info0)
        call assert(info0 == -1001, "empty band not rejected by mfi_dgbcon")
        call mfi_dgbcon(AB_f, IPIV, anorm, rcond_mfi, norm='X', info=info0)
        call assert(info0 == -1001, "invalid norm not rejected by mfi_dgbcon")
        call mfi_dgbcon(AB_f, IPIV, anorm, rcond_mfi, kl=-1, info=info0)
        call assert(info0 == -1001, "negative kl not rejected by mfi_dgbcon")
        call mfi_dgbcon(AB_f, IPIV, anorm, rcond_mfi, kl=2, info=info0)
        call assert(info0 == -1001, "oversized kl not rejected by mfi_dgbcon")
        call mfi_dgbcon(AB_f, IP_bad, anorm, rcond_mfi, info=info0)
        call assert(info0 == -1001, "short ipiv not rejected by mfi_dgbcon")

        ! kl=2, ku=1 explicit
        AB2 = 0.0_wp
        do j = 1, N
            do i = max(1,j-1), min(N,j+2)
                AB2(2+1+1+i-j, j) = F(i,j)   ! kl=2, ku=1 -> ldab=6
            end do
        end do
        AB2_rf = AB2
        call dgbtrf(N, N, 2, 1, AB2_rf, 6, IPIV, info)
        call assert(info == 0, "f77 dgbtrf failed (kl=2)")
        call dgbcon('1', N, 2, 1, AB2_rf, 6, IPIV, anorm1, rc2_rf, work, iwork, info)
        call mfi_dgbcon(AB2_rf, IPIV, anorm1, rc2, kl=2, ku=1, info=info0)
        call assert(info0 == info .and. abs(rc2 - rc2_rf) < sqrt(epsilon(1.0_wp)), &
            "kl=2 results differ for mfi_dgbcon")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_cgbcon_gpu
    use f77_lapack, only: cgbcon, f77_gbcon, cgbtrf
    use mfi_blas
    use mfi_lapack, only: mfi_gbcon, mfi_cgbcon

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 5, KL = 1, KU = 1, LDAB = 2*KL+KU+1
    complex(REAL32) :: F(N,N), AB(LDAB,N), AB_f(LDAB,N)
    complex(REAL32) :: work(2*N)
    real(REAL32) :: rwork(N)
    integer :: IPIV(N), info, info_rf, info_mfi, i, j
    real(REAL32) :: anorm, anorm1, rcond_rf, rcond_mfi, rcond1_rf

    call mfi_force_gpu()

    ! Full symmetric positive definite matrix with dominant diagonal
    F = 0.0_wp
    do i = 1, N
        F(i,i) = 100.0_wp
        if (i < N) then
            F(i,i+1) = cmplx(real(i, wp), 0.5_wp, wp)
            F(i+1,i) = cmplx(-real(i, wp)**2, -0.5_wp, wp)
        end if
    end do
    anorm1 = maxval(sum(abs(F), dim=1))
    anorm = anorm1

    ! Band storage of F
    AB = 0.0_wp
    do j = 1, N
        do i = max(1,j-KU), min(N,j+KL)
            AB(KL+KU+1+i-j, j) = F(i,j)
        end do
    end do

    ! Factorize
    AB_f = AB
    call cgbtrf(N, N, KL, KU, AB_f, LDAB, IPIV, info)
    call assert(info == 0, "f77 cgbtrf failed")

    ! Test f77 interface
    call cgbcon('1', N, KL, KU, AB_f, LDAB, IPIV, anorm, rcond_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 cgbcon failed")
    call assert(rcond_rf > 0.0_wp .and. rcond_rf <= 1.0_wp, "unexpected rcond from f77 cgbcon")
    rcond1_rf = rcond_rf

    ! Test mfi interface
    call mfi_cgbcon(AB_f, IPIV, anorm, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_cgbcon")

    ! Generic entry point with the infinity norm
    anorm = maxval(sum(abs(F), dim=2))
    call f77_gbcon('I', N, KL, KU, AB_f, LDAB, IPIV, anorm, rcond_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 cgbcon failed for infinity norm")
    call assert(abs(anorm - anorm1) > 0.0_wp .and. abs(rcond_rf - rcond1_rf) > 0.0_wp, &
        "the infinity-norm case is indistinguishable from the 1-norm case")
    call mfi_gbcon(AB_f, IPIV, anorm, rcond_mfi, norm='I', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "infinity-norm results differ for mfi_gbcon")

    ! n=0 and error paths
    block
        complex(REAL32) :: AB0(0,0), AB_bad(0,2), AB2(6,N), AB2_rf(6,N)
        integer :: IP0(0), IP1(1), IP2(2), IP_bad(1), info0
        real(REAL32) :: rc2, rc2_rf
        IP0 = 0
        IP1 = 0
        IP2 = 0
        IP_bad = 0
        call mfi_cgbcon(AB0, IP0, 0.0_wp, rcond_mfi, info=info0)
        call assert(info0 == 0 .and. abs(rcond_mfi - 1.0_wp) < epsilon(1.0_wp), &
            "n=0 should succeed for mfi_cgbcon")
        call mfi_cgbcon(AB_bad, IP2, 0.0_wp, rcond_mfi, info=info0)
        call assert(info0 == -1001, "empty band not rejected by mfi_cgbcon")
        call mfi_cgbcon(AB_f, IPIV, anorm, rcond_mfi, norm='X', info=info0)
        call assert(info0 == -1001, "invalid norm not rejected by mfi_cgbcon")
        call mfi_cgbcon(AB_f, IPIV, anorm, rcond_mfi, kl=-1, info=info0)
        call assert(info0 == -1001, "negative kl not rejected by mfi_cgbcon")
        call mfi_cgbcon(AB_f, IPIV, anorm, rcond_mfi, kl=2, info=info0)
        call assert(info0 == -1001, "oversized kl not rejected by mfi_cgbcon")
        call mfi_cgbcon(AB_f, IP_bad, anorm, rcond_mfi, info=info0)
        call assert(info0 == -1001, "short ipiv not rejected by mfi_cgbcon")

        ! kl=2, ku=1 explicit
        AB2 = 0.0_wp
        do j = 1, N
            do i = max(1,j-1), min(N,j+2)
                AB2(2+1+1+i-j, j) = F(i,j)   ! kl=2, ku=1 -> ldab=6
            end do
        end do
        AB2_rf = AB2
        call cgbtrf(N, N, 2, 1, AB2_rf, 6, IPIV, info)
        call assert(info == 0, "f77 cgbtrf failed (kl=2)")
        call cgbcon('1', N, 2, 1, AB2_rf, 6, IPIV, anorm1, rc2_rf, work, rwork, info)
        call mfi_cgbcon(AB2_rf, IPIV, anorm1, rc2, kl=2, ku=1, info=info0)
        call assert(info0 == info .and. abs(rc2 - rc2_rf) < sqrt(epsilon(1.0_wp)), &
            "kl=2 results differ for mfi_cgbcon")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zgbcon_gpu
    use f77_lapack, only: zgbcon, f77_gbcon, zgbtrf
    use mfi_blas
    use mfi_lapack, only: mfi_gbcon, mfi_zgbcon

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 5, KL = 1, KU = 1, LDAB = 2*KL+KU+1
    complex(REAL64) :: F(N,N), AB(LDAB,N), AB_f(LDAB,N)
    complex(REAL64) :: work(2*N)
    real(REAL64) :: rwork(N)
    integer :: IPIV(N), info, info_rf, info_mfi, i, j
    real(REAL64) :: anorm, anorm1, rcond_rf, rcond_mfi, rcond1_rf

    call mfi_force_gpu()

    ! Full symmetric positive definite matrix with dominant diagonal
    F = 0.0_wp
    do i = 1, N
        F(i,i) = 100.0_wp
        if (i < N) then
            F(i,i+1) = cmplx(real(i, wp), 0.5_wp, wp)
            F(i+1,i) = cmplx(-real(i, wp)**2, -0.5_wp, wp)
        end if
    end do
    anorm1 = maxval(sum(abs(F), dim=1))
    anorm = anorm1

    ! Band storage of F
    AB = 0.0_wp
    do j = 1, N
        do i = max(1,j-KU), min(N,j+KL)
            AB(KL+KU+1+i-j, j) = F(i,j)
        end do
    end do

    ! Factorize
    AB_f = AB
    call zgbtrf(N, N, KL, KU, AB_f, LDAB, IPIV, info)
    call assert(info == 0, "f77 zgbtrf failed")

    ! Test f77 interface
    call zgbcon('1', N, KL, KU, AB_f, LDAB, IPIV, anorm, rcond_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 zgbcon failed")
    call assert(rcond_rf > 0.0_wp .and. rcond_rf <= 1.0_wp, "unexpected rcond from f77 zgbcon")
    rcond1_rf = rcond_rf

    ! Test mfi interface
    call mfi_zgbcon(AB_f, IPIV, anorm, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_zgbcon")

    ! Generic entry point with the infinity norm
    anorm = maxval(sum(abs(F), dim=2))
    call f77_gbcon('I', N, KL, KU, AB_f, LDAB, IPIV, anorm, rcond_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 zgbcon failed for infinity norm")
    call assert(abs(anorm - anorm1) > 0.0_wp .and. abs(rcond_rf - rcond1_rf) > 0.0_wp, &
        "the infinity-norm case is indistinguishable from the 1-norm case")
    call mfi_gbcon(AB_f, IPIV, anorm, rcond_mfi, norm='I', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "infinity-norm results differ for mfi_gbcon")

    ! n=0 and error paths
    block
        complex(REAL64) :: AB0(0,0), AB_bad(0,2), AB2(6,N), AB2_rf(6,N)
        integer :: IP0(0), IP1(1), IP2(2), IP_bad(1), info0
        real(REAL64) :: rc2, rc2_rf
        IP0 = 0
        IP1 = 0
        IP2 = 0
        IP_bad = 0
        call mfi_zgbcon(AB0, IP0, 0.0_wp, rcond_mfi, info=info0)
        call assert(info0 == 0 .and. abs(rcond_mfi - 1.0_wp) < epsilon(1.0_wp), &
            "n=0 should succeed for mfi_zgbcon")
        call mfi_zgbcon(AB_bad, IP2, 0.0_wp, rcond_mfi, info=info0)
        call assert(info0 == -1001, "empty band not rejected by mfi_zgbcon")
        call mfi_zgbcon(AB_f, IPIV, anorm, rcond_mfi, norm='X', info=info0)
        call assert(info0 == -1001, "invalid norm not rejected by mfi_zgbcon")
        call mfi_zgbcon(AB_f, IPIV, anorm, rcond_mfi, kl=-1, info=info0)
        call assert(info0 == -1001, "negative kl not rejected by mfi_zgbcon")
        call mfi_zgbcon(AB_f, IPIV, anorm, rcond_mfi, kl=2, info=info0)
        call assert(info0 == -1001, "oversized kl not rejected by mfi_zgbcon")
        call mfi_zgbcon(AB_f, IP_bad, anorm, rcond_mfi, info=info0)
        call assert(info0 == -1001, "short ipiv not rejected by mfi_zgbcon")

        ! kl=2, ku=1 explicit
        AB2 = 0.0_wp
        do j = 1, N
            do i = max(1,j-1), min(N,j+2)
                AB2(2+1+1+i-j, j) = F(i,j)   ! kl=2, ku=1 -> ldab=6
            end do
        end do
        AB2_rf = AB2
        call zgbtrf(N, N, 2, 1, AB2_rf, 6, IPIV, info)
        call assert(info == 0, "f77 zgbtrf failed (kl=2)")
        call zgbcon('1', N, 2, 1, AB2_rf, 6, IPIV, anorm1, rc2_rf, work, rwork, info)
        call mfi_zgbcon(AB2_rf, IPIV, anorm1, rc2, kl=2, ku=1, info=info0)
        call assert(info0 == info .and. abs(rc2 - rc2_rf) < sqrt(epsilon(1.0_wp)), &
            "kl=2 results differ for mfi_zgbcon")
    end block

    call mfi_force_cpu()
end subroutine

subroutine assert(test, msg, info)
    logical, intent(in) :: test
    character(*), intent(in) :: msg
    integer, intent(in), optional :: info
    character(1024) :: buffer

    if (.not. test) then
        if (present(info)) then
            write(buffer, *) 'Error ', info, ': ', msg
        else
            write(buffer, *) 'Error: ', msg
        end if
        error stop trim(buffer)
    end if
end subroutine

  end program


