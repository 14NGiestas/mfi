  program test_sptrs_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: ssptrs, dsptrs, csptrs, zsptrs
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
 call test_ssptrs_gpu 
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
        "testing [31ms[0m mfi_sptrs ([32mGPU[0m) against [31mssptrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dsptrs_gpu 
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
        "testing [32md[0m mfi_sptrs ([32mGPU[0m) against [32mdsptrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_csptrs_gpu 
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
        "testing [34mc[0m mfi_sptrs ([32mGPU[0m) against [34mcsptrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zsptrs_gpu 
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
        "testing [33mz[0m mfi_sptrs ([32mGPU[0m) against [33mzsptrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_ssptrs_gpu
    use f77_lapack, only: ssptrs, ssptrf
    use mfi_blas
    use mfi_lapack, only: mfi_sptrs, mfi_ssptrs, mfi_sptrf

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3, NP = N*(N+1)/2, NRHS = 2
    real(REAL32) :: AP(NP), AP_rf(NP)
    real(REAL32) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: IPIV(N), IPIV_rf(N), IPIV_mfi(N), i
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! Packed symmetric indefinite matrix [[2,1,0],[1,0,1],[0,1,2]]
    AP = 0.0_wp
    AP(1) = 2.0_wp; AP(2) = cmplx(1.0_wp, 0.5_wp, wp); AP(3) = 0.0_wp
    AP(4) = 0.0_wp; AP(5) = cmplx(1.0_wp, -0.5_wp, wp); AP(6) = 2.0_wp
    B = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                 cmplx(3.0_wp, 0.5_wp, wp), cmplx(-1.0_wp, 0.0_wp, wp), &
                 cmplx(0.5_wp, 1.0_wp, wp), cmplx(2.0_wp, -0.5_wp, wp)], [N,NRHS])

    ! Reference: f77 factorization then f77 solve
    AP_rf = AP
    call ssptrf('U', N, AP_rf, IPIV_rf, info)
    call assert(info == 0, "f77 ssptrf failed")
    call assert(any(IPIV_rf /= [(i, i=1,N)]), "reference did not pivot")
    B_rf = B
    call ssptrs('U', N, NRHS, AP_rf, IPIV_rf, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 ssptrs failed")

    ! MFI: factor with the wrapper, then solve
    call mfi_sptrf(AP, ipiv=IPIV_mfi, info=info_mfi)
    call assert(info_mfi == 0, "mfi_sptrf failed")
    B_mfi = B
    call mfi_ssptrs(AP, IPIV_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(IPIV_mfi == IPIV_rf), "different results for mfi_ssptrs")

    ! Generic entry point
    B_mfi = B
    call mfi_sptrs(AP, IPIV_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_sptrs")

    ! Lower triangle (symmetric: no conjg for complex types)
    block
        real(REAL32) :: AP_L(NP), AP_L_rf(NP), B_L(N,NRHS), B_L_rf(N,NRHS)
        integer :: IPIV_L(N), IPIV_L_mfi(N), info_L, info_L_rf
        AP_L(1) = 2.0_wp; AP_L(2) = cmplx(1.0_wp, 0.5_wp, wp); AP_L(3) = 0.0_wp
        AP_L(4) = 0.0_wp; AP_L(5) = cmplx(1.0_wp, -0.5_wp, wp); AP_L(6) = 2.0_wp
        AP_L_rf = AP_L
        call ssptrf('L', N, AP_L_rf, IPIV_L, info_L)
        call assert(info_L == 0, "f77 ssptrf failed (uplo='L')")
        B_L_rf = B
        call ssptrs('L', N, NRHS, AP_L_rf, IPIV_L, B_L_rf, N, info_L_rf)
        call assert(info_L_rf == 0, "f77 ssptrs failed (uplo='L')")
        call mfi_sptrf(AP_L, uplo='L', ipiv=IPIV_L_mfi, info=info_L)
        B_L = B
        call mfi_ssptrs(AP_L, IPIV_L_mfi, B_L, uplo='L', info=info_L)
        call assert(info_L == info_L_rf .and. &
                    all(abs(B_L - B_L_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(IPIV_L_mfi == IPIV_L), "uplo='L' results differ for mfi_ssptrs")
    end block

    ! ldb > n: only the leading n rows are written
    block
        real(REAL32) :: B_big(5,NRHS)
        B_big = -999.0_wp
        B_big(1:N,:) = B
        call mfi_ssptrs(AP_rf, IPIV_rf, B_big, info=info_mfi)
        call assert(info_mfi == info_rf .and. &
                    all(abs(B_big(1:N,:) - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(B_big(N+1:,:) == -999.0_wp), "ldb>n results differ for mfi_ssptrs")
    end block

    ! n-derivation edges
    block
        real(REAL32) :: AP0(0), AP1(1), AP_extra(NP+1), B0(0,NRHS), B1(1,NRHS)
        integer :: IP0(0), IP1(1), info0
        call mfi_ssptrs(AP0, IP0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_ssptrs")
        AP1 = 4.0_wp
        IP1 = 1
        B1 = 2.0_wp
        call mfi_ssptrs(AP1, IP1, B1, info=info0)
        call assert(info0 == 0 .and. all(abs(B1 - 0.5_wp) < sqrt(epsilon(1.0_wp))), &
            "n=1 results differ for mfi_ssptrs")
        AP_extra = -99.0_wp
        AP_extra(1:NP) = AP_rf
        B_mfi = B
        call mfi_ssptrs(AP_extra, IPIV_rf, B_mfi, info=info0)
        call assert(info0 == 0 .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
            abs(AP_extra(NP+1) - (-99.0_wp)) < sqrt(epsilon(1.0_wp)), &
            "extra ap capacity mishandled by mfi_ssptrs")
    end block

    ! Singular factor: agreement with the reference
    block
        real(REAL32) :: AP_s(NP), AP_s_rf(NP), B_s(N,NRHS), B_s_rf(N,NRHS)
        integer :: IP_s(N), IP_s_rf(N), info_s, info_s_rf
        AP_s = 0.0_wp
        AP_s_rf = AP_s
        call ssptrf('U', N, AP_s_rf, IP_s_rf, info_s_rf)
        call assert(info_s_rf > 0, "reference factorization of a zero matrix should fail")
        AP_s = AP_s_rf
        IP_s = IP_s_rf
        B_s = B
        B_s_rf = B
        call ssptrs('U', N, NRHS, AP_s_rf, IP_s_rf, B_s_rf, N, info_s_rf)
        call mfi_ssptrs(AP_s, IP_s, B_s, info=info_s)
        ! ?sptrs does not flag an exactly singular factor (it returns
        ! non-finite results), so only require agreement with the reference.
        call assert(info_s == info_s_rf .and. info_s == 0, &
            "singular-factor info differs for mfi_ssptrs")
    end block

    ! Short ipiv and short b must be rejected
    block
        integer :: IPIV_bad(1), info0
        real(REAL32) :: B_bad(1,NRHS)
        IPIV_bad = 0
        B_bad = 0.0_wp
        call mfi_ssptrs(AP, IPIV_bad, B_mfi, info=info0)
        call assert(info0 == -1001, "short ipiv not rejected by mfi_ssptrs")
        call mfi_ssptrs(AP, IPIV_mfi, B_bad, info=info0)
        call assert(info0 == -1001, "short b not rejected by mfi_ssptrs")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dsptrs_gpu
    use f77_lapack, only: dsptrs, dsptrf
    use mfi_blas
    use mfi_lapack, only: mfi_sptrs, mfi_dsptrs, mfi_sptrf

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3, NP = N*(N+1)/2, NRHS = 2
    real(REAL64) :: AP(NP), AP_rf(NP)
    real(REAL64) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: IPIV(N), IPIV_rf(N), IPIV_mfi(N), i
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! Packed symmetric indefinite matrix [[2,1,0],[1,0,1],[0,1,2]]
    AP = 0.0_wp
    AP(1) = 2.0_wp; AP(2) = cmplx(1.0_wp, 0.5_wp, wp); AP(3) = 0.0_wp
    AP(4) = 0.0_wp; AP(5) = cmplx(1.0_wp, -0.5_wp, wp); AP(6) = 2.0_wp
    B = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                 cmplx(3.0_wp, 0.5_wp, wp), cmplx(-1.0_wp, 0.0_wp, wp), &
                 cmplx(0.5_wp, 1.0_wp, wp), cmplx(2.0_wp, -0.5_wp, wp)], [N,NRHS])

    ! Reference: f77 factorization then f77 solve
    AP_rf = AP
    call dsptrf('U', N, AP_rf, IPIV_rf, info)
    call assert(info == 0, "f77 dsptrf failed")
    call assert(any(IPIV_rf /= [(i, i=1,N)]), "reference did not pivot")
    B_rf = B
    call dsptrs('U', N, NRHS, AP_rf, IPIV_rf, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 dsptrs failed")

    ! MFI: factor with the wrapper, then solve
    call mfi_sptrf(AP, ipiv=IPIV_mfi, info=info_mfi)
    call assert(info_mfi == 0, "mfi_sptrf failed")
    B_mfi = B
    call mfi_dsptrs(AP, IPIV_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(IPIV_mfi == IPIV_rf), "different results for mfi_dsptrs")

    ! Generic entry point
    B_mfi = B
    call mfi_sptrs(AP, IPIV_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_sptrs")

    ! Lower triangle (symmetric: no conjg for complex types)
    block
        real(REAL64) :: AP_L(NP), AP_L_rf(NP), B_L(N,NRHS), B_L_rf(N,NRHS)
        integer :: IPIV_L(N), IPIV_L_mfi(N), info_L, info_L_rf
        AP_L(1) = 2.0_wp; AP_L(2) = cmplx(1.0_wp, 0.5_wp, wp); AP_L(3) = 0.0_wp
        AP_L(4) = 0.0_wp; AP_L(5) = cmplx(1.0_wp, -0.5_wp, wp); AP_L(6) = 2.0_wp
        AP_L_rf = AP_L
        call dsptrf('L', N, AP_L_rf, IPIV_L, info_L)
        call assert(info_L == 0, "f77 dsptrf failed (uplo='L')")
        B_L_rf = B
        call dsptrs('L', N, NRHS, AP_L_rf, IPIV_L, B_L_rf, N, info_L_rf)
        call assert(info_L_rf == 0, "f77 dsptrs failed (uplo='L')")
        call mfi_sptrf(AP_L, uplo='L', ipiv=IPIV_L_mfi, info=info_L)
        B_L = B
        call mfi_dsptrs(AP_L, IPIV_L_mfi, B_L, uplo='L', info=info_L)
        call assert(info_L == info_L_rf .and. &
                    all(abs(B_L - B_L_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(IPIV_L_mfi == IPIV_L), "uplo='L' results differ for mfi_dsptrs")
    end block

    ! ldb > n: only the leading n rows are written
    block
        real(REAL64) :: B_big(5,NRHS)
        B_big = -999.0_wp
        B_big(1:N,:) = B
        call mfi_dsptrs(AP_rf, IPIV_rf, B_big, info=info_mfi)
        call assert(info_mfi == info_rf .and. &
                    all(abs(B_big(1:N,:) - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(B_big(N+1:,:) == -999.0_wp), "ldb>n results differ for mfi_dsptrs")
    end block

    ! n-derivation edges
    block
        real(REAL64) :: AP0(0), AP1(1), AP_extra(NP+1), B0(0,NRHS), B1(1,NRHS)
        integer :: IP0(0), IP1(1), info0
        call mfi_dsptrs(AP0, IP0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_dsptrs")
        AP1 = 4.0_wp
        IP1 = 1
        B1 = 2.0_wp
        call mfi_dsptrs(AP1, IP1, B1, info=info0)
        call assert(info0 == 0 .and. all(abs(B1 - 0.5_wp) < sqrt(epsilon(1.0_wp))), &
            "n=1 results differ for mfi_dsptrs")
        AP_extra = -99.0_wp
        AP_extra(1:NP) = AP_rf
        B_mfi = B
        call mfi_dsptrs(AP_extra, IPIV_rf, B_mfi, info=info0)
        call assert(info0 == 0 .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
            abs(AP_extra(NP+1) - (-99.0_wp)) < sqrt(epsilon(1.0_wp)), &
            "extra ap capacity mishandled by mfi_dsptrs")
    end block

    ! Singular factor: agreement with the reference
    block
        real(REAL64) :: AP_s(NP), AP_s_rf(NP), B_s(N,NRHS), B_s_rf(N,NRHS)
        integer :: IP_s(N), IP_s_rf(N), info_s, info_s_rf
        AP_s = 0.0_wp
        AP_s_rf = AP_s
        call dsptrf('U', N, AP_s_rf, IP_s_rf, info_s_rf)
        call assert(info_s_rf > 0, "reference factorization of a zero matrix should fail")
        AP_s = AP_s_rf
        IP_s = IP_s_rf
        B_s = B
        B_s_rf = B
        call dsptrs('U', N, NRHS, AP_s_rf, IP_s_rf, B_s_rf, N, info_s_rf)
        call mfi_dsptrs(AP_s, IP_s, B_s, info=info_s)
        ! ?sptrs does not flag an exactly singular factor (it returns
        ! non-finite results), so only require agreement with the reference.
        call assert(info_s == info_s_rf .and. info_s == 0, &
            "singular-factor info differs for mfi_dsptrs")
    end block

    ! Short ipiv and short b must be rejected
    block
        integer :: IPIV_bad(1), info0
        real(REAL64) :: B_bad(1,NRHS)
        IPIV_bad = 0
        B_bad = 0.0_wp
        call mfi_dsptrs(AP, IPIV_bad, B_mfi, info=info0)
        call assert(info0 == -1001, "short ipiv not rejected by mfi_dsptrs")
        call mfi_dsptrs(AP, IPIV_mfi, B_bad, info=info0)
        call assert(info0 == -1001, "short b not rejected by mfi_dsptrs")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_csptrs_gpu
    use f77_lapack, only: csptrs, csptrf
    use mfi_blas
    use mfi_lapack, only: mfi_sptrs, mfi_csptrs, mfi_sptrf

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3, NP = N*(N+1)/2, NRHS = 2
    complex(REAL32) :: AP(NP), AP_rf(NP)
    complex(REAL32) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: IPIV(N), IPIV_rf(N), IPIV_mfi(N), i
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! Packed symmetric indefinite matrix [[2,1,0],[1,0,1],[0,1,2]]
    AP = 0.0_wp
    AP(1) = 2.0_wp; AP(2) = cmplx(1.0_wp, 0.5_wp, wp); AP(3) = 0.0_wp
    AP(4) = 0.0_wp; AP(5) = cmplx(1.0_wp, -0.5_wp, wp); AP(6) = 2.0_wp
    B = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                 cmplx(3.0_wp, 0.5_wp, wp), cmplx(-1.0_wp, 0.0_wp, wp), &
                 cmplx(0.5_wp, 1.0_wp, wp), cmplx(2.0_wp, -0.5_wp, wp)], [N,NRHS])

    ! Reference: f77 factorization then f77 solve
    AP_rf = AP
    call csptrf('U', N, AP_rf, IPIV_rf, info)
    call assert(info == 0, "f77 csptrf failed")
    call assert(any(IPIV_rf /= [(i, i=1,N)]), "reference did not pivot")
    B_rf = B
    call csptrs('U', N, NRHS, AP_rf, IPIV_rf, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 csptrs failed")

    ! MFI: factor with the wrapper, then solve
    call mfi_sptrf(AP, ipiv=IPIV_mfi, info=info_mfi)
    call assert(info_mfi == 0, "mfi_sptrf failed")
    B_mfi = B
    call mfi_csptrs(AP, IPIV_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(IPIV_mfi == IPIV_rf), "different results for mfi_csptrs")

    ! Generic entry point
    B_mfi = B
    call mfi_sptrs(AP, IPIV_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_sptrs")

    ! Lower triangle (symmetric: no conjg for complex types)
    block
        complex(REAL32) :: AP_L(NP), AP_L_rf(NP), B_L(N,NRHS), B_L_rf(N,NRHS)
        integer :: IPIV_L(N), IPIV_L_mfi(N), info_L, info_L_rf
        AP_L(1) = 2.0_wp; AP_L(2) = cmplx(1.0_wp, 0.5_wp, wp); AP_L(3) = 0.0_wp
        AP_L(4) = 0.0_wp; AP_L(5) = cmplx(1.0_wp, -0.5_wp, wp); AP_L(6) = 2.0_wp
        AP_L_rf = AP_L
        call csptrf('L', N, AP_L_rf, IPIV_L, info_L)
        call assert(info_L == 0, "f77 csptrf failed (uplo='L')")
        B_L_rf = B
        call csptrs('L', N, NRHS, AP_L_rf, IPIV_L, B_L_rf, N, info_L_rf)
        call assert(info_L_rf == 0, "f77 csptrs failed (uplo='L')")
        call mfi_sptrf(AP_L, uplo='L', ipiv=IPIV_L_mfi, info=info_L)
        B_L = B
        call mfi_csptrs(AP_L, IPIV_L_mfi, B_L, uplo='L', info=info_L)
        call assert(info_L == info_L_rf .and. &
                    all(abs(B_L - B_L_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(IPIV_L_mfi == IPIV_L), "uplo='L' results differ for mfi_csptrs")
    end block

    ! ldb > n: only the leading n rows are written
    block
        complex(REAL32) :: B_big(5,NRHS)
        B_big = -999.0_wp
        B_big(1:N,:) = B
        call mfi_csptrs(AP_rf, IPIV_rf, B_big, info=info_mfi)
        call assert(info_mfi == info_rf .and. &
                    all(abs(B_big(1:N,:) - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(B_big(N+1:,:) == -999.0_wp), "ldb>n results differ for mfi_csptrs")
    end block

    ! n-derivation edges
    block
        complex(REAL32) :: AP0(0), AP1(1), AP_extra(NP+1), B0(0,NRHS), B1(1,NRHS)
        integer :: IP0(0), IP1(1), info0
        call mfi_csptrs(AP0, IP0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_csptrs")
        AP1 = 4.0_wp
        IP1 = 1
        B1 = 2.0_wp
        call mfi_csptrs(AP1, IP1, B1, info=info0)
        call assert(info0 == 0 .and. all(abs(B1 - 0.5_wp) < sqrt(epsilon(1.0_wp))), &
            "n=1 results differ for mfi_csptrs")
        AP_extra = -99.0_wp
        AP_extra(1:NP) = AP_rf
        B_mfi = B
        call mfi_csptrs(AP_extra, IPIV_rf, B_mfi, info=info0)
        call assert(info0 == 0 .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
            abs(AP_extra(NP+1) - (-99.0_wp)) < sqrt(epsilon(1.0_wp)), &
            "extra ap capacity mishandled by mfi_csptrs")
    end block

    ! Singular factor: agreement with the reference
    block
        complex(REAL32) :: AP_s(NP), AP_s_rf(NP), B_s(N,NRHS), B_s_rf(N,NRHS)
        integer :: IP_s(N), IP_s_rf(N), info_s, info_s_rf
        AP_s = 0.0_wp
        AP_s_rf = AP_s
        call csptrf('U', N, AP_s_rf, IP_s_rf, info_s_rf)
        call assert(info_s_rf > 0, "reference factorization of a zero matrix should fail")
        AP_s = AP_s_rf
        IP_s = IP_s_rf
        B_s = B
        B_s_rf = B
        call csptrs('U', N, NRHS, AP_s_rf, IP_s_rf, B_s_rf, N, info_s_rf)
        call mfi_csptrs(AP_s, IP_s, B_s, info=info_s)
        ! ?sptrs does not flag an exactly singular factor (it returns
        ! non-finite results), so only require agreement with the reference.
        call assert(info_s == info_s_rf .and. info_s == 0, &
            "singular-factor info differs for mfi_csptrs")
    end block

    ! Short ipiv and short b must be rejected
    block
        integer :: IPIV_bad(1), info0
        complex(REAL32) :: B_bad(1,NRHS)
        IPIV_bad = 0
        B_bad = 0.0_wp
        call mfi_csptrs(AP, IPIV_bad, B_mfi, info=info0)
        call assert(info0 == -1001, "short ipiv not rejected by mfi_csptrs")
        call mfi_csptrs(AP, IPIV_mfi, B_bad, info=info0)
        call assert(info0 == -1001, "short b not rejected by mfi_csptrs")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zsptrs_gpu
    use f77_lapack, only: zsptrs, zsptrf
    use mfi_blas
    use mfi_lapack, only: mfi_sptrs, mfi_zsptrs, mfi_sptrf

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3, NP = N*(N+1)/2, NRHS = 2
    complex(REAL64) :: AP(NP), AP_rf(NP)
    complex(REAL64) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: IPIV(N), IPIV_rf(N), IPIV_mfi(N), i
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! Packed symmetric indefinite matrix [[2,1,0],[1,0,1],[0,1,2]]
    AP = 0.0_wp
    AP(1) = 2.0_wp; AP(2) = cmplx(1.0_wp, 0.5_wp, wp); AP(3) = 0.0_wp
    AP(4) = 0.0_wp; AP(5) = cmplx(1.0_wp, -0.5_wp, wp); AP(6) = 2.0_wp
    B = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                 cmplx(3.0_wp, 0.5_wp, wp), cmplx(-1.0_wp, 0.0_wp, wp), &
                 cmplx(0.5_wp, 1.0_wp, wp), cmplx(2.0_wp, -0.5_wp, wp)], [N,NRHS])

    ! Reference: f77 factorization then f77 solve
    AP_rf = AP
    call zsptrf('U', N, AP_rf, IPIV_rf, info)
    call assert(info == 0, "f77 zsptrf failed")
    call assert(any(IPIV_rf /= [(i, i=1,N)]), "reference did not pivot")
    B_rf = B
    call zsptrs('U', N, NRHS, AP_rf, IPIV_rf, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 zsptrs failed")

    ! MFI: factor with the wrapper, then solve
    call mfi_sptrf(AP, ipiv=IPIV_mfi, info=info_mfi)
    call assert(info_mfi == 0, "mfi_sptrf failed")
    B_mfi = B
    call mfi_zsptrs(AP, IPIV_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(IPIV_mfi == IPIV_rf), "different results for mfi_zsptrs")

    ! Generic entry point
    B_mfi = B
    call mfi_sptrs(AP, IPIV_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_sptrs")

    ! Lower triangle (symmetric: no conjg for complex types)
    block
        complex(REAL64) :: AP_L(NP), AP_L_rf(NP), B_L(N,NRHS), B_L_rf(N,NRHS)
        integer :: IPIV_L(N), IPIV_L_mfi(N), info_L, info_L_rf
        AP_L(1) = 2.0_wp; AP_L(2) = cmplx(1.0_wp, 0.5_wp, wp); AP_L(3) = 0.0_wp
        AP_L(4) = 0.0_wp; AP_L(5) = cmplx(1.0_wp, -0.5_wp, wp); AP_L(6) = 2.0_wp
        AP_L_rf = AP_L
        call zsptrf('L', N, AP_L_rf, IPIV_L, info_L)
        call assert(info_L == 0, "f77 zsptrf failed (uplo='L')")
        B_L_rf = B
        call zsptrs('L', N, NRHS, AP_L_rf, IPIV_L, B_L_rf, N, info_L_rf)
        call assert(info_L_rf == 0, "f77 zsptrs failed (uplo='L')")
        call mfi_sptrf(AP_L, uplo='L', ipiv=IPIV_L_mfi, info=info_L)
        B_L = B
        call mfi_zsptrs(AP_L, IPIV_L_mfi, B_L, uplo='L', info=info_L)
        call assert(info_L == info_L_rf .and. &
                    all(abs(B_L - B_L_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(IPIV_L_mfi == IPIV_L), "uplo='L' results differ for mfi_zsptrs")
    end block

    ! ldb > n: only the leading n rows are written
    block
        complex(REAL64) :: B_big(5,NRHS)
        B_big = -999.0_wp
        B_big(1:N,:) = B
        call mfi_zsptrs(AP_rf, IPIV_rf, B_big, info=info_mfi)
        call assert(info_mfi == info_rf .and. &
                    all(abs(B_big(1:N,:) - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(B_big(N+1:,:) == -999.0_wp), "ldb>n results differ for mfi_zsptrs")
    end block

    ! n-derivation edges
    block
        complex(REAL64) :: AP0(0), AP1(1), AP_extra(NP+1), B0(0,NRHS), B1(1,NRHS)
        integer :: IP0(0), IP1(1), info0
        call mfi_zsptrs(AP0, IP0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_zsptrs")
        AP1 = 4.0_wp
        IP1 = 1
        B1 = 2.0_wp
        call mfi_zsptrs(AP1, IP1, B1, info=info0)
        call assert(info0 == 0 .and. all(abs(B1 - 0.5_wp) < sqrt(epsilon(1.0_wp))), &
            "n=1 results differ for mfi_zsptrs")
        AP_extra = -99.0_wp
        AP_extra(1:NP) = AP_rf
        B_mfi = B
        call mfi_zsptrs(AP_extra, IPIV_rf, B_mfi, info=info0)
        call assert(info0 == 0 .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
            abs(AP_extra(NP+1) - (-99.0_wp)) < sqrt(epsilon(1.0_wp)), &
            "extra ap capacity mishandled by mfi_zsptrs")
    end block

    ! Singular factor: agreement with the reference
    block
        complex(REAL64) :: AP_s(NP), AP_s_rf(NP), B_s(N,NRHS), B_s_rf(N,NRHS)
        integer :: IP_s(N), IP_s_rf(N), info_s, info_s_rf
        AP_s = 0.0_wp
        AP_s_rf = AP_s
        call zsptrf('U', N, AP_s_rf, IP_s_rf, info_s_rf)
        call assert(info_s_rf > 0, "reference factorization of a zero matrix should fail")
        AP_s = AP_s_rf
        IP_s = IP_s_rf
        B_s = B
        B_s_rf = B
        call zsptrs('U', N, NRHS, AP_s_rf, IP_s_rf, B_s_rf, N, info_s_rf)
        call mfi_zsptrs(AP_s, IP_s, B_s, info=info_s)
        ! ?sptrs does not flag an exactly singular factor (it returns
        ! non-finite results), so only require agreement with the reference.
        call assert(info_s == info_s_rf .and. info_s == 0, &
            "singular-factor info differs for mfi_zsptrs")
    end block

    ! Short ipiv and short b must be rejected
    block
        integer :: IPIV_bad(1), info0
        complex(REAL64) :: B_bad(1,NRHS)
        IPIV_bad = 0
        B_bad = 0.0_wp
        call mfi_zsptrs(AP, IPIV_bad, B_mfi, info=info0)
        call assert(info0 == -1001, "short ipiv not rejected by mfi_zsptrs")
        call mfi_zsptrs(AP, IPIV_mfi, B_bad, info=info0)
        call assert(info0 == -1001, "short b not rejected by mfi_zsptrs")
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


