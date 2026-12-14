  program test_sptrf_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: ssptrf, dsptrf, csptrf, zsptrf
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
 call test_ssptrf_gpu 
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
        "testing [31ms[0m mfi_sptrf ([32mGPU[0m) against [31mssptrf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dsptrf_gpu 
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
        "testing [32md[0m mfi_sptrf ([32mGPU[0m) against [32mdsptrf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_csptrf_gpu 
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
        "testing [34mc[0m mfi_sptrf ([32mGPU[0m) against [34mcsptrf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zsptrf_gpu 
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
        "testing [33mz[0m mfi_sptrf ([32mGPU[0m) against [33mzsptrf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_ssptrf_gpu
    use f77_lapack, only: ssptrf
    use mfi_blas
    use mfi_lapack, only: mfi_sptrf, mfi_ssptrf

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3, NP = N*(N+1)/2
    real(REAL32) :: AP(NP), AP_rf(NP), AP_mfi(NP)
    integer :: IPIV_rf(N), IPIV_mfi(N), i
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Packed upper triangle of a symmetric indefinite matrix
    AP = 0.0_wp
    AP(1) = 2.0_wp; AP(2) = cmplx(1.0_wp, 0.5_wp, wp); AP(3) = 0.0_wp
    AP(4) = 0.0_wp; AP(5) = cmplx(1.0_wp, -0.5_wp, wp); AP(6) = 2.0_wp

    ! Test f77 interface
    AP_rf = AP
    call ssptrf('U', N, AP_rf, IPIV_rf, info_rf)
    call assert(info_rf == 0, "f77 ssptrf failed")
    call assert(any(IPIV_rf /= [(i, i=1,N)]), "reference did not pivot")

    ! Test mfi interface (ipiv present)
    AP_mfi = AP
    IPIV_mfi = 0
    call mfi_ssptrf(AP_mfi, ipiv=IPIV_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(IPIV_mfi == IPIV_rf), "different results for mfi_ssptrf")

    ! ipiv omitted
    AP_mfi = AP
    call mfi_sptrf(AP_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_sptrf without ipiv")

    ! Lower triangle
    block
        real(REAL32) :: AP_L(NP), AP_L_rf(NP)
        integer :: IPIV_L(N), IPIV_L_mfi(N), info_L
        AP_L(1) = 2.0_wp; AP_L(2) = AP(2); AP_L(3) = 0.0_wp
        AP_L(4) = 0.0_wp; AP_L(5) = AP(5); AP_L(6) = 2.0_wp
        AP_L_rf = AP_L
        call ssptrf('L', N, AP_L_rf, IPIV_L, info_L)
        call assert(info_L == 0, "f77 ssptrf failed (uplo='L')")
        call mfi_ssptrf(AP_L, uplo='L', ipiv=IPIV_L_mfi, info=info_mfi)
        call assert(info_mfi == info_L .and. &
                    all(abs(AP_L - AP_L_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(IPIV_L_mfi == IPIV_L), "uplo='L' results differ for mfi_ssptrf")
    end block

    ! n derivation edges
    block
        real(REAL32) :: AP0(0), AP1(1), AP1_rf(1), AP_extra(NP+1)
        integer :: IPIV1(1), IPIV1_rf(1), info0, info1_rf
        call mfi_ssptrf(AP0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_ssptrf")
        AP1 = 4.0_wp
        AP1_rf = AP1
        call ssptrf('U', 1, AP1_rf, IPIV1_rf, info1_rf)
        call mfi_ssptrf(AP1, ipiv=IPIV1, info=info0)
        call assert(info0 == info1_rf .and. abs(AP1(1) - AP1_rf(1)) < sqrt(epsilon(1.0_wp)) .and. &
                    all(IPIV1 == IPIV1_rf), "n=1 results differ for mfi_ssptrf")
        AP_extra = -99.0_wp
        AP_extra(1:NP) = AP
        call mfi_ssptrf(AP_extra, info=info0)
        call assert(info0 == 0 .and. all(abs(AP_extra(1:NP) - AP_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    abs(AP_extra(NP+1) - (-99.0_wp)) < sqrt(epsilon(1.0_wp)), &
                    "extra ap capacity mishandled by mfi_ssptrf")
    end block

    ! Singular factor reports info > 0 (same as the reference)
    block
        real(REAL32) :: AP_s(NP), AP_s_rf(NP)
        integer :: IP_s(N), IP_s_rf(N), info_s, info_s_rf
        AP_s = 0.0_wp
        AP_s_rf = AP_s
        call ssptrf('U', N, AP_s_rf, IP_s_rf, info_s_rf)
        call mfi_ssptrf(AP_s, ipiv=IP_s, info=info_s)
        call assert(info_s == info_s_rf .and. info_s > 0, &
            "singular factor not reported by mfi_ssptrf")
    end block

    ! Short ipiv and invalid uplo must be rejected
    block
        integer :: IPIV_bad(1), info0
        IPIV_bad = 0
        AP_mfi = AP
        call mfi_ssptrf(AP_mfi, ipiv=IPIV_bad, info=info0)
        call assert(info0 == -1001, "short ipiv not rejected by mfi_ssptrf")
        call mfi_ssptrf(AP_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_ssptrf")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dsptrf_gpu
    use f77_lapack, only: dsptrf
    use mfi_blas
    use mfi_lapack, only: mfi_sptrf, mfi_dsptrf

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3, NP = N*(N+1)/2
    real(REAL64) :: AP(NP), AP_rf(NP), AP_mfi(NP)
    integer :: IPIV_rf(N), IPIV_mfi(N), i
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Packed upper triangle of a symmetric indefinite matrix
    AP = 0.0_wp
    AP(1) = 2.0_wp; AP(2) = cmplx(1.0_wp, 0.5_wp, wp); AP(3) = 0.0_wp
    AP(4) = 0.0_wp; AP(5) = cmplx(1.0_wp, -0.5_wp, wp); AP(6) = 2.0_wp

    ! Test f77 interface
    AP_rf = AP
    call dsptrf('U', N, AP_rf, IPIV_rf, info_rf)
    call assert(info_rf == 0, "f77 dsptrf failed")
    call assert(any(IPIV_rf /= [(i, i=1,N)]), "reference did not pivot")

    ! Test mfi interface (ipiv present)
    AP_mfi = AP
    IPIV_mfi = 0
    call mfi_dsptrf(AP_mfi, ipiv=IPIV_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(IPIV_mfi == IPIV_rf), "different results for mfi_dsptrf")

    ! ipiv omitted
    AP_mfi = AP
    call mfi_sptrf(AP_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_sptrf without ipiv")

    ! Lower triangle
    block
        real(REAL64) :: AP_L(NP), AP_L_rf(NP)
        integer :: IPIV_L(N), IPIV_L_mfi(N), info_L
        AP_L(1) = 2.0_wp; AP_L(2) = AP(2); AP_L(3) = 0.0_wp
        AP_L(4) = 0.0_wp; AP_L(5) = AP(5); AP_L(6) = 2.0_wp
        AP_L_rf = AP_L
        call dsptrf('L', N, AP_L_rf, IPIV_L, info_L)
        call assert(info_L == 0, "f77 dsptrf failed (uplo='L')")
        call mfi_dsptrf(AP_L, uplo='L', ipiv=IPIV_L_mfi, info=info_mfi)
        call assert(info_mfi == info_L .and. &
                    all(abs(AP_L - AP_L_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(IPIV_L_mfi == IPIV_L), "uplo='L' results differ for mfi_dsptrf")
    end block

    ! n derivation edges
    block
        real(REAL64) :: AP0(0), AP1(1), AP1_rf(1), AP_extra(NP+1)
        integer :: IPIV1(1), IPIV1_rf(1), info0, info1_rf
        call mfi_dsptrf(AP0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_dsptrf")
        AP1 = 4.0_wp
        AP1_rf = AP1
        call dsptrf('U', 1, AP1_rf, IPIV1_rf, info1_rf)
        call mfi_dsptrf(AP1, ipiv=IPIV1, info=info0)
        call assert(info0 == info1_rf .and. abs(AP1(1) - AP1_rf(1)) < sqrt(epsilon(1.0_wp)) .and. &
                    all(IPIV1 == IPIV1_rf), "n=1 results differ for mfi_dsptrf")
        AP_extra = -99.0_wp
        AP_extra(1:NP) = AP
        call mfi_dsptrf(AP_extra, info=info0)
        call assert(info0 == 0 .and. all(abs(AP_extra(1:NP) - AP_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    abs(AP_extra(NP+1) - (-99.0_wp)) < sqrt(epsilon(1.0_wp)), &
                    "extra ap capacity mishandled by mfi_dsptrf")
    end block

    ! Singular factor reports info > 0 (same as the reference)
    block
        real(REAL64) :: AP_s(NP), AP_s_rf(NP)
        integer :: IP_s(N), IP_s_rf(N), info_s, info_s_rf
        AP_s = 0.0_wp
        AP_s_rf = AP_s
        call dsptrf('U', N, AP_s_rf, IP_s_rf, info_s_rf)
        call mfi_dsptrf(AP_s, ipiv=IP_s, info=info_s)
        call assert(info_s == info_s_rf .and. info_s > 0, &
            "singular factor not reported by mfi_dsptrf")
    end block

    ! Short ipiv and invalid uplo must be rejected
    block
        integer :: IPIV_bad(1), info0
        IPIV_bad = 0
        AP_mfi = AP
        call mfi_dsptrf(AP_mfi, ipiv=IPIV_bad, info=info0)
        call assert(info0 == -1001, "short ipiv not rejected by mfi_dsptrf")
        call mfi_dsptrf(AP_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_dsptrf")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_csptrf_gpu
    use f77_lapack, only: csptrf
    use mfi_blas
    use mfi_lapack, only: mfi_sptrf, mfi_csptrf

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3, NP = N*(N+1)/2
    complex(REAL32) :: AP(NP), AP_rf(NP), AP_mfi(NP)
    integer :: IPIV_rf(N), IPIV_mfi(N), i
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Packed upper triangle of a symmetric indefinite matrix
    AP = 0.0_wp
    AP(1) = 2.0_wp; AP(2) = cmplx(1.0_wp, 0.5_wp, wp); AP(3) = 0.0_wp
    AP(4) = 0.0_wp; AP(5) = cmplx(1.0_wp, -0.5_wp, wp); AP(6) = 2.0_wp

    ! Test f77 interface
    AP_rf = AP
    call csptrf('U', N, AP_rf, IPIV_rf, info_rf)
    call assert(info_rf == 0, "f77 csptrf failed")
    call assert(any(IPIV_rf /= [(i, i=1,N)]), "reference did not pivot")

    ! Test mfi interface (ipiv present)
    AP_mfi = AP
    IPIV_mfi = 0
    call mfi_csptrf(AP_mfi, ipiv=IPIV_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(IPIV_mfi == IPIV_rf), "different results for mfi_csptrf")

    ! ipiv omitted
    AP_mfi = AP
    call mfi_sptrf(AP_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_sptrf without ipiv")

    ! Lower triangle
    block
        complex(REAL32) :: AP_L(NP), AP_L_rf(NP)
        integer :: IPIV_L(N), IPIV_L_mfi(N), info_L
        AP_L(1) = 2.0_wp; AP_L(2) = AP(2); AP_L(3) = 0.0_wp
        AP_L(4) = 0.0_wp; AP_L(5) = AP(5); AP_L(6) = 2.0_wp
        AP_L_rf = AP_L
        call csptrf('L', N, AP_L_rf, IPIV_L, info_L)
        call assert(info_L == 0, "f77 csptrf failed (uplo='L')")
        call mfi_csptrf(AP_L, uplo='L', ipiv=IPIV_L_mfi, info=info_mfi)
        call assert(info_mfi == info_L .and. &
                    all(abs(AP_L - AP_L_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(IPIV_L_mfi == IPIV_L), "uplo='L' results differ for mfi_csptrf")
    end block

    ! n derivation edges
    block
        complex(REAL32) :: AP0(0), AP1(1), AP1_rf(1), AP_extra(NP+1)
        integer :: IPIV1(1), IPIV1_rf(1), info0, info1_rf
        call mfi_csptrf(AP0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_csptrf")
        AP1 = 4.0_wp
        AP1_rf = AP1
        call csptrf('U', 1, AP1_rf, IPIV1_rf, info1_rf)
        call mfi_csptrf(AP1, ipiv=IPIV1, info=info0)
        call assert(info0 == info1_rf .and. abs(AP1(1) - AP1_rf(1)) < sqrt(epsilon(1.0_wp)) .and. &
                    all(IPIV1 == IPIV1_rf), "n=1 results differ for mfi_csptrf")
        AP_extra = -99.0_wp
        AP_extra(1:NP) = AP
        call mfi_csptrf(AP_extra, info=info0)
        call assert(info0 == 0 .and. all(abs(AP_extra(1:NP) - AP_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    abs(AP_extra(NP+1) - (-99.0_wp)) < sqrt(epsilon(1.0_wp)), &
                    "extra ap capacity mishandled by mfi_csptrf")
    end block

    ! Singular factor reports info > 0 (same as the reference)
    block
        complex(REAL32) :: AP_s(NP), AP_s_rf(NP)
        integer :: IP_s(N), IP_s_rf(N), info_s, info_s_rf
        AP_s = 0.0_wp
        AP_s_rf = AP_s
        call csptrf('U', N, AP_s_rf, IP_s_rf, info_s_rf)
        call mfi_csptrf(AP_s, ipiv=IP_s, info=info_s)
        call assert(info_s == info_s_rf .and. info_s > 0, &
            "singular factor not reported by mfi_csptrf")
    end block

    ! Short ipiv and invalid uplo must be rejected
    block
        integer :: IPIV_bad(1), info0
        IPIV_bad = 0
        AP_mfi = AP
        call mfi_csptrf(AP_mfi, ipiv=IPIV_bad, info=info0)
        call assert(info0 == -1001, "short ipiv not rejected by mfi_csptrf")
        call mfi_csptrf(AP_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_csptrf")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zsptrf_gpu
    use f77_lapack, only: zsptrf
    use mfi_blas
    use mfi_lapack, only: mfi_sptrf, mfi_zsptrf

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3, NP = N*(N+1)/2
    complex(REAL64) :: AP(NP), AP_rf(NP), AP_mfi(NP)
    integer :: IPIV_rf(N), IPIV_mfi(N), i
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Packed upper triangle of a symmetric indefinite matrix
    AP = 0.0_wp
    AP(1) = 2.0_wp; AP(2) = cmplx(1.0_wp, 0.5_wp, wp); AP(3) = 0.0_wp
    AP(4) = 0.0_wp; AP(5) = cmplx(1.0_wp, -0.5_wp, wp); AP(6) = 2.0_wp

    ! Test f77 interface
    AP_rf = AP
    call zsptrf('U', N, AP_rf, IPIV_rf, info_rf)
    call assert(info_rf == 0, "f77 zsptrf failed")
    call assert(any(IPIV_rf /= [(i, i=1,N)]), "reference did not pivot")

    ! Test mfi interface (ipiv present)
    AP_mfi = AP
    IPIV_mfi = 0
    call mfi_zsptrf(AP_mfi, ipiv=IPIV_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(IPIV_mfi == IPIV_rf), "different results for mfi_zsptrf")

    ! ipiv omitted
    AP_mfi = AP
    call mfi_sptrf(AP_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_sptrf without ipiv")

    ! Lower triangle
    block
        complex(REAL64) :: AP_L(NP), AP_L_rf(NP)
        integer :: IPIV_L(N), IPIV_L_mfi(N), info_L
        AP_L(1) = 2.0_wp; AP_L(2) = AP(2); AP_L(3) = 0.0_wp
        AP_L(4) = 0.0_wp; AP_L(5) = AP(5); AP_L(6) = 2.0_wp
        AP_L_rf = AP_L
        call zsptrf('L', N, AP_L_rf, IPIV_L, info_L)
        call assert(info_L == 0, "f77 zsptrf failed (uplo='L')")
        call mfi_zsptrf(AP_L, uplo='L', ipiv=IPIV_L_mfi, info=info_mfi)
        call assert(info_mfi == info_L .and. &
                    all(abs(AP_L - AP_L_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(IPIV_L_mfi == IPIV_L), "uplo='L' results differ for mfi_zsptrf")
    end block

    ! n derivation edges
    block
        complex(REAL64) :: AP0(0), AP1(1), AP1_rf(1), AP_extra(NP+1)
        integer :: IPIV1(1), IPIV1_rf(1), info0, info1_rf
        call mfi_zsptrf(AP0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_zsptrf")
        AP1 = 4.0_wp
        AP1_rf = AP1
        call zsptrf('U', 1, AP1_rf, IPIV1_rf, info1_rf)
        call mfi_zsptrf(AP1, ipiv=IPIV1, info=info0)
        call assert(info0 == info1_rf .and. abs(AP1(1) - AP1_rf(1)) < sqrt(epsilon(1.0_wp)) .and. &
                    all(IPIV1 == IPIV1_rf), "n=1 results differ for mfi_zsptrf")
        AP_extra = -99.0_wp
        AP_extra(1:NP) = AP
        call mfi_zsptrf(AP_extra, info=info0)
        call assert(info0 == 0 .and. all(abs(AP_extra(1:NP) - AP_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    abs(AP_extra(NP+1) - (-99.0_wp)) < sqrt(epsilon(1.0_wp)), &
                    "extra ap capacity mishandled by mfi_zsptrf")
    end block

    ! Singular factor reports info > 0 (same as the reference)
    block
        complex(REAL64) :: AP_s(NP), AP_s_rf(NP)
        integer :: IP_s(N), IP_s_rf(N), info_s, info_s_rf
        AP_s = 0.0_wp
        AP_s_rf = AP_s
        call zsptrf('U', N, AP_s_rf, IP_s_rf, info_s_rf)
        call mfi_zsptrf(AP_s, ipiv=IP_s, info=info_s)
        call assert(info_s == info_s_rf .and. info_s > 0, &
            "singular factor not reported by mfi_zsptrf")
    end block

    ! Short ipiv and invalid uplo must be rejected
    block
        integer :: IPIV_bad(1), info0
        IPIV_bad = 0
        AP_mfi = AP
        call mfi_zsptrf(AP_mfi, ipiv=IPIV_bad, info=info0)
        call assert(info0 == -1001, "short ipiv not rejected by mfi_zsptrf")
        call mfi_zsptrf(AP_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_zsptrf")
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


