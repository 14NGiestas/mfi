  program test_spsv_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sspsv, dspsv, cspsv, zspsv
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
 call test_sspsv_gpu 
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
        "testing [31ms[0m mfi_spsv ([32mGPU[0m) against [31msspsv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dspsv_gpu 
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
        "testing [32md[0m mfi_spsv ([32mGPU[0m) against [32mdspsv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cspsv_gpu 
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
        "testing [34mc[0m mfi_spsv ([32mGPU[0m) against [34mcspsv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zspsv_gpu 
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
        "testing [33mz[0m mfi_spsv ([32mGPU[0m) against [33mzspsv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sspsv_gpu
    use f77_lapack, only: sspsv
    use mfi_blas
    use mfi_lapack, only: mfi_spsv, mfi_sspsv

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3, NP = N*(N+1)/2, NRHS = 2
    real(REAL32) :: AP(NP), AP_rf(NP), AP_mfi(NP)
    real(REAL32) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: IPIV_rf(N), IPIV_mfi(N), i
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Packed upper triangle of an indefinite matrix (Hermitian for complex types)
    AP = 0.0_wp
    AP(1) = 2.0_wp; AP(2) = cmplx(1.0_wp, 0.5_wp, wp); AP(3) = 0.0_wp
    AP(4) = 0.0_wp; AP(5) = cmplx(1.0_wp, -0.5_wp, wp); AP(6) = 2.0_wp
    B = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                 cmplx(3.0_wp, 0.5_wp, wp), cmplx(-1.0_wp, 0.0_wp, wp), &
                 cmplx(0.5_wp, 1.0_wp, wp), cmplx(2.0_wp, -0.5_wp, wp)], [N,NRHS])

    ! Test f77 interface
    AP_rf = AP
    B_rf = B
    call sspsv('U', N, NRHS, AP_rf, IPIV_rf, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 sspsv failed")
    call assert(any(IPIV_rf /= [(i, i=1,N)]), "reference did not pivot")

    ! Test mfi interface
    AP_mfi = AP
    B_mfi = B
    IPIV_mfi = 0
    call mfi_sspsv(AP_mfi, B_mfi, ipiv=IPIV_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(IPIV_mfi == IPIV_rf), "different results for mfi_sspsv")

    ! Generic entry, ipiv omitted
    AP_mfi = AP
    B_mfi = B
    call mfi_spsv(AP_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_spsv without ipiv")

    ! Lower triangle
    block
        real(REAL32) :: AP_L(NP), AP_L_rf(NP), B_L(N,NRHS), B_L_rf(N,NRHS)
        ! Same matrix as the upper block, in lower packed storage
        AP_L = 0.0_wp
        AP_L(1) = 2.0_wp; AP_L(3) = 0.0_wp; AP_L(4) = 0.0_wp; AP_L(6) = 2.0_wp
        AP_L(2) = AP(2); AP_L(5) = AP(5)
        AP_L_rf = AP_L
        B_L_rf = B
        call sspsv('L', N, NRHS, AP_L_rf, IPIV_rf, B_L_rf, N, info_rf)
        call assert(info_rf == 0, "f77 sspsv failed (uplo='L')")
        B_L = B
        call mfi_sspsv(AP_L, B_L, uplo='L', info=info_mfi)
        call assert(info_mfi == info_rf .and. &
                    all(abs(B_L - B_L_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(AP_L - AP_L_rf) < sqrt(epsilon(1.0_wp))), &
                    "uplo='L' results differ for mfi_sspsv")
    end block

    ! ldb > n is allowed because n comes from ap
    block
        real(REAL32) :: B_big(5,NRHS), B_big_rf(5,NRHS)
        B_big = 0.0_wp
        B_big(1:N,:) = B
        B_big_rf = B_big
        AP_rf = AP
        call sspsv('U', N, NRHS, AP_rf, IPIV_rf, B_big_rf, 5, info_rf)
        call assert(info_rf == 0, "f77 sspsv failed (ldb>n)")
        AP_mfi = AP
        call mfi_sspsv(AP_mfi, B_big, info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(B_big - B_big_rf) < sqrt(epsilon(1.0_wp))), &
                    "ldb>n results differ for mfi_sspsv")
    end block

    ! ap between triangular numbers: n=3 and the extra element is ignored
    block
        real(REAL32) :: AP_extra(NP+1), B_e(N,NRHS), B_e_rf(N,NRHS)
        AP_extra = -99.0_wp
        AP_extra(1:NP) = AP
        AP_rf = AP
        B_e_rf = B
        call sspsv('U', N, NRHS, AP_rf, IPIV_rf, B_e_rf, N, info_rf)
        B_e = B
        AP_extra(1:NP) = AP
        call mfi_sspsv(AP_extra, B_e, info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(B_e - B_e_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    abs(AP_extra(NP+1) - (-99.0_wp)) < sqrt(epsilon(1.0_wp)), &
                    "extra ap capacity mishandled by mfi_sspsv")
    end block

    ! oversized ap with a too-short b must be rejected
    block
        real(REAL32) :: AP10(10), B3(N,NRHS)
        integer :: info0
        AP10 = 0.0_wp
        B3 = B
        call mfi_sspsv(AP10, B3, info=info0)
        call assert(info0 == -1001, "short b for oversized ap not rejected by mfi_sspsv")
    end block

    ! Singular matrix reports info > 0 (same as the reference)
    block
        real(REAL32) :: AP_s(NP), AP_s_rf(NP), B_s(N,NRHS), B_s_rf(N,NRHS)
        integer :: IP_s(N)
        AP_s = 0.0_wp
        AP_s_rf = AP_s
        B_s_rf = B
        call sspsv('U', N, NRHS, AP_s_rf, IP_s, B_s_rf, N, info_rf)
        B_s = B
        call mfi_sspsv(AP_s, B_s, info=info_mfi)
        call assert(info_mfi == info_rf .and. info_mfi > 0, &
                    "singular packed matrix not reported by mfi_sspsv")
    end block

    ! Empty problems
    block
        real(REAL32) :: AP0(0), B0(0,NRHS), B_N0(N,0)
        integer :: info0
        call mfi_sspsv(AP0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_sspsv")
        AP_mfi = AP
        call mfi_sspsv(AP_mfi, B_N0, info=info0)
        call assert(info0 == 0, "nrhs=0 should succeed for mfi_sspsv")
    end block

    ! Short buffers and invalid uplo must be rejected
    block
        real(REAL32) :: B_bad(1,NRHS)
        integer :: IPIV_bad(1), info0
        B_bad = 0.0_wp
        IPIV_bad = 0
        AP_mfi = AP
        call mfi_sspsv(AP_mfi, B_mfi, ipiv=IPIV_bad, info=info0)
        call assert(info0 == -1001, "short ipiv not rejected by mfi_sspsv")
        call mfi_sspsv(AP_mfi, B_bad, info=info0)
        call assert(info0 == -1001, "short b not rejected by mfi_sspsv")
        call mfi_sspsv(AP_mfi, B_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_sspsv")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dspsv_gpu
    use f77_lapack, only: dspsv
    use mfi_blas
    use mfi_lapack, only: mfi_spsv, mfi_dspsv

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3, NP = N*(N+1)/2, NRHS = 2
    real(REAL64) :: AP(NP), AP_rf(NP), AP_mfi(NP)
    real(REAL64) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: IPIV_rf(N), IPIV_mfi(N), i
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Packed upper triangle of an indefinite matrix (Hermitian for complex types)
    AP = 0.0_wp
    AP(1) = 2.0_wp; AP(2) = cmplx(1.0_wp, 0.5_wp, wp); AP(3) = 0.0_wp
    AP(4) = 0.0_wp; AP(5) = cmplx(1.0_wp, -0.5_wp, wp); AP(6) = 2.0_wp
    B = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                 cmplx(3.0_wp, 0.5_wp, wp), cmplx(-1.0_wp, 0.0_wp, wp), &
                 cmplx(0.5_wp, 1.0_wp, wp), cmplx(2.0_wp, -0.5_wp, wp)], [N,NRHS])

    ! Test f77 interface
    AP_rf = AP
    B_rf = B
    call dspsv('U', N, NRHS, AP_rf, IPIV_rf, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 dspsv failed")
    call assert(any(IPIV_rf /= [(i, i=1,N)]), "reference did not pivot")

    ! Test mfi interface
    AP_mfi = AP
    B_mfi = B
    IPIV_mfi = 0
    call mfi_dspsv(AP_mfi, B_mfi, ipiv=IPIV_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(IPIV_mfi == IPIV_rf), "different results for mfi_dspsv")

    ! Generic entry, ipiv omitted
    AP_mfi = AP
    B_mfi = B
    call mfi_spsv(AP_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_spsv without ipiv")

    ! Lower triangle
    block
        real(REAL64) :: AP_L(NP), AP_L_rf(NP), B_L(N,NRHS), B_L_rf(N,NRHS)
        ! Same matrix as the upper block, in lower packed storage
        AP_L = 0.0_wp
        AP_L(1) = 2.0_wp; AP_L(3) = 0.0_wp; AP_L(4) = 0.0_wp; AP_L(6) = 2.0_wp
        AP_L(2) = AP(2); AP_L(5) = AP(5)
        AP_L_rf = AP_L
        B_L_rf = B
        call dspsv('L', N, NRHS, AP_L_rf, IPIV_rf, B_L_rf, N, info_rf)
        call assert(info_rf == 0, "f77 dspsv failed (uplo='L')")
        B_L = B
        call mfi_dspsv(AP_L, B_L, uplo='L', info=info_mfi)
        call assert(info_mfi == info_rf .and. &
                    all(abs(B_L - B_L_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(AP_L - AP_L_rf) < sqrt(epsilon(1.0_wp))), &
                    "uplo='L' results differ for mfi_dspsv")
    end block

    ! ldb > n is allowed because n comes from ap
    block
        real(REAL64) :: B_big(5,NRHS), B_big_rf(5,NRHS)
        B_big = 0.0_wp
        B_big(1:N,:) = B
        B_big_rf = B_big
        AP_rf = AP
        call dspsv('U', N, NRHS, AP_rf, IPIV_rf, B_big_rf, 5, info_rf)
        call assert(info_rf == 0, "f77 dspsv failed (ldb>n)")
        AP_mfi = AP
        call mfi_dspsv(AP_mfi, B_big, info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(B_big - B_big_rf) < sqrt(epsilon(1.0_wp))), &
                    "ldb>n results differ for mfi_dspsv")
    end block

    ! ap between triangular numbers: n=3 and the extra element is ignored
    block
        real(REAL64) :: AP_extra(NP+1), B_e(N,NRHS), B_e_rf(N,NRHS)
        AP_extra = -99.0_wp
        AP_extra(1:NP) = AP
        AP_rf = AP
        B_e_rf = B
        call dspsv('U', N, NRHS, AP_rf, IPIV_rf, B_e_rf, N, info_rf)
        B_e = B
        AP_extra(1:NP) = AP
        call mfi_dspsv(AP_extra, B_e, info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(B_e - B_e_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    abs(AP_extra(NP+1) - (-99.0_wp)) < sqrt(epsilon(1.0_wp)), &
                    "extra ap capacity mishandled by mfi_dspsv")
    end block

    ! oversized ap with a too-short b must be rejected
    block
        real(REAL64) :: AP10(10), B3(N,NRHS)
        integer :: info0
        AP10 = 0.0_wp
        B3 = B
        call mfi_dspsv(AP10, B3, info=info0)
        call assert(info0 == -1001, "short b for oversized ap not rejected by mfi_dspsv")
    end block

    ! Singular matrix reports info > 0 (same as the reference)
    block
        real(REAL64) :: AP_s(NP), AP_s_rf(NP), B_s(N,NRHS), B_s_rf(N,NRHS)
        integer :: IP_s(N)
        AP_s = 0.0_wp
        AP_s_rf = AP_s
        B_s_rf = B
        call dspsv('U', N, NRHS, AP_s_rf, IP_s, B_s_rf, N, info_rf)
        B_s = B
        call mfi_dspsv(AP_s, B_s, info=info_mfi)
        call assert(info_mfi == info_rf .and. info_mfi > 0, &
                    "singular packed matrix not reported by mfi_dspsv")
    end block

    ! Empty problems
    block
        real(REAL64) :: AP0(0), B0(0,NRHS), B_N0(N,0)
        integer :: info0
        call mfi_dspsv(AP0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_dspsv")
        AP_mfi = AP
        call mfi_dspsv(AP_mfi, B_N0, info=info0)
        call assert(info0 == 0, "nrhs=0 should succeed for mfi_dspsv")
    end block

    ! Short buffers and invalid uplo must be rejected
    block
        real(REAL64) :: B_bad(1,NRHS)
        integer :: IPIV_bad(1), info0
        B_bad = 0.0_wp
        IPIV_bad = 0
        AP_mfi = AP
        call mfi_dspsv(AP_mfi, B_mfi, ipiv=IPIV_bad, info=info0)
        call assert(info0 == -1001, "short ipiv not rejected by mfi_dspsv")
        call mfi_dspsv(AP_mfi, B_bad, info=info0)
        call assert(info0 == -1001, "short b not rejected by mfi_dspsv")
        call mfi_dspsv(AP_mfi, B_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_dspsv")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_cspsv_gpu
    use f77_lapack, only: cspsv
    use mfi_blas
    use mfi_lapack, only: mfi_spsv, mfi_cspsv

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3, NP = N*(N+1)/2, NRHS = 2
    complex(REAL32) :: AP(NP), AP_rf(NP), AP_mfi(NP)
    complex(REAL32) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: IPIV_rf(N), IPIV_mfi(N), i
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Packed upper triangle of an indefinite matrix (Hermitian for complex types)
    AP = 0.0_wp
    AP(1) = 2.0_wp; AP(2) = cmplx(1.0_wp, 0.5_wp, wp); AP(3) = 0.0_wp
    AP(4) = 0.0_wp; AP(5) = cmplx(1.0_wp, -0.5_wp, wp); AP(6) = 2.0_wp
    B = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                 cmplx(3.0_wp, 0.5_wp, wp), cmplx(-1.0_wp, 0.0_wp, wp), &
                 cmplx(0.5_wp, 1.0_wp, wp), cmplx(2.0_wp, -0.5_wp, wp)], [N,NRHS])

    ! Test f77 interface
    AP_rf = AP
    B_rf = B
    call cspsv('U', N, NRHS, AP_rf, IPIV_rf, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 cspsv failed")
    call assert(any(IPIV_rf /= [(i, i=1,N)]), "reference did not pivot")

    ! Test mfi interface
    AP_mfi = AP
    B_mfi = B
    IPIV_mfi = 0
    call mfi_cspsv(AP_mfi, B_mfi, ipiv=IPIV_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(IPIV_mfi == IPIV_rf), "different results for mfi_cspsv")

    ! Generic entry, ipiv omitted
    AP_mfi = AP
    B_mfi = B
    call mfi_spsv(AP_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_spsv without ipiv")

    ! Lower triangle
    block
        complex(REAL32) :: AP_L(NP), AP_L_rf(NP), B_L(N,NRHS), B_L_rf(N,NRHS)
        ! Same matrix as the upper block, in lower packed storage
        AP_L = 0.0_wp
        AP_L(1) = 2.0_wp; AP_L(3) = 0.0_wp; AP_L(4) = 0.0_wp; AP_L(6) = 2.0_wp
        AP_L(2) = conjg(AP(2)); AP_L(5) = conjg(AP(5))
        AP_L_rf = AP_L
        B_L_rf = B
        call cspsv('L', N, NRHS, AP_L_rf, IPIV_rf, B_L_rf, N, info_rf)
        call assert(info_rf == 0, "f77 cspsv failed (uplo='L')")
        B_L = B
        call mfi_cspsv(AP_L, B_L, uplo='L', info=info_mfi)
        call assert(info_mfi == info_rf .and. &
                    all(abs(B_L - B_L_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(AP_L - AP_L_rf) < sqrt(epsilon(1.0_wp))), &
                    "uplo='L' results differ for mfi_cspsv")
    end block

    ! ldb > n is allowed because n comes from ap
    block
        complex(REAL32) :: B_big(5,NRHS), B_big_rf(5,NRHS)
        B_big = 0.0_wp
        B_big(1:N,:) = B
        B_big_rf = B_big
        AP_rf = AP
        call cspsv('U', N, NRHS, AP_rf, IPIV_rf, B_big_rf, 5, info_rf)
        call assert(info_rf == 0, "f77 cspsv failed (ldb>n)")
        AP_mfi = AP
        call mfi_cspsv(AP_mfi, B_big, info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(B_big - B_big_rf) < sqrt(epsilon(1.0_wp))), &
                    "ldb>n results differ for mfi_cspsv")
    end block

    ! ap between triangular numbers: n=3 and the extra element is ignored
    block
        complex(REAL32) :: AP_extra(NP+1), B_e(N,NRHS), B_e_rf(N,NRHS)
        AP_extra = -99.0_wp
        AP_extra(1:NP) = AP
        AP_rf = AP
        B_e_rf = B
        call cspsv('U', N, NRHS, AP_rf, IPIV_rf, B_e_rf, N, info_rf)
        B_e = B
        AP_extra(1:NP) = AP
        call mfi_cspsv(AP_extra, B_e, info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(B_e - B_e_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    abs(AP_extra(NP+1) - (-99.0_wp)) < sqrt(epsilon(1.0_wp)), &
                    "extra ap capacity mishandled by mfi_cspsv")
    end block

    ! oversized ap with a too-short b must be rejected
    block
        complex(REAL32) :: AP10(10), B3(N,NRHS)
        integer :: info0
        AP10 = 0.0_wp
        B3 = B
        call mfi_cspsv(AP10, B3, info=info0)
        call assert(info0 == -1001, "short b for oversized ap not rejected by mfi_cspsv")
    end block

    ! Singular matrix reports info > 0 (same as the reference)
    block
        complex(REAL32) :: AP_s(NP), AP_s_rf(NP), B_s(N,NRHS), B_s_rf(N,NRHS)
        integer :: IP_s(N)
        AP_s = 0.0_wp
        AP_s_rf = AP_s
        B_s_rf = B
        call cspsv('U', N, NRHS, AP_s_rf, IP_s, B_s_rf, N, info_rf)
        B_s = B
        call mfi_cspsv(AP_s, B_s, info=info_mfi)
        call assert(info_mfi == info_rf .and. info_mfi > 0, &
                    "singular packed matrix not reported by mfi_cspsv")
    end block

    ! Empty problems
    block
        complex(REAL32) :: AP0(0), B0(0,NRHS), B_N0(N,0)
        integer :: info0
        call mfi_cspsv(AP0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_cspsv")
        AP_mfi = AP
        call mfi_cspsv(AP_mfi, B_N0, info=info0)
        call assert(info0 == 0, "nrhs=0 should succeed for mfi_cspsv")
    end block

    ! Short buffers and invalid uplo must be rejected
    block
        complex(REAL32) :: B_bad(1,NRHS)
        integer :: IPIV_bad(1), info0
        B_bad = 0.0_wp
        IPIV_bad = 0
        AP_mfi = AP
        call mfi_cspsv(AP_mfi, B_mfi, ipiv=IPIV_bad, info=info0)
        call assert(info0 == -1001, "short ipiv not rejected by mfi_cspsv")
        call mfi_cspsv(AP_mfi, B_bad, info=info0)
        call assert(info0 == -1001, "short b not rejected by mfi_cspsv")
        call mfi_cspsv(AP_mfi, B_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_cspsv")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zspsv_gpu
    use f77_lapack, only: zspsv
    use mfi_blas
    use mfi_lapack, only: mfi_spsv, mfi_zspsv

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3, NP = N*(N+1)/2, NRHS = 2
    complex(REAL64) :: AP(NP), AP_rf(NP), AP_mfi(NP)
    complex(REAL64) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: IPIV_rf(N), IPIV_mfi(N), i
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Packed upper triangle of an indefinite matrix (Hermitian for complex types)
    AP = 0.0_wp
    AP(1) = 2.0_wp; AP(2) = cmplx(1.0_wp, 0.5_wp, wp); AP(3) = 0.0_wp
    AP(4) = 0.0_wp; AP(5) = cmplx(1.0_wp, -0.5_wp, wp); AP(6) = 2.0_wp
    B = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                 cmplx(3.0_wp, 0.5_wp, wp), cmplx(-1.0_wp, 0.0_wp, wp), &
                 cmplx(0.5_wp, 1.0_wp, wp), cmplx(2.0_wp, -0.5_wp, wp)], [N,NRHS])

    ! Test f77 interface
    AP_rf = AP
    B_rf = B
    call zspsv('U', N, NRHS, AP_rf, IPIV_rf, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 zspsv failed")
    call assert(any(IPIV_rf /= [(i, i=1,N)]), "reference did not pivot")

    ! Test mfi interface
    AP_mfi = AP
    B_mfi = B
    IPIV_mfi = 0
    call mfi_zspsv(AP_mfi, B_mfi, ipiv=IPIV_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(IPIV_mfi == IPIV_rf), "different results for mfi_zspsv")

    ! Generic entry, ipiv omitted
    AP_mfi = AP
    B_mfi = B
    call mfi_spsv(AP_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_spsv without ipiv")

    ! Lower triangle
    block
        complex(REAL64) :: AP_L(NP), AP_L_rf(NP), B_L(N,NRHS), B_L_rf(N,NRHS)
        ! Same matrix as the upper block, in lower packed storage
        AP_L = 0.0_wp
        AP_L(1) = 2.0_wp; AP_L(3) = 0.0_wp; AP_L(4) = 0.0_wp; AP_L(6) = 2.0_wp
        AP_L(2) = conjg(AP(2)); AP_L(5) = conjg(AP(5))
        AP_L_rf = AP_L
        B_L_rf = B
        call zspsv('L', N, NRHS, AP_L_rf, IPIV_rf, B_L_rf, N, info_rf)
        call assert(info_rf == 0, "f77 zspsv failed (uplo='L')")
        B_L = B
        call mfi_zspsv(AP_L, B_L, uplo='L', info=info_mfi)
        call assert(info_mfi == info_rf .and. &
                    all(abs(B_L - B_L_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(AP_L - AP_L_rf) < sqrt(epsilon(1.0_wp))), &
                    "uplo='L' results differ for mfi_zspsv")
    end block

    ! ldb > n is allowed because n comes from ap
    block
        complex(REAL64) :: B_big(5,NRHS), B_big_rf(5,NRHS)
        B_big = 0.0_wp
        B_big(1:N,:) = B
        B_big_rf = B_big
        AP_rf = AP
        call zspsv('U', N, NRHS, AP_rf, IPIV_rf, B_big_rf, 5, info_rf)
        call assert(info_rf == 0, "f77 zspsv failed (ldb>n)")
        AP_mfi = AP
        call mfi_zspsv(AP_mfi, B_big, info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(B_big - B_big_rf) < sqrt(epsilon(1.0_wp))), &
                    "ldb>n results differ for mfi_zspsv")
    end block

    ! ap between triangular numbers: n=3 and the extra element is ignored
    block
        complex(REAL64) :: AP_extra(NP+1), B_e(N,NRHS), B_e_rf(N,NRHS)
        AP_extra = -99.0_wp
        AP_extra(1:NP) = AP
        AP_rf = AP
        B_e_rf = B
        call zspsv('U', N, NRHS, AP_rf, IPIV_rf, B_e_rf, N, info_rf)
        B_e = B
        AP_extra(1:NP) = AP
        call mfi_zspsv(AP_extra, B_e, info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(B_e - B_e_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    abs(AP_extra(NP+1) - (-99.0_wp)) < sqrt(epsilon(1.0_wp)), &
                    "extra ap capacity mishandled by mfi_zspsv")
    end block

    ! oversized ap with a too-short b must be rejected
    block
        complex(REAL64) :: AP10(10), B3(N,NRHS)
        integer :: info0
        AP10 = 0.0_wp
        B3 = B
        call mfi_zspsv(AP10, B3, info=info0)
        call assert(info0 == -1001, "short b for oversized ap not rejected by mfi_zspsv")
    end block

    ! Singular matrix reports info > 0 (same as the reference)
    block
        complex(REAL64) :: AP_s(NP), AP_s_rf(NP), B_s(N,NRHS), B_s_rf(N,NRHS)
        integer :: IP_s(N)
        AP_s = 0.0_wp
        AP_s_rf = AP_s
        B_s_rf = B
        call zspsv('U', N, NRHS, AP_s_rf, IP_s, B_s_rf, N, info_rf)
        B_s = B
        call mfi_zspsv(AP_s, B_s, info=info_mfi)
        call assert(info_mfi == info_rf .and. info_mfi > 0, &
                    "singular packed matrix not reported by mfi_zspsv")
    end block

    ! Empty problems
    block
        complex(REAL64) :: AP0(0), B0(0,NRHS), B_N0(N,0)
        integer :: info0
        call mfi_zspsv(AP0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_zspsv")
        AP_mfi = AP
        call mfi_zspsv(AP_mfi, B_N0, info=info0)
        call assert(info0 == 0, "nrhs=0 should succeed for mfi_zspsv")
    end block

    ! Short buffers and invalid uplo must be rejected
    block
        complex(REAL64) :: B_bad(1,NRHS)
        integer :: IPIV_bad(1), info0
        B_bad = 0.0_wp
        IPIV_bad = 0
        AP_mfi = AP
        call mfi_zspsv(AP_mfi, B_mfi, ipiv=IPIV_bad, info=info0)
        call assert(info0 == -1001, "short ipiv not rejected by mfi_zspsv")
        call mfi_zspsv(AP_mfi, B_bad, info=info0)
        call assert(info0 == -1001, "short b not rejected by mfi_zspsv")
        call mfi_zspsv(AP_mfi, B_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_zspsv")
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


