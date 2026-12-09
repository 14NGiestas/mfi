  program test_ppsv_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sppsv, dppsv, cppsv, zppsv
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
 call test_sppsv_gpu 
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
        "testing [31ms[0m mfi_ppsv ([32mGPU[0m) against [31msppsv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dppsv_gpu 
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
        "testing [32md[0m mfi_ppsv ([32mGPU[0m) against [32mdppsv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cppsv_gpu 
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
        "testing [34mc[0m mfi_ppsv ([32mGPU[0m) against [34mcppsv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zppsv_gpu 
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
        "testing [33mz[0m mfi_ppsv ([32mGPU[0m) against [33mzppsv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sppsv_gpu
    use f77_lapack, only: sppsv
    use mfi_blas
    use mfi_lapack, only: mfi_ppsv, mfi_sppsv

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NP = N*(N+1)/2, NRHS = 2
    real(REAL32) :: AP(NP), AP_rf(NP), AP_mfi(NP)
    real(REAL32) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Packed upper triangle of a Hermitian SPD matrix (diagonal 4)
    AP = 0.0_wp
    AP(1) = 4.0_wp; AP(2) = -cmplx(1.0_wp, 0.5_wp, wp); AP(3) = 4.0_wp
    AP(4) = 0.0_wp; AP(5) = -cmplx(1.0_wp, -0.5_wp, wp); AP(6) = 4.0_wp
    AP(7) = 0.0_wp; AP(8) = 0.0_wp; AP(9) = -cmplx(1.0_wp, 0.5_wp, wp); AP(10) = 4.0_wp
    B = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                 cmplx(3.0_wp, 0.5_wp, wp), cmplx(4.0_wp, 0.0_wp, wp), &
                 cmplx(-1.0_wp, 0.0_wp, wp), cmplx(0.5_wp, 1.0_wp, wp), &
                 cmplx(2.0_wp, -0.5_wp, wp), cmplx(1.0_wp, 0.0_wp, wp)], [N,NRHS])

    ! Test f77 interface
    AP_rf = AP
    B_rf = B
    call sppsv('U', N, NRHS, AP_rf, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 sppsv failed")

    ! Test mfi interface
    AP_mfi = AP
    B_mfi = B
    call mfi_sppsv(AP_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_sppsv")

    ! Lower triangle via the generic entry point
    block
        real(REAL32) :: AP_L(NP), AP_L_rf(NP), B_L(N,NRHS), B_L_rf(N,NRHS)
        AP_L = 0.0_wp
        AP_L(1) = 4.0_wp; AP_L(2) = -cmplx(1.0_wp, -0.5_wp, wp)
        AP_L(3) = 0.0_wp; AP_L(4) = 0.0_wp
        AP_L(5) = 4.0_wp; AP_L(6) = -cmplx(1.0_wp, -0.5_wp, wp); AP_L(7) = 0.0_wp
        AP_L(8) = 4.0_wp; AP_L(9) = -cmplx(1.0_wp, -0.5_wp, wp); AP_L(10) = 4.0_wp
        AP_L_rf = AP_L
        B_L_rf = B
        call sppsv('L', N, NRHS, AP_L_rf, B_L_rf, N, info_rf)
        call assert(info_rf == 0, "f77 sppsv failed (uplo='L')")
        B_L = B
        call mfi_ppsv(AP_L, B_L, uplo='L', info=info_mfi)
        call assert(info_mfi == info_rf .and. &
                    all(abs(B_L - B_L_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(AP_L - AP_L_rf) < sqrt(epsilon(1.0_wp))), &
                    "uplo='L' results differ for mfi_ppsv")
    end block

    ! ldb > n is allowed because n comes from ap
    block
        real(REAL32) :: B_big(6,NRHS), B_big_rf(6,NRHS)
        B_big = 0.0_wp
        B_big(1:N,:) = B
        B_big_rf = B_big
        AP_rf = AP
        call sppsv('U', N, NRHS, AP_rf, B_big_rf, 6, info_rf)
        call assert(info_rf == 0, "f77 sppsv failed (ldb>n)")
        AP_mfi = AP
        call mfi_sppsv(AP_mfi, B_big, info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(B_big - B_big_rf) < sqrt(epsilon(1.0_wp))), &
                    "ldb>n results differ for mfi_sppsv")
    end block

    ! ap between triangular numbers: n=4 and the extra elements are ignored
    block
        real(REAL32) :: AP_extra(12), AP_extra_rf(NP), B_e(N,NRHS), B_e_rf(N,NRHS)
        AP_extra = -99.0_wp
        AP_extra(1:NP) = AP
        AP_extra_rf = AP
        B_e_rf = B
        call sppsv('U', N, NRHS, AP_extra_rf, B_e_rf, N, info_rf)
        call assert(info_rf == 0, "f77 sppsv failed (ap between triangular numbers)")
        B_e = B
        call mfi_sppsv(AP_extra, B_e, info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(B_e - B_e_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(AP_extra(11:12) - (-99.0_wp)) < sqrt(epsilon(1.0_wp))), &
                    "extra ap capacity mishandled by mfi_sppsv")
    end block

    ! oversized ap with a too-short b must be rejected (n comes from ap)
    block
        real(REAL32) :: AP15(15), B4(N,NRHS)
        integer :: info0
        AP15 = 0.0_wp
        B4 = B
        call mfi_sppsv(AP15, B4, info=info0)
        call assert(info0 == -1001, "short b for oversized ap not rejected by mfi_sppsv")
    end block

    ! Not positive definite reports info > 0 (same as the reference)
    block
        real(REAL32) :: AP_neg(NP), AP_neg_rf(NP), B_neg(N,NRHS), B_neg_rf(N,NRHS)
        AP_neg = 0.0_wp
        AP_neg(1) = -1.0_wp
        AP_neg_rf = AP_neg
        B_neg_rf = B
        call sppsv('U', N, NRHS, AP_neg_rf, B_neg_rf, N, info_rf)
        B_neg = B
        call mfi_sppsv(AP_neg, B_neg, info=info_mfi)
        call assert(info_mfi == info_rf .and. info_mfi > 0, &
                    "non-positive-definite packed matrix not reported by mfi_sppsv")
    end block

    ! Empty problems and rejected buffers
    block
        real(REAL32) :: AP0(0), B0(0,NRHS), B_N0(N,0), B_bad(1,NRHS)
        integer :: info0
        B_bad = 0.0_wp
        call mfi_sppsv(AP0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_sppsv")
        AP_mfi = AP
        call mfi_sppsv(AP_mfi, B_N0, info=info0)
        call assert(info0 == 0, "nrhs=0 should succeed for mfi_sppsv")
        call mfi_sppsv(AP_mfi, B_bad, info=info0)
        call assert(info0 == -1001, "short b not rejected by mfi_sppsv")
        call mfi_sppsv(AP_mfi, B_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_sppsv")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dppsv_gpu
    use f77_lapack, only: dppsv
    use mfi_blas
    use mfi_lapack, only: mfi_ppsv, mfi_dppsv

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NP = N*(N+1)/2, NRHS = 2
    real(REAL64) :: AP(NP), AP_rf(NP), AP_mfi(NP)
    real(REAL64) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Packed upper triangle of a Hermitian SPD matrix (diagonal 4)
    AP = 0.0_wp
    AP(1) = 4.0_wp; AP(2) = -cmplx(1.0_wp, 0.5_wp, wp); AP(3) = 4.0_wp
    AP(4) = 0.0_wp; AP(5) = -cmplx(1.0_wp, -0.5_wp, wp); AP(6) = 4.0_wp
    AP(7) = 0.0_wp; AP(8) = 0.0_wp; AP(9) = -cmplx(1.0_wp, 0.5_wp, wp); AP(10) = 4.0_wp
    B = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                 cmplx(3.0_wp, 0.5_wp, wp), cmplx(4.0_wp, 0.0_wp, wp), &
                 cmplx(-1.0_wp, 0.0_wp, wp), cmplx(0.5_wp, 1.0_wp, wp), &
                 cmplx(2.0_wp, -0.5_wp, wp), cmplx(1.0_wp, 0.0_wp, wp)], [N,NRHS])

    ! Test f77 interface
    AP_rf = AP
    B_rf = B
    call dppsv('U', N, NRHS, AP_rf, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 dppsv failed")

    ! Test mfi interface
    AP_mfi = AP
    B_mfi = B
    call mfi_dppsv(AP_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dppsv")

    ! Lower triangle via the generic entry point
    block
        real(REAL64) :: AP_L(NP), AP_L_rf(NP), B_L(N,NRHS), B_L_rf(N,NRHS)
        AP_L = 0.0_wp
        AP_L(1) = 4.0_wp; AP_L(2) = -cmplx(1.0_wp, -0.5_wp, wp)
        AP_L(3) = 0.0_wp; AP_L(4) = 0.0_wp
        AP_L(5) = 4.0_wp; AP_L(6) = -cmplx(1.0_wp, -0.5_wp, wp); AP_L(7) = 0.0_wp
        AP_L(8) = 4.0_wp; AP_L(9) = -cmplx(1.0_wp, -0.5_wp, wp); AP_L(10) = 4.0_wp
        AP_L_rf = AP_L
        B_L_rf = B
        call dppsv('L', N, NRHS, AP_L_rf, B_L_rf, N, info_rf)
        call assert(info_rf == 0, "f77 dppsv failed (uplo='L')")
        B_L = B
        call mfi_ppsv(AP_L, B_L, uplo='L', info=info_mfi)
        call assert(info_mfi == info_rf .and. &
                    all(abs(B_L - B_L_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(AP_L - AP_L_rf) < sqrt(epsilon(1.0_wp))), &
                    "uplo='L' results differ for mfi_ppsv")
    end block

    ! ldb > n is allowed because n comes from ap
    block
        real(REAL64) :: B_big(6,NRHS), B_big_rf(6,NRHS)
        B_big = 0.0_wp
        B_big(1:N,:) = B
        B_big_rf = B_big
        AP_rf = AP
        call dppsv('U', N, NRHS, AP_rf, B_big_rf, 6, info_rf)
        call assert(info_rf == 0, "f77 dppsv failed (ldb>n)")
        AP_mfi = AP
        call mfi_dppsv(AP_mfi, B_big, info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(B_big - B_big_rf) < sqrt(epsilon(1.0_wp))), &
                    "ldb>n results differ for mfi_dppsv")
    end block

    ! ap between triangular numbers: n=4 and the extra elements are ignored
    block
        real(REAL64) :: AP_extra(12), AP_extra_rf(NP), B_e(N,NRHS), B_e_rf(N,NRHS)
        AP_extra = -99.0_wp
        AP_extra(1:NP) = AP
        AP_extra_rf = AP
        B_e_rf = B
        call dppsv('U', N, NRHS, AP_extra_rf, B_e_rf, N, info_rf)
        call assert(info_rf == 0, "f77 dppsv failed (ap between triangular numbers)")
        B_e = B
        call mfi_dppsv(AP_extra, B_e, info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(B_e - B_e_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(AP_extra(11:12) - (-99.0_wp)) < sqrt(epsilon(1.0_wp))), &
                    "extra ap capacity mishandled by mfi_dppsv")
    end block

    ! oversized ap with a too-short b must be rejected (n comes from ap)
    block
        real(REAL64) :: AP15(15), B4(N,NRHS)
        integer :: info0
        AP15 = 0.0_wp
        B4 = B
        call mfi_dppsv(AP15, B4, info=info0)
        call assert(info0 == -1001, "short b for oversized ap not rejected by mfi_dppsv")
    end block

    ! Not positive definite reports info > 0 (same as the reference)
    block
        real(REAL64) :: AP_neg(NP), AP_neg_rf(NP), B_neg(N,NRHS), B_neg_rf(N,NRHS)
        AP_neg = 0.0_wp
        AP_neg(1) = -1.0_wp
        AP_neg_rf = AP_neg
        B_neg_rf = B
        call dppsv('U', N, NRHS, AP_neg_rf, B_neg_rf, N, info_rf)
        B_neg = B
        call mfi_dppsv(AP_neg, B_neg, info=info_mfi)
        call assert(info_mfi == info_rf .and. info_mfi > 0, &
                    "non-positive-definite packed matrix not reported by mfi_dppsv")
    end block

    ! Empty problems and rejected buffers
    block
        real(REAL64) :: AP0(0), B0(0,NRHS), B_N0(N,0), B_bad(1,NRHS)
        integer :: info0
        B_bad = 0.0_wp
        call mfi_dppsv(AP0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_dppsv")
        AP_mfi = AP
        call mfi_dppsv(AP_mfi, B_N0, info=info0)
        call assert(info0 == 0, "nrhs=0 should succeed for mfi_dppsv")
        call mfi_dppsv(AP_mfi, B_bad, info=info0)
        call assert(info0 == -1001, "short b not rejected by mfi_dppsv")
        call mfi_dppsv(AP_mfi, B_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_dppsv")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_cppsv_gpu
    use f77_lapack, only: cppsv
    use mfi_blas
    use mfi_lapack, only: mfi_ppsv, mfi_cppsv

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NP = N*(N+1)/2, NRHS = 2
    complex(REAL32) :: AP(NP), AP_rf(NP), AP_mfi(NP)
    complex(REAL32) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Packed upper triangle of a Hermitian SPD matrix (diagonal 4)
    AP = 0.0_wp
    AP(1) = 4.0_wp; AP(2) = -cmplx(1.0_wp, 0.5_wp, wp); AP(3) = 4.0_wp
    AP(4) = 0.0_wp; AP(5) = -cmplx(1.0_wp, -0.5_wp, wp); AP(6) = 4.0_wp
    AP(7) = 0.0_wp; AP(8) = 0.0_wp; AP(9) = -cmplx(1.0_wp, 0.5_wp, wp); AP(10) = 4.0_wp
    B = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                 cmplx(3.0_wp, 0.5_wp, wp), cmplx(4.0_wp, 0.0_wp, wp), &
                 cmplx(-1.0_wp, 0.0_wp, wp), cmplx(0.5_wp, 1.0_wp, wp), &
                 cmplx(2.0_wp, -0.5_wp, wp), cmplx(1.0_wp, 0.0_wp, wp)], [N,NRHS])

    ! Test f77 interface
    AP_rf = AP
    B_rf = B
    call cppsv('U', N, NRHS, AP_rf, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 cppsv failed")

    ! Test mfi interface
    AP_mfi = AP
    B_mfi = B
    call mfi_cppsv(AP_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_cppsv")

    ! Lower triangle via the generic entry point
    block
        complex(REAL32) :: AP_L(NP), AP_L_rf(NP), B_L(N,NRHS), B_L_rf(N,NRHS)
        AP_L = 0.0_wp
        AP_L(1) = 4.0_wp; AP_L(2) = -cmplx(1.0_wp, -0.5_wp, wp)
        AP_L(3) = 0.0_wp; AP_L(4) = 0.0_wp
        AP_L(5) = 4.0_wp; AP_L(6) = -cmplx(1.0_wp, -0.5_wp, wp); AP_L(7) = 0.0_wp
        AP_L(8) = 4.0_wp; AP_L(9) = -cmplx(1.0_wp, -0.5_wp, wp); AP_L(10) = 4.0_wp
        AP_L_rf = AP_L
        B_L_rf = B
        call cppsv('L', N, NRHS, AP_L_rf, B_L_rf, N, info_rf)
        call assert(info_rf == 0, "f77 cppsv failed (uplo='L')")
        B_L = B
        call mfi_ppsv(AP_L, B_L, uplo='L', info=info_mfi)
        call assert(info_mfi == info_rf .and. &
                    all(abs(B_L - B_L_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(AP_L - AP_L_rf) < sqrt(epsilon(1.0_wp))), &
                    "uplo='L' results differ for mfi_ppsv")
    end block

    ! ldb > n is allowed because n comes from ap
    block
        complex(REAL32) :: B_big(6,NRHS), B_big_rf(6,NRHS)
        B_big = 0.0_wp
        B_big(1:N,:) = B
        B_big_rf = B_big
        AP_rf = AP
        call cppsv('U', N, NRHS, AP_rf, B_big_rf, 6, info_rf)
        call assert(info_rf == 0, "f77 cppsv failed (ldb>n)")
        AP_mfi = AP
        call mfi_cppsv(AP_mfi, B_big, info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(B_big - B_big_rf) < sqrt(epsilon(1.0_wp))), &
                    "ldb>n results differ for mfi_cppsv")
    end block

    ! ap between triangular numbers: n=4 and the extra elements are ignored
    block
        complex(REAL32) :: AP_extra(12), AP_extra_rf(NP), B_e(N,NRHS), B_e_rf(N,NRHS)
        AP_extra = -99.0_wp
        AP_extra(1:NP) = AP
        AP_extra_rf = AP
        B_e_rf = B
        call cppsv('U', N, NRHS, AP_extra_rf, B_e_rf, N, info_rf)
        call assert(info_rf == 0, "f77 cppsv failed (ap between triangular numbers)")
        B_e = B
        call mfi_cppsv(AP_extra, B_e, info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(B_e - B_e_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(AP_extra(11:12) - (-99.0_wp)) < sqrt(epsilon(1.0_wp))), &
                    "extra ap capacity mishandled by mfi_cppsv")
    end block

    ! oversized ap with a too-short b must be rejected (n comes from ap)
    block
        complex(REAL32) :: AP15(15), B4(N,NRHS)
        integer :: info0
        AP15 = 0.0_wp
        B4 = B
        call mfi_cppsv(AP15, B4, info=info0)
        call assert(info0 == -1001, "short b for oversized ap not rejected by mfi_cppsv")
    end block

    ! Not positive definite reports info > 0 (same as the reference)
    block
        complex(REAL32) :: AP_neg(NP), AP_neg_rf(NP), B_neg(N,NRHS), B_neg_rf(N,NRHS)
        AP_neg = 0.0_wp
        AP_neg(1) = -1.0_wp
        AP_neg_rf = AP_neg
        B_neg_rf = B
        call cppsv('U', N, NRHS, AP_neg_rf, B_neg_rf, N, info_rf)
        B_neg = B
        call mfi_cppsv(AP_neg, B_neg, info=info_mfi)
        call assert(info_mfi == info_rf .and. info_mfi > 0, &
                    "non-positive-definite packed matrix not reported by mfi_cppsv")
    end block

    ! Empty problems and rejected buffers
    block
        complex(REAL32) :: AP0(0), B0(0,NRHS), B_N0(N,0), B_bad(1,NRHS)
        integer :: info0
        B_bad = 0.0_wp
        call mfi_cppsv(AP0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_cppsv")
        AP_mfi = AP
        call mfi_cppsv(AP_mfi, B_N0, info=info0)
        call assert(info0 == 0, "nrhs=0 should succeed for mfi_cppsv")
        call mfi_cppsv(AP_mfi, B_bad, info=info0)
        call assert(info0 == -1001, "short b not rejected by mfi_cppsv")
        call mfi_cppsv(AP_mfi, B_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_cppsv")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zppsv_gpu
    use f77_lapack, only: zppsv
    use mfi_blas
    use mfi_lapack, only: mfi_ppsv, mfi_zppsv

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NP = N*(N+1)/2, NRHS = 2
    complex(REAL64) :: AP(NP), AP_rf(NP), AP_mfi(NP)
    complex(REAL64) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Packed upper triangle of a Hermitian SPD matrix (diagonal 4)
    AP = 0.0_wp
    AP(1) = 4.0_wp; AP(2) = -cmplx(1.0_wp, 0.5_wp, wp); AP(3) = 4.0_wp
    AP(4) = 0.0_wp; AP(5) = -cmplx(1.0_wp, -0.5_wp, wp); AP(6) = 4.0_wp
    AP(7) = 0.0_wp; AP(8) = 0.0_wp; AP(9) = -cmplx(1.0_wp, 0.5_wp, wp); AP(10) = 4.0_wp
    B = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                 cmplx(3.0_wp, 0.5_wp, wp), cmplx(4.0_wp, 0.0_wp, wp), &
                 cmplx(-1.0_wp, 0.0_wp, wp), cmplx(0.5_wp, 1.0_wp, wp), &
                 cmplx(2.0_wp, -0.5_wp, wp), cmplx(1.0_wp, 0.0_wp, wp)], [N,NRHS])

    ! Test f77 interface
    AP_rf = AP
    B_rf = B
    call zppsv('U', N, NRHS, AP_rf, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 zppsv failed")

    ! Test mfi interface
    AP_mfi = AP
    B_mfi = B
    call mfi_zppsv(AP_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_zppsv")

    ! Lower triangle via the generic entry point
    block
        complex(REAL64) :: AP_L(NP), AP_L_rf(NP), B_L(N,NRHS), B_L_rf(N,NRHS)
        AP_L = 0.0_wp
        AP_L(1) = 4.0_wp; AP_L(2) = -cmplx(1.0_wp, -0.5_wp, wp)
        AP_L(3) = 0.0_wp; AP_L(4) = 0.0_wp
        AP_L(5) = 4.0_wp; AP_L(6) = -cmplx(1.0_wp, -0.5_wp, wp); AP_L(7) = 0.0_wp
        AP_L(8) = 4.0_wp; AP_L(9) = -cmplx(1.0_wp, -0.5_wp, wp); AP_L(10) = 4.0_wp
        AP_L_rf = AP_L
        B_L_rf = B
        call zppsv('L', N, NRHS, AP_L_rf, B_L_rf, N, info_rf)
        call assert(info_rf == 0, "f77 zppsv failed (uplo='L')")
        B_L = B
        call mfi_ppsv(AP_L, B_L, uplo='L', info=info_mfi)
        call assert(info_mfi == info_rf .and. &
                    all(abs(B_L - B_L_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(AP_L - AP_L_rf) < sqrt(epsilon(1.0_wp))), &
                    "uplo='L' results differ for mfi_ppsv")
    end block

    ! ldb > n is allowed because n comes from ap
    block
        complex(REAL64) :: B_big(6,NRHS), B_big_rf(6,NRHS)
        B_big = 0.0_wp
        B_big(1:N,:) = B
        B_big_rf = B_big
        AP_rf = AP
        call zppsv('U', N, NRHS, AP_rf, B_big_rf, 6, info_rf)
        call assert(info_rf == 0, "f77 zppsv failed (ldb>n)")
        AP_mfi = AP
        call mfi_zppsv(AP_mfi, B_big, info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(B_big - B_big_rf) < sqrt(epsilon(1.0_wp))), &
                    "ldb>n results differ for mfi_zppsv")
    end block

    ! ap between triangular numbers: n=4 and the extra elements are ignored
    block
        complex(REAL64) :: AP_extra(12), AP_extra_rf(NP), B_e(N,NRHS), B_e_rf(N,NRHS)
        AP_extra = -99.0_wp
        AP_extra(1:NP) = AP
        AP_extra_rf = AP
        B_e_rf = B
        call zppsv('U', N, NRHS, AP_extra_rf, B_e_rf, N, info_rf)
        call assert(info_rf == 0, "f77 zppsv failed (ap between triangular numbers)")
        B_e = B
        call mfi_zppsv(AP_extra, B_e, info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(B_e - B_e_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(AP_extra(11:12) - (-99.0_wp)) < sqrt(epsilon(1.0_wp))), &
                    "extra ap capacity mishandled by mfi_zppsv")
    end block

    ! oversized ap with a too-short b must be rejected (n comes from ap)
    block
        complex(REAL64) :: AP15(15), B4(N,NRHS)
        integer :: info0
        AP15 = 0.0_wp
        B4 = B
        call mfi_zppsv(AP15, B4, info=info0)
        call assert(info0 == -1001, "short b for oversized ap not rejected by mfi_zppsv")
    end block

    ! Not positive definite reports info > 0 (same as the reference)
    block
        complex(REAL64) :: AP_neg(NP), AP_neg_rf(NP), B_neg(N,NRHS), B_neg_rf(N,NRHS)
        AP_neg = 0.0_wp
        AP_neg(1) = -1.0_wp
        AP_neg_rf = AP_neg
        B_neg_rf = B
        call zppsv('U', N, NRHS, AP_neg_rf, B_neg_rf, N, info_rf)
        B_neg = B
        call mfi_zppsv(AP_neg, B_neg, info=info_mfi)
        call assert(info_mfi == info_rf .and. info_mfi > 0, &
                    "non-positive-definite packed matrix not reported by mfi_zppsv")
    end block

    ! Empty problems and rejected buffers
    block
        complex(REAL64) :: AP0(0), B0(0,NRHS), B_N0(N,0), B_bad(1,NRHS)
        integer :: info0
        B_bad = 0.0_wp
        call mfi_zppsv(AP0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_zppsv")
        AP_mfi = AP
        call mfi_zppsv(AP_mfi, B_N0, info=info0)
        call assert(info0 == 0, "nrhs=0 should succeed for mfi_zppsv")
        call mfi_zppsv(AP_mfi, B_bad, info=info0)
        call assert(info0 == -1001, "short b not rejected by mfi_zppsv")
        call mfi_zppsv(AP_mfi, B_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_zppsv")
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


