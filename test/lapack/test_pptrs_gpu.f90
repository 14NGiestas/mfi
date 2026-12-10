  program test_pptrs_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: spptrs, dpptrs, cpptrs, zpptrs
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
 call test_spptrs_gpu 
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
        "testing [31ms[0m mfi_pptrs ([32mGPU[0m) against [31mspptrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dpptrs_gpu 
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
        "testing [32md[0m mfi_pptrs ([32mGPU[0m) against [32mdpptrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cpptrs_gpu 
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
        "testing [34mc[0m mfi_pptrs ([32mGPU[0m) against [34mcpptrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zpptrs_gpu 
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
        "testing [33mz[0m mfi_pptrs ([32mGPU[0m) against [33mzpptrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_spptrs_gpu
    use f77_lapack, only: spptrs, sppsv
    use mfi_blas
    use mfi_lapack, only: mfi_pptrs, mfi_spptrs

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NP = N*(N+1)/2, NRHS = 2
    real(REAL32) :: AP(NP), AP_f(NP), AP_save(NP)
    real(REAL32) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! Packed upper triangle of the SPD matrix (diagonal 4, Hermitian off-diagonals -1-/+0.5i)
    AP = 0.0_wp
    AP(1) = 4.0_wp; AP(2) = -cmplx(1.0_wp, 0.5_wp, wp); AP(3) = 4.0_wp
    AP(4) = 0.0_wp; AP(5) = -cmplx(1.0_wp, -0.5_wp, wp); AP(6) = 4.0_wp
    AP(7) = 0.0_wp; AP(8) = 0.0_wp; AP(9) = -cmplx(1.0_wp, 0.5_wp, wp); AP(10) = 4.0_wp
    B = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                 cmplx(3.0_wp, 0.5_wp, wp), cmplx(4.0_wp, 0.0_wp, wp), &
                 cmplx(-1.0_wp, 0.0_wp, wp), cmplx(0.5_wp, 1.0_wp, wp), &
                 cmplx(2.0_wp, -0.5_wp, wp), cmplx(1.0_wp, 0.0_wp, wp)], [N,NRHS])

    ! Factorize with the f77 driver, then solve with the reference
    AP_f = AP
    B_rf = B
    call sppsv('U', N, NRHS, AP_f, B_rf, N, info)
    call assert(info == 0, "f77 sppsv failed")
    B_rf = B
    call spptrs('U', N, NRHS, AP_f, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 spptrs failed")

    ! MFI solve with the same factors; the factors must not be modified
    B_mfi = B
    AP_save = AP_f
    call mfi_spptrs(AP_f, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(AP_f == AP_save), "different results for mfi_spptrs")

    ! Generic entry, lower triangle (factor first)
    block
        real(REAL32) :: AP_L(NP), B_L(N,NRHS), B_L_rf(N,NRHS)
        AP_L = 0.0_wp
        AP_L(1) = 4.0_wp; AP_L(2) = -cmplx(1.0_wp, -0.5_wp, wp)
        AP_L(3) = 0.0_wp; AP_L(4) = 0.0_wp
        AP_L(5) = 4.0_wp; AP_L(6) = -cmplx(1.0_wp, -0.5_wp, wp); AP_L(7) = 0.0_wp
        AP_L(8) = 4.0_wp; AP_L(9) = -cmplx(1.0_wp, -0.5_wp, wp); AP_L(10) = 4.0_wp
        B_L_rf = B
        call sppsv('L', N, NRHS, AP_L, B_L_rf, N, info)
        call assert(info == 0, "f77 sppsv failed (uplo='L')")
        B_L_rf = B
        call spptrs('L', N, NRHS, AP_L, B_L_rf, N, info_rf)
        call assert(info_rf == 0, "f77 spptrs failed (uplo='L')")
        B_L = B
        call mfi_pptrs(AP_L, B_L, uplo='L', info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(B_L - B_L_rf) < sqrt(epsilon(1.0_wp))), &
                    "uplo='L' results differ for mfi_pptrs")
    end block

    ! ldb > n and extra ap capacity
    block
        real(REAL32) :: B_big(6,NRHS), AP_extra(NP+1)
        integer :: info0
        B_big = -999.0_wp
        B_big(1:N,:) = B
        AP_extra = -99.0_wp
        AP_extra(1:NP) = AP_f
        call mfi_spptrs(AP_extra, B_big, info=info0)
        call assert(info0 == 0 .and. &
            all(abs(B_big(1:N,:) - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
            all(B_big(N+1:,:) == -999.0_wp) .and. &
            abs(AP_extra(NP+1) - (-99.0_wp)) < sqrt(epsilon(1.0_wp)), &
            "ldb>n or extra ap mishandled by mfi_spptrs")
    end block

    ! n=0 and nrhs=0
    block
        real(REAL32) :: AP0(0), B0(0,NRHS), B_N0(N,0)
        integer :: info0
        call mfi_spptrs(AP0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_spptrs")
        call mfi_spptrs(AP_f, B_N0, info=info0)
        call assert(info0 == 0, "nrhs=0 should succeed for mfi_spptrs")
    end block

    ! Singular factors: ?pptrs does not flag them (it returns non-finite
    ! results), so only require agreement with the reference.
    block
        real(REAL32) :: AP_s(NP), B_s(N,NRHS)
        integer :: info_s, info_s_rf
        AP_s = 0.0_wp
        B_s = B
        call spptrs('U', N, NRHS, AP_s, B_s, N, info_s_rf)
        B_s = B
        call mfi_spptrs(AP_s, B_s, info=info_s)
        call assert(info_s == info_s_rf .and. info_s == 0, &
            "singular-factor info differs for mfi_spptrs")
    end block

    ! Short b and invalid uplo must be rejected
    block
        real(REAL32) :: B_bad(1,NRHS)
        integer :: info0
        B_bad = 0.0_wp
        call mfi_spptrs(AP_f, B_bad, info=info0)
        call assert(info0 == -1001, "short b not rejected by mfi_spptrs")
        call mfi_spptrs(AP_f, B_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_spptrs")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dpptrs_gpu
    use f77_lapack, only: dpptrs, dppsv
    use mfi_blas
    use mfi_lapack, only: mfi_pptrs, mfi_dpptrs

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NP = N*(N+1)/2, NRHS = 2
    real(REAL64) :: AP(NP), AP_f(NP), AP_save(NP)
    real(REAL64) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! Packed upper triangle of the SPD matrix (diagonal 4, Hermitian off-diagonals -1-/+0.5i)
    AP = 0.0_wp
    AP(1) = 4.0_wp; AP(2) = -cmplx(1.0_wp, 0.5_wp, wp); AP(3) = 4.0_wp
    AP(4) = 0.0_wp; AP(5) = -cmplx(1.0_wp, -0.5_wp, wp); AP(6) = 4.0_wp
    AP(7) = 0.0_wp; AP(8) = 0.0_wp; AP(9) = -cmplx(1.0_wp, 0.5_wp, wp); AP(10) = 4.0_wp
    B = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                 cmplx(3.0_wp, 0.5_wp, wp), cmplx(4.0_wp, 0.0_wp, wp), &
                 cmplx(-1.0_wp, 0.0_wp, wp), cmplx(0.5_wp, 1.0_wp, wp), &
                 cmplx(2.0_wp, -0.5_wp, wp), cmplx(1.0_wp, 0.0_wp, wp)], [N,NRHS])

    ! Factorize with the f77 driver, then solve with the reference
    AP_f = AP
    B_rf = B
    call dppsv('U', N, NRHS, AP_f, B_rf, N, info)
    call assert(info == 0, "f77 dppsv failed")
    B_rf = B
    call dpptrs('U', N, NRHS, AP_f, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 dpptrs failed")

    ! MFI solve with the same factors; the factors must not be modified
    B_mfi = B
    AP_save = AP_f
    call mfi_dpptrs(AP_f, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(AP_f == AP_save), "different results for mfi_dpptrs")

    ! Generic entry, lower triangle (factor first)
    block
        real(REAL64) :: AP_L(NP), B_L(N,NRHS), B_L_rf(N,NRHS)
        AP_L = 0.0_wp
        AP_L(1) = 4.0_wp; AP_L(2) = -cmplx(1.0_wp, -0.5_wp, wp)
        AP_L(3) = 0.0_wp; AP_L(4) = 0.0_wp
        AP_L(5) = 4.0_wp; AP_L(6) = -cmplx(1.0_wp, -0.5_wp, wp); AP_L(7) = 0.0_wp
        AP_L(8) = 4.0_wp; AP_L(9) = -cmplx(1.0_wp, -0.5_wp, wp); AP_L(10) = 4.0_wp
        B_L_rf = B
        call dppsv('L', N, NRHS, AP_L, B_L_rf, N, info)
        call assert(info == 0, "f77 dppsv failed (uplo='L')")
        B_L_rf = B
        call dpptrs('L', N, NRHS, AP_L, B_L_rf, N, info_rf)
        call assert(info_rf == 0, "f77 dpptrs failed (uplo='L')")
        B_L = B
        call mfi_pptrs(AP_L, B_L, uplo='L', info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(B_L - B_L_rf) < sqrt(epsilon(1.0_wp))), &
                    "uplo='L' results differ for mfi_pptrs")
    end block

    ! ldb > n and extra ap capacity
    block
        real(REAL64) :: B_big(6,NRHS), AP_extra(NP+1)
        integer :: info0
        B_big = -999.0_wp
        B_big(1:N,:) = B
        AP_extra = -99.0_wp
        AP_extra(1:NP) = AP_f
        call mfi_dpptrs(AP_extra, B_big, info=info0)
        call assert(info0 == 0 .and. &
            all(abs(B_big(1:N,:) - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
            all(B_big(N+1:,:) == -999.0_wp) .and. &
            abs(AP_extra(NP+1) - (-99.0_wp)) < sqrt(epsilon(1.0_wp)), &
            "ldb>n or extra ap mishandled by mfi_dpptrs")
    end block

    ! n=0 and nrhs=0
    block
        real(REAL64) :: AP0(0), B0(0,NRHS), B_N0(N,0)
        integer :: info0
        call mfi_dpptrs(AP0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_dpptrs")
        call mfi_dpptrs(AP_f, B_N0, info=info0)
        call assert(info0 == 0, "nrhs=0 should succeed for mfi_dpptrs")
    end block

    ! Singular factors: ?pptrs does not flag them (it returns non-finite
    ! results), so only require agreement with the reference.
    block
        real(REAL64) :: AP_s(NP), B_s(N,NRHS)
        integer :: info_s, info_s_rf
        AP_s = 0.0_wp
        B_s = B
        call dpptrs('U', N, NRHS, AP_s, B_s, N, info_s_rf)
        B_s = B
        call mfi_dpptrs(AP_s, B_s, info=info_s)
        call assert(info_s == info_s_rf .and. info_s == 0, &
            "singular-factor info differs for mfi_dpptrs")
    end block

    ! Short b and invalid uplo must be rejected
    block
        real(REAL64) :: B_bad(1,NRHS)
        integer :: info0
        B_bad = 0.0_wp
        call mfi_dpptrs(AP_f, B_bad, info=info0)
        call assert(info0 == -1001, "short b not rejected by mfi_dpptrs")
        call mfi_dpptrs(AP_f, B_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_dpptrs")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_cpptrs_gpu
    use f77_lapack, only: cpptrs, cppsv
    use mfi_blas
    use mfi_lapack, only: mfi_pptrs, mfi_cpptrs

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NP = N*(N+1)/2, NRHS = 2
    complex(REAL32) :: AP(NP), AP_f(NP), AP_save(NP)
    complex(REAL32) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! Packed upper triangle of the SPD matrix (diagonal 4, Hermitian off-diagonals -1-/+0.5i)
    AP = 0.0_wp
    AP(1) = 4.0_wp; AP(2) = -cmplx(1.0_wp, 0.5_wp, wp); AP(3) = 4.0_wp
    AP(4) = 0.0_wp; AP(5) = -cmplx(1.0_wp, -0.5_wp, wp); AP(6) = 4.0_wp
    AP(7) = 0.0_wp; AP(8) = 0.0_wp; AP(9) = -cmplx(1.0_wp, 0.5_wp, wp); AP(10) = 4.0_wp
    B = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                 cmplx(3.0_wp, 0.5_wp, wp), cmplx(4.0_wp, 0.0_wp, wp), &
                 cmplx(-1.0_wp, 0.0_wp, wp), cmplx(0.5_wp, 1.0_wp, wp), &
                 cmplx(2.0_wp, -0.5_wp, wp), cmplx(1.0_wp, 0.0_wp, wp)], [N,NRHS])

    ! Factorize with the f77 driver, then solve with the reference
    AP_f = AP
    B_rf = B
    call cppsv('U', N, NRHS, AP_f, B_rf, N, info)
    call assert(info == 0, "f77 cppsv failed")
    B_rf = B
    call cpptrs('U', N, NRHS, AP_f, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 cpptrs failed")

    ! MFI solve with the same factors; the factors must not be modified
    B_mfi = B
    AP_save = AP_f
    call mfi_cpptrs(AP_f, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(AP_f == AP_save), "different results for mfi_cpptrs")

    ! Generic entry, lower triangle (factor first)
    block
        complex(REAL32) :: AP_L(NP), B_L(N,NRHS), B_L_rf(N,NRHS)
        AP_L = 0.0_wp
        AP_L(1) = 4.0_wp; AP_L(2) = -cmplx(1.0_wp, -0.5_wp, wp)
        AP_L(3) = 0.0_wp; AP_L(4) = 0.0_wp
        AP_L(5) = 4.0_wp; AP_L(6) = -cmplx(1.0_wp, -0.5_wp, wp); AP_L(7) = 0.0_wp
        AP_L(8) = 4.0_wp; AP_L(9) = -cmplx(1.0_wp, -0.5_wp, wp); AP_L(10) = 4.0_wp
        B_L_rf = B
        call cppsv('L', N, NRHS, AP_L, B_L_rf, N, info)
        call assert(info == 0, "f77 cppsv failed (uplo='L')")
        B_L_rf = B
        call cpptrs('L', N, NRHS, AP_L, B_L_rf, N, info_rf)
        call assert(info_rf == 0, "f77 cpptrs failed (uplo='L')")
        B_L = B
        call mfi_pptrs(AP_L, B_L, uplo='L', info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(B_L - B_L_rf) < sqrt(epsilon(1.0_wp))), &
                    "uplo='L' results differ for mfi_pptrs")
    end block

    ! ldb > n and extra ap capacity
    block
        complex(REAL32) :: B_big(6,NRHS), AP_extra(NP+1)
        integer :: info0
        B_big = -999.0_wp
        B_big(1:N,:) = B
        AP_extra = -99.0_wp
        AP_extra(1:NP) = AP_f
        call mfi_cpptrs(AP_extra, B_big, info=info0)
        call assert(info0 == 0 .and. &
            all(abs(B_big(1:N,:) - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
            all(B_big(N+1:,:) == -999.0_wp) .and. &
            abs(AP_extra(NP+1) - (-99.0_wp)) < sqrt(epsilon(1.0_wp)), &
            "ldb>n or extra ap mishandled by mfi_cpptrs")
    end block

    ! n=0 and nrhs=0
    block
        complex(REAL32) :: AP0(0), B0(0,NRHS), B_N0(N,0)
        integer :: info0
        call mfi_cpptrs(AP0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_cpptrs")
        call mfi_cpptrs(AP_f, B_N0, info=info0)
        call assert(info0 == 0, "nrhs=0 should succeed for mfi_cpptrs")
    end block

    ! Singular factors: ?pptrs does not flag them (it returns non-finite
    ! results), so only require agreement with the reference.
    block
        complex(REAL32) :: AP_s(NP), B_s(N,NRHS)
        integer :: info_s, info_s_rf
        AP_s = 0.0_wp
        B_s = B
        call cpptrs('U', N, NRHS, AP_s, B_s, N, info_s_rf)
        B_s = B
        call mfi_cpptrs(AP_s, B_s, info=info_s)
        call assert(info_s == info_s_rf .and. info_s == 0, &
            "singular-factor info differs for mfi_cpptrs")
    end block

    ! Short b and invalid uplo must be rejected
    block
        complex(REAL32) :: B_bad(1,NRHS)
        integer :: info0
        B_bad = 0.0_wp
        call mfi_cpptrs(AP_f, B_bad, info=info0)
        call assert(info0 == -1001, "short b not rejected by mfi_cpptrs")
        call mfi_cpptrs(AP_f, B_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_cpptrs")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zpptrs_gpu
    use f77_lapack, only: zpptrs, zppsv
    use mfi_blas
    use mfi_lapack, only: mfi_pptrs, mfi_zpptrs

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NP = N*(N+1)/2, NRHS = 2
    complex(REAL64) :: AP(NP), AP_f(NP), AP_save(NP)
    complex(REAL64) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! Packed upper triangle of the SPD matrix (diagonal 4, Hermitian off-diagonals -1-/+0.5i)
    AP = 0.0_wp
    AP(1) = 4.0_wp; AP(2) = -cmplx(1.0_wp, 0.5_wp, wp); AP(3) = 4.0_wp
    AP(4) = 0.0_wp; AP(5) = -cmplx(1.0_wp, -0.5_wp, wp); AP(6) = 4.0_wp
    AP(7) = 0.0_wp; AP(8) = 0.0_wp; AP(9) = -cmplx(1.0_wp, 0.5_wp, wp); AP(10) = 4.0_wp
    B = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                 cmplx(3.0_wp, 0.5_wp, wp), cmplx(4.0_wp, 0.0_wp, wp), &
                 cmplx(-1.0_wp, 0.0_wp, wp), cmplx(0.5_wp, 1.0_wp, wp), &
                 cmplx(2.0_wp, -0.5_wp, wp), cmplx(1.0_wp, 0.0_wp, wp)], [N,NRHS])

    ! Factorize with the f77 driver, then solve with the reference
    AP_f = AP
    B_rf = B
    call zppsv('U', N, NRHS, AP_f, B_rf, N, info)
    call assert(info == 0, "f77 zppsv failed")
    B_rf = B
    call zpptrs('U', N, NRHS, AP_f, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 zpptrs failed")

    ! MFI solve with the same factors; the factors must not be modified
    B_mfi = B
    AP_save = AP_f
    call mfi_zpptrs(AP_f, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(AP_f == AP_save), "different results for mfi_zpptrs")

    ! Generic entry, lower triangle (factor first)
    block
        complex(REAL64) :: AP_L(NP), B_L(N,NRHS), B_L_rf(N,NRHS)
        AP_L = 0.0_wp
        AP_L(1) = 4.0_wp; AP_L(2) = -cmplx(1.0_wp, -0.5_wp, wp)
        AP_L(3) = 0.0_wp; AP_L(4) = 0.0_wp
        AP_L(5) = 4.0_wp; AP_L(6) = -cmplx(1.0_wp, -0.5_wp, wp); AP_L(7) = 0.0_wp
        AP_L(8) = 4.0_wp; AP_L(9) = -cmplx(1.0_wp, -0.5_wp, wp); AP_L(10) = 4.0_wp
        B_L_rf = B
        call zppsv('L', N, NRHS, AP_L, B_L_rf, N, info)
        call assert(info == 0, "f77 zppsv failed (uplo='L')")
        B_L_rf = B
        call zpptrs('L', N, NRHS, AP_L, B_L_rf, N, info_rf)
        call assert(info_rf == 0, "f77 zpptrs failed (uplo='L')")
        B_L = B
        call mfi_pptrs(AP_L, B_L, uplo='L', info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(B_L - B_L_rf) < sqrt(epsilon(1.0_wp))), &
                    "uplo='L' results differ for mfi_pptrs")
    end block

    ! ldb > n and extra ap capacity
    block
        complex(REAL64) :: B_big(6,NRHS), AP_extra(NP+1)
        integer :: info0
        B_big = -999.0_wp
        B_big(1:N,:) = B
        AP_extra = -99.0_wp
        AP_extra(1:NP) = AP_f
        call mfi_zpptrs(AP_extra, B_big, info=info0)
        call assert(info0 == 0 .and. &
            all(abs(B_big(1:N,:) - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
            all(B_big(N+1:,:) == -999.0_wp) .and. &
            abs(AP_extra(NP+1) - (-99.0_wp)) < sqrt(epsilon(1.0_wp)), &
            "ldb>n or extra ap mishandled by mfi_zpptrs")
    end block

    ! n=0 and nrhs=0
    block
        complex(REAL64) :: AP0(0), B0(0,NRHS), B_N0(N,0)
        integer :: info0
        call mfi_zpptrs(AP0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_zpptrs")
        call mfi_zpptrs(AP_f, B_N0, info=info0)
        call assert(info0 == 0, "nrhs=0 should succeed for mfi_zpptrs")
    end block

    ! Singular factors: ?pptrs does not flag them (it returns non-finite
    ! results), so only require agreement with the reference.
    block
        complex(REAL64) :: AP_s(NP), B_s(N,NRHS)
        integer :: info_s, info_s_rf
        AP_s = 0.0_wp
        B_s = B
        call zpptrs('U', N, NRHS, AP_s, B_s, N, info_s_rf)
        B_s = B
        call mfi_zpptrs(AP_s, B_s, info=info_s)
        call assert(info_s == info_s_rf .and. info_s == 0, &
            "singular-factor info differs for mfi_zpptrs")
    end block

    ! Short b and invalid uplo must be rejected
    block
        complex(REAL64) :: B_bad(1,NRHS)
        integer :: info0
        B_bad = 0.0_wp
        call mfi_zpptrs(AP_f, B_bad, info=info0)
        call assert(info0 == -1001, "short b not rejected by mfi_zpptrs")
        call mfi_zpptrs(AP_f, B_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_zpptrs")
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


