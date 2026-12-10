  program test_pptri_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: spptri, dpptri, cpptri, zpptri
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
 call test_spptri_gpu 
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
        "testing [31ms[0m mfi_pptri ([32mGPU[0m) against [31mspptri[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dpptri_gpu 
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
        "testing [32md[0m mfi_pptri ([32mGPU[0m) against [32mdpptri[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cpptri_gpu 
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
        "testing [34mc[0m mfi_pptri ([32mGPU[0m) against [34mcpptri[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zpptri_gpu 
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
        "testing [33mz[0m mfi_pptri ([32mGPU[0m) against [33mzpptri[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_spptri_gpu
    use f77_lapack, only: spptri, sppsv
    use mfi_blas
    use mfi_lapack, only: mfi_pptri, mfi_spptri

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NP = N*(N+1)/2
    real(REAL32) :: AP(NP), AP_f(NP), AP_rf(NP), AP_mfi(NP)
    real(REAL32) :: B(N,1)
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! Packed upper triangle of the SPD matrix (diagonal 4, off-diagonal -1)
    AP = 0.0_wp
    AP(1) = 4.0_wp; AP(2) = cmplx(-1.0_wp, 0.5_wp, wp); AP(3) = 4.0_wp
    AP(4) = 0.0_wp; AP(5) = cmplx(-1.0_wp, -0.5_wp, wp); AP(6) = 4.0_wp
    AP(7) = 0.0_wp; AP(8) = 0.0_wp; AP(9) = cmplx(-1.0_wp, 0.5_wp, wp); AP(10) = 4.0_wp

    ! Factorize with the f77 driver (AP_f holds the Cholesky factor)
    AP_f = AP
    B = 1.0_wp
    call sppsv('U', N, 1, AP_f, B, N, info)
    call assert(info == 0, "f77 sppsv failed")

    ! Test f77 interface
    AP_rf = AP_f
    call spptri('U', N, AP_rf, info_rf)
    call assert(info_rf == 0, "f77 spptri failed")

    ! Test mfi interface
    AP_mfi = AP_f
    call mfi_spptri(AP_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_spptri")

    ! Generic entry point
    AP_mfi = AP_f
    call mfi_pptri(AP_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_pptri")

    ! Lower triangle
    block
        real(REAL32) :: AP_L(NP), AP_L_rf(NP), B_L(N,1)
        AP_L = 0.0_wp
        AP_L(1) = 4.0_wp; AP_L(2) = AP(2); AP_L(3) = 0.0_wp; AP_L(4) = 0.0_wp
        AP_L(5) = 4.0_wp; AP_L(6) = AP(5); AP_L(7) = 0.0_wp
        AP_L(8) = 4.0_wp; AP_L(9) = AP(9); AP_L(10) = 4.0_wp
        B_L = 1.0_wp
        call sppsv('L', N, 1, AP_L, B_L, N, info)
        call assert(info == 0, "f77 sppsv failed (uplo='L')")
        AP_L_rf = AP_L
        call spptri('L', N, AP_L_rf, info_rf)
        call assert(info_rf == 0, "f77 spptri failed (uplo='L')")
        call mfi_pptri(AP_L, uplo='L', info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(AP_L - AP_L_rf) < sqrt(epsilon(1.0_wp))), &
                    "uplo='L' results differ for mfi_spptri")
    end block

    ! Singular factor reports info > 0 (same as the reference)
    block
        real(REAL32) :: AP_s(NP), AP_s_rf(NP)
        integer :: info_s, info_s_rf
        AP_s = AP_f
        AP_s(1) = 0.0_wp
        AP_s_rf = AP_s
        call spptri('U', N, AP_s_rf, info_s_rf)
        call mfi_spptri(AP_s, info=info_s)
        call assert(info_s == info_s_rf .and. info_s > 0, &
            "singular factor not reported by mfi_spptri")
    end block

    ! n-derivation edges
    block
        real(REAL32) :: AP0(0), AP1(1), AP1_rf(1), AP_extra(NP+1)
        integer :: info0, info1_rf
        call mfi_spptri(AP0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_spptri")
        AP1 = 4.0_wp
        AP1_rf = AP1
        call spptri('U', 1, AP1_rf, info1_rf)
        call mfi_spptri(AP1, info=info0)
        call assert(info0 == info1_rf .and. abs(AP1(1) - AP1_rf(1)) < sqrt(epsilon(1.0_wp)), &
            "n=1 inverse wrong for mfi_spptri")
        AP_extra = 0.0_wp
        AP_extra(1:NP) = AP_f
        call mfi_spptri(AP_extra, info=info0)
        call assert(info0 == 0, "extra ap capacity failed for mfi_spptri")
    end block

    ! Invalid uplo must be rejected
    AP_mfi = AP_f
    call mfi_spptri(AP_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_spptri")

    call mfi_force_cpu()
end subroutine
subroutine test_dpptri_gpu
    use f77_lapack, only: dpptri, dppsv
    use mfi_blas
    use mfi_lapack, only: mfi_pptri, mfi_dpptri

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NP = N*(N+1)/2
    real(REAL64) :: AP(NP), AP_f(NP), AP_rf(NP), AP_mfi(NP)
    real(REAL64) :: B(N,1)
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! Packed upper triangle of the SPD matrix (diagonal 4, off-diagonal -1)
    AP = 0.0_wp
    AP(1) = 4.0_wp; AP(2) = cmplx(-1.0_wp, 0.5_wp, wp); AP(3) = 4.0_wp
    AP(4) = 0.0_wp; AP(5) = cmplx(-1.0_wp, -0.5_wp, wp); AP(6) = 4.0_wp
    AP(7) = 0.0_wp; AP(8) = 0.0_wp; AP(9) = cmplx(-1.0_wp, 0.5_wp, wp); AP(10) = 4.0_wp

    ! Factorize with the f77 driver (AP_f holds the Cholesky factor)
    AP_f = AP
    B = 1.0_wp
    call dppsv('U', N, 1, AP_f, B, N, info)
    call assert(info == 0, "f77 dppsv failed")

    ! Test f77 interface
    AP_rf = AP_f
    call dpptri('U', N, AP_rf, info_rf)
    call assert(info_rf == 0, "f77 dpptri failed")

    ! Test mfi interface
    AP_mfi = AP_f
    call mfi_dpptri(AP_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dpptri")

    ! Generic entry point
    AP_mfi = AP_f
    call mfi_pptri(AP_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_pptri")

    ! Lower triangle
    block
        real(REAL64) :: AP_L(NP), AP_L_rf(NP), B_L(N,1)
        AP_L = 0.0_wp
        AP_L(1) = 4.0_wp; AP_L(2) = AP(2); AP_L(3) = 0.0_wp; AP_L(4) = 0.0_wp
        AP_L(5) = 4.0_wp; AP_L(6) = AP(5); AP_L(7) = 0.0_wp
        AP_L(8) = 4.0_wp; AP_L(9) = AP(9); AP_L(10) = 4.0_wp
        B_L = 1.0_wp
        call dppsv('L', N, 1, AP_L, B_L, N, info)
        call assert(info == 0, "f77 dppsv failed (uplo='L')")
        AP_L_rf = AP_L
        call dpptri('L', N, AP_L_rf, info_rf)
        call assert(info_rf == 0, "f77 dpptri failed (uplo='L')")
        call mfi_pptri(AP_L, uplo='L', info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(AP_L - AP_L_rf) < sqrt(epsilon(1.0_wp))), &
                    "uplo='L' results differ for mfi_dpptri")
    end block

    ! Singular factor reports info > 0 (same as the reference)
    block
        real(REAL64) :: AP_s(NP), AP_s_rf(NP)
        integer :: info_s, info_s_rf
        AP_s = AP_f
        AP_s(1) = 0.0_wp
        AP_s_rf = AP_s
        call dpptri('U', N, AP_s_rf, info_s_rf)
        call mfi_dpptri(AP_s, info=info_s)
        call assert(info_s == info_s_rf .and. info_s > 0, &
            "singular factor not reported by mfi_dpptri")
    end block

    ! n-derivation edges
    block
        real(REAL64) :: AP0(0), AP1(1), AP1_rf(1), AP_extra(NP+1)
        integer :: info0, info1_rf
        call mfi_dpptri(AP0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_dpptri")
        AP1 = 4.0_wp
        AP1_rf = AP1
        call dpptri('U', 1, AP1_rf, info1_rf)
        call mfi_dpptri(AP1, info=info0)
        call assert(info0 == info1_rf .and. abs(AP1(1) - AP1_rf(1)) < sqrt(epsilon(1.0_wp)), &
            "n=1 inverse wrong for mfi_dpptri")
        AP_extra = 0.0_wp
        AP_extra(1:NP) = AP_f
        call mfi_dpptri(AP_extra, info=info0)
        call assert(info0 == 0, "extra ap capacity failed for mfi_dpptri")
    end block

    ! Invalid uplo must be rejected
    AP_mfi = AP_f
    call mfi_dpptri(AP_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_dpptri")

    call mfi_force_cpu()
end subroutine
subroutine test_cpptri_gpu
    use f77_lapack, only: cpptri, cppsv
    use mfi_blas
    use mfi_lapack, only: mfi_pptri, mfi_cpptri

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NP = N*(N+1)/2
    complex(REAL32) :: AP(NP), AP_f(NP), AP_rf(NP), AP_mfi(NP)
    complex(REAL32) :: B(N,1)
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! Packed upper triangle of the SPD matrix (diagonal 4, off-diagonal -1)
    AP = 0.0_wp
    AP(1) = 4.0_wp; AP(2) = cmplx(-1.0_wp, 0.5_wp, wp); AP(3) = 4.0_wp
    AP(4) = 0.0_wp; AP(5) = cmplx(-1.0_wp, -0.5_wp, wp); AP(6) = 4.0_wp
    AP(7) = 0.0_wp; AP(8) = 0.0_wp; AP(9) = cmplx(-1.0_wp, 0.5_wp, wp); AP(10) = 4.0_wp

    ! Factorize with the f77 driver (AP_f holds the Cholesky factor)
    AP_f = AP
    B = 1.0_wp
    call cppsv('U', N, 1, AP_f, B, N, info)
    call assert(info == 0, "f77 cppsv failed")

    ! Test f77 interface
    AP_rf = AP_f
    call cpptri('U', N, AP_rf, info_rf)
    call assert(info_rf == 0, "f77 cpptri failed")

    ! Test mfi interface
    AP_mfi = AP_f
    call mfi_cpptri(AP_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_cpptri")

    ! Generic entry point
    AP_mfi = AP_f
    call mfi_pptri(AP_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_pptri")

    ! Lower triangle
    block
        complex(REAL32) :: AP_L(NP), AP_L_rf(NP), B_L(N,1)
        AP_L = 0.0_wp
        AP_L(1) = 4.0_wp; AP_L(2) = conjg(AP(2)); AP_L(3) = 0.0_wp; AP_L(4) = 0.0_wp
        AP_L(5) = 4.0_wp; AP_L(6) = conjg(AP(5)); AP_L(7) = 0.0_wp
        AP_L(8) = 4.0_wp; AP_L(9) = conjg(AP(9)); AP_L(10) = 4.0_wp
        B_L = 1.0_wp
        call cppsv('L', N, 1, AP_L, B_L, N, info)
        call assert(info == 0, "f77 cppsv failed (uplo='L')")
        AP_L_rf = AP_L
        call cpptri('L', N, AP_L_rf, info_rf)
        call assert(info_rf == 0, "f77 cpptri failed (uplo='L')")
        call mfi_pptri(AP_L, uplo='L', info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(AP_L - AP_L_rf) < sqrt(epsilon(1.0_wp))), &
                    "uplo='L' results differ for mfi_cpptri")
    end block

    ! Singular factor reports info > 0 (same as the reference)
    block
        complex(REAL32) :: AP_s(NP), AP_s_rf(NP)
        integer :: info_s, info_s_rf
        AP_s = AP_f
        AP_s(1) = 0.0_wp
        AP_s_rf = AP_s
        call cpptri('U', N, AP_s_rf, info_s_rf)
        call mfi_cpptri(AP_s, info=info_s)
        call assert(info_s == info_s_rf .and. info_s > 0, &
            "singular factor not reported by mfi_cpptri")
    end block

    ! n-derivation edges
    block
        complex(REAL32) :: AP0(0), AP1(1), AP1_rf(1), AP_extra(NP+1)
        integer :: info0, info1_rf
        call mfi_cpptri(AP0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_cpptri")
        AP1 = 4.0_wp
        AP1_rf = AP1
        call cpptri('U', 1, AP1_rf, info1_rf)
        call mfi_cpptri(AP1, info=info0)
        call assert(info0 == info1_rf .and. abs(AP1(1) - AP1_rf(1)) < sqrt(epsilon(1.0_wp)), &
            "n=1 inverse wrong for mfi_cpptri")
        AP_extra = 0.0_wp
        AP_extra(1:NP) = AP_f
        call mfi_cpptri(AP_extra, info=info0)
        call assert(info0 == 0, "extra ap capacity failed for mfi_cpptri")
    end block

    ! Invalid uplo must be rejected
    AP_mfi = AP_f
    call mfi_cpptri(AP_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_cpptri")

    call mfi_force_cpu()
end subroutine
subroutine test_zpptri_gpu
    use f77_lapack, only: zpptri, zppsv
    use mfi_blas
    use mfi_lapack, only: mfi_pptri, mfi_zpptri

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NP = N*(N+1)/2
    complex(REAL64) :: AP(NP), AP_f(NP), AP_rf(NP), AP_mfi(NP)
    complex(REAL64) :: B(N,1)
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! Packed upper triangle of the SPD matrix (diagonal 4, off-diagonal -1)
    AP = 0.0_wp
    AP(1) = 4.0_wp; AP(2) = cmplx(-1.0_wp, 0.5_wp, wp); AP(3) = 4.0_wp
    AP(4) = 0.0_wp; AP(5) = cmplx(-1.0_wp, -0.5_wp, wp); AP(6) = 4.0_wp
    AP(7) = 0.0_wp; AP(8) = 0.0_wp; AP(9) = cmplx(-1.0_wp, 0.5_wp, wp); AP(10) = 4.0_wp

    ! Factorize with the f77 driver (AP_f holds the Cholesky factor)
    AP_f = AP
    B = 1.0_wp
    call zppsv('U', N, 1, AP_f, B, N, info)
    call assert(info == 0, "f77 zppsv failed")

    ! Test f77 interface
    AP_rf = AP_f
    call zpptri('U', N, AP_rf, info_rf)
    call assert(info_rf == 0, "f77 zpptri failed")

    ! Test mfi interface
    AP_mfi = AP_f
    call mfi_zpptri(AP_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_zpptri")

    ! Generic entry point
    AP_mfi = AP_f
    call mfi_pptri(AP_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_pptri")

    ! Lower triangle
    block
        complex(REAL64) :: AP_L(NP), AP_L_rf(NP), B_L(N,1)
        AP_L = 0.0_wp
        AP_L(1) = 4.0_wp; AP_L(2) = conjg(AP(2)); AP_L(3) = 0.0_wp; AP_L(4) = 0.0_wp
        AP_L(5) = 4.0_wp; AP_L(6) = conjg(AP(5)); AP_L(7) = 0.0_wp
        AP_L(8) = 4.0_wp; AP_L(9) = conjg(AP(9)); AP_L(10) = 4.0_wp
        B_L = 1.0_wp
        call zppsv('L', N, 1, AP_L, B_L, N, info)
        call assert(info == 0, "f77 zppsv failed (uplo='L')")
        AP_L_rf = AP_L
        call zpptri('L', N, AP_L_rf, info_rf)
        call assert(info_rf == 0, "f77 zpptri failed (uplo='L')")
        call mfi_pptri(AP_L, uplo='L', info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(AP_L - AP_L_rf) < sqrt(epsilon(1.0_wp))), &
                    "uplo='L' results differ for mfi_zpptri")
    end block

    ! Singular factor reports info > 0 (same as the reference)
    block
        complex(REAL64) :: AP_s(NP), AP_s_rf(NP)
        integer :: info_s, info_s_rf
        AP_s = AP_f
        AP_s(1) = 0.0_wp
        AP_s_rf = AP_s
        call zpptri('U', N, AP_s_rf, info_s_rf)
        call mfi_zpptri(AP_s, info=info_s)
        call assert(info_s == info_s_rf .and. info_s > 0, &
            "singular factor not reported by mfi_zpptri")
    end block

    ! n-derivation edges
    block
        complex(REAL64) :: AP0(0), AP1(1), AP1_rf(1), AP_extra(NP+1)
        integer :: info0, info1_rf
        call mfi_zpptri(AP0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_zpptri")
        AP1 = 4.0_wp
        AP1_rf = AP1
        call zpptri('U', 1, AP1_rf, info1_rf)
        call mfi_zpptri(AP1, info=info0)
        call assert(info0 == info1_rf .and. abs(AP1(1) - AP1_rf(1)) < sqrt(epsilon(1.0_wp)), &
            "n=1 inverse wrong for mfi_zpptri")
        AP_extra = 0.0_wp
        AP_extra(1:NP) = AP_f
        call mfi_zpptri(AP_extra, info=info0)
        call assert(info0 == 0, "extra ap capacity failed for mfi_zpptri")
    end block

    ! Invalid uplo must be rejected
    AP_mfi = AP_f
    call mfi_zpptri(AP_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_zpptri")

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


