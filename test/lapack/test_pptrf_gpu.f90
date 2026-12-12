  program test_pptrf_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: spptrf, dpptrf, cpptrf, zpptrf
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
 call test_spptrf_gpu 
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
        "testing [31ms[0m mfi_pptrf ([32mGPU[0m) against [31mspptrf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dpptrf_gpu 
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
        "testing [32md[0m mfi_pptrf ([32mGPU[0m) against [32mdpptrf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cpptrf_gpu 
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
        "testing [34mc[0m mfi_pptrf ([32mGPU[0m) against [34mcpptrf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zpptrf_gpu 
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
        "testing [33mz[0m mfi_pptrf ([32mGPU[0m) against [33mzpptrf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_spptrf_gpu
    use f77_lapack, only: spptrf
    use mfi_blas
    use mfi_lapack, only: mfi_pptrf, mfi_spptrf

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NP = N*(N+1)/2
    real(REAL32) :: AP(NP), AP_rf(NP), AP_mfi(NP)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Packed upper triangle of an SPD matrix
    AP = 0.0_wp
    AP(1) = 4.0_wp; AP(2) = -1.0_wp; AP(3) = 4.0_wp
    AP(4) = 0.0_wp; AP(5) = -1.0_wp; AP(6) = 4.0_wp
    AP(7) = 0.0_wp; AP(8) = 0.0_wp; AP(9) = -1.0_wp; AP(10) = 4.0_wp

    ! Test f77 interface
    AP_rf = AP
    call spptrf('U', N, AP_rf, info_rf)
    call assert(info_rf == 0, "f77 spptrf failed")

    ! Test mfi interface
    AP_mfi = AP
    call mfi_spptrf(AP_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_spptrf")

    ! Lower triangle via the generic entry
    block
        real(REAL32) :: AP_L(NP), AP_L_rf(NP)
        AP_L(1) = 4.0_wp; AP_L(2) = -1.0_wp; AP_L(3) = 0.0_wp; AP_L(4) = 0.0_wp
        AP_L(5) = 4.0_wp; AP_L(6) = -1.0_wp; AP_L(7) = 0.0_wp
        AP_L(8) = 4.0_wp; AP_L(9) = -1.0_wp; AP_L(10) = 4.0_wp
        AP_L_rf = AP_L
        call spptrf('L', N, AP_L_rf, info_rf)
        call assert(info_rf == 0, "f77 spptrf failed (uplo='L')")
        call mfi_pptrf(AP_L, uplo='L', info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(AP_L - AP_L_rf) < sqrt(epsilon(1.0_wp))), &
                    "uplo='L' results differ for mfi_pptrf")
    end block

    ! Non positive definite reports info > 0 (same as the reference)
    block
        real(REAL32) :: AP_n(NP), AP_n_rf(NP)
        integer :: info_n, info_n_rf
        AP_n = 0.0_wp
        AP_n(1) = -1.0_wp
        AP_n_rf = AP_n
        call spptrf('U', N, AP_n_rf, info_n_rf)
        call mfi_spptrf(AP_n, info=info_n)
        call assert(info_n == info_n_rf .and. info_n > 0, &
            "non-PD packed matrix not reported by mfi_spptrf")
    end block

    ! n=0 and invalid uplo
    block
        real(REAL32) :: AP0(0)
        integer :: info0
        call mfi_spptrf(AP0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_spptrf")
        AP_mfi = AP
        call mfi_spptrf(AP_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_spptrf")
    end block

    ! n-derivation edges: n=1 and extra ap capacity
    block
        real(REAL32) :: AP1(1), AP1_rf(1), AP_extra(NP+1)
        integer :: info1, info1_rf
        AP1 = 4.0_wp
        AP1_rf = AP1
        call spptrf('U', 1, AP1_rf, info1_rf)
        call mfi_spptrf(AP1, info=info1)
        call assert(info1 == info1_rf .and. abs(AP1(1) - AP1_rf(1)) < sqrt(epsilon(1.0_wp)), &
            "n=1 results differ for mfi_spptrf")
        AP_extra = -99.0_wp
        AP_extra(1:NP) = AP
        call mfi_spptrf(AP_extra, info=info1)
        call assert(info1 == 0 .and. abs(AP_extra(NP+1) - (-99.0_wp)) < sqrt(epsilon(1.0_wp)), &
            "extra ap capacity mishandled by mfi_spptrf")
    end block

    ! Non-PD input in the lower triangle
    block
        real(REAL32) :: AP_n(NP), AP_n_rf(NP)
        integer :: info_n, info_n_rf
        AP_n = 0.0_wp
        AP_n(1) = -1.0_wp
        AP_n_rf = AP_n
        call spptrf('L', N, AP_n_rf, info_n_rf)
        call mfi_spptrf(AP_n, uplo='L', info=info_n)
        call assert(info_n == info_n_rf .and. info_n > 0, &
            "non-PD packed matrix (lower) not reported by mfi_spptrf")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dpptrf_gpu
    use f77_lapack, only: dpptrf
    use mfi_blas
    use mfi_lapack, only: mfi_pptrf, mfi_dpptrf

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NP = N*(N+1)/2
    real(REAL64) :: AP(NP), AP_rf(NP), AP_mfi(NP)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Packed upper triangle of an SPD matrix
    AP = 0.0_wp
    AP(1) = 4.0_wp; AP(2) = -1.0_wp; AP(3) = 4.0_wp
    AP(4) = 0.0_wp; AP(5) = -1.0_wp; AP(6) = 4.0_wp
    AP(7) = 0.0_wp; AP(8) = 0.0_wp; AP(9) = -1.0_wp; AP(10) = 4.0_wp

    ! Test f77 interface
    AP_rf = AP
    call dpptrf('U', N, AP_rf, info_rf)
    call assert(info_rf == 0, "f77 dpptrf failed")

    ! Test mfi interface
    AP_mfi = AP
    call mfi_dpptrf(AP_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dpptrf")

    ! Lower triangle via the generic entry
    block
        real(REAL64) :: AP_L(NP), AP_L_rf(NP)
        AP_L(1) = 4.0_wp; AP_L(2) = -1.0_wp; AP_L(3) = 0.0_wp; AP_L(4) = 0.0_wp
        AP_L(5) = 4.0_wp; AP_L(6) = -1.0_wp; AP_L(7) = 0.0_wp
        AP_L(8) = 4.0_wp; AP_L(9) = -1.0_wp; AP_L(10) = 4.0_wp
        AP_L_rf = AP_L
        call dpptrf('L', N, AP_L_rf, info_rf)
        call assert(info_rf == 0, "f77 dpptrf failed (uplo='L')")
        call mfi_pptrf(AP_L, uplo='L', info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(AP_L - AP_L_rf) < sqrt(epsilon(1.0_wp))), &
                    "uplo='L' results differ for mfi_pptrf")
    end block

    ! Non positive definite reports info > 0 (same as the reference)
    block
        real(REAL64) :: AP_n(NP), AP_n_rf(NP)
        integer :: info_n, info_n_rf
        AP_n = 0.0_wp
        AP_n(1) = -1.0_wp
        AP_n_rf = AP_n
        call dpptrf('U', N, AP_n_rf, info_n_rf)
        call mfi_dpptrf(AP_n, info=info_n)
        call assert(info_n == info_n_rf .and. info_n > 0, &
            "non-PD packed matrix not reported by mfi_dpptrf")
    end block

    ! n=0 and invalid uplo
    block
        real(REAL64) :: AP0(0)
        integer :: info0
        call mfi_dpptrf(AP0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_dpptrf")
        AP_mfi = AP
        call mfi_dpptrf(AP_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_dpptrf")
    end block

    ! n-derivation edges: n=1 and extra ap capacity
    block
        real(REAL64) :: AP1(1), AP1_rf(1), AP_extra(NP+1)
        integer :: info1, info1_rf
        AP1 = 4.0_wp
        AP1_rf = AP1
        call dpptrf('U', 1, AP1_rf, info1_rf)
        call mfi_dpptrf(AP1, info=info1)
        call assert(info1 == info1_rf .and. abs(AP1(1) - AP1_rf(1)) < sqrt(epsilon(1.0_wp)), &
            "n=1 results differ for mfi_dpptrf")
        AP_extra = -99.0_wp
        AP_extra(1:NP) = AP
        call mfi_dpptrf(AP_extra, info=info1)
        call assert(info1 == 0 .and. abs(AP_extra(NP+1) - (-99.0_wp)) < sqrt(epsilon(1.0_wp)), &
            "extra ap capacity mishandled by mfi_dpptrf")
    end block

    ! Non-PD input in the lower triangle
    block
        real(REAL64) :: AP_n(NP), AP_n_rf(NP)
        integer :: info_n, info_n_rf
        AP_n = 0.0_wp
        AP_n(1) = -1.0_wp
        AP_n_rf = AP_n
        call dpptrf('L', N, AP_n_rf, info_n_rf)
        call mfi_dpptrf(AP_n, uplo='L', info=info_n)
        call assert(info_n == info_n_rf .and. info_n > 0, &
            "non-PD packed matrix (lower) not reported by mfi_dpptrf")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_cpptrf_gpu
    use f77_lapack, only: cpptrf
    use mfi_blas
    use mfi_lapack, only: mfi_pptrf, mfi_cpptrf

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NP = N*(N+1)/2
    complex(REAL32) :: AP(NP), AP_rf(NP), AP_mfi(NP)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Packed upper triangle of an SPD matrix
    AP = 0.0_wp
    AP(1) = 4.0_wp; AP(2) = -1.0_wp; AP(3) = 4.0_wp
    AP(4) = 0.0_wp; AP(5) = -1.0_wp; AP(6) = 4.0_wp
    AP(7) = 0.0_wp; AP(8) = 0.0_wp; AP(9) = -1.0_wp; AP(10) = 4.0_wp

    ! Test f77 interface
    AP_rf = AP
    call cpptrf('U', N, AP_rf, info_rf)
    call assert(info_rf == 0, "f77 cpptrf failed")

    ! Test mfi interface
    AP_mfi = AP
    call mfi_cpptrf(AP_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_cpptrf")

    ! Lower triangle via the generic entry
    block
        complex(REAL32) :: AP_L(NP), AP_L_rf(NP)
        AP_L(1) = 4.0_wp; AP_L(2) = -1.0_wp; AP_L(3) = 0.0_wp; AP_L(4) = 0.0_wp
        AP_L(5) = 4.0_wp; AP_L(6) = -1.0_wp; AP_L(7) = 0.0_wp
        AP_L(8) = 4.0_wp; AP_L(9) = -1.0_wp; AP_L(10) = 4.0_wp
        AP_L_rf = AP_L
        call cpptrf('L', N, AP_L_rf, info_rf)
        call assert(info_rf == 0, "f77 cpptrf failed (uplo='L')")
        call mfi_pptrf(AP_L, uplo='L', info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(AP_L - AP_L_rf) < sqrt(epsilon(1.0_wp))), &
                    "uplo='L' results differ for mfi_pptrf")
    end block

    ! Non positive definite reports info > 0 (same as the reference)
    block
        complex(REAL32) :: AP_n(NP), AP_n_rf(NP)
        integer :: info_n, info_n_rf
        AP_n = 0.0_wp
        AP_n(1) = -1.0_wp
        AP_n_rf = AP_n
        call cpptrf('U', N, AP_n_rf, info_n_rf)
        call mfi_cpptrf(AP_n, info=info_n)
        call assert(info_n == info_n_rf .and. info_n > 0, &
            "non-PD packed matrix not reported by mfi_cpptrf")
    end block

    ! n=0 and invalid uplo
    block
        complex(REAL32) :: AP0(0)
        integer :: info0
        call mfi_cpptrf(AP0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_cpptrf")
        AP_mfi = AP
        call mfi_cpptrf(AP_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_cpptrf")
    end block

    ! n-derivation edges: n=1 and extra ap capacity
    block
        complex(REAL32) :: AP1(1), AP1_rf(1), AP_extra(NP+1)
        integer :: info1, info1_rf
        AP1 = 4.0_wp
        AP1_rf = AP1
        call cpptrf('U', 1, AP1_rf, info1_rf)
        call mfi_cpptrf(AP1, info=info1)
        call assert(info1 == info1_rf .and. abs(AP1(1) - AP1_rf(1)) < sqrt(epsilon(1.0_wp)), &
            "n=1 results differ for mfi_cpptrf")
        AP_extra = -99.0_wp
        AP_extra(1:NP) = AP
        call mfi_cpptrf(AP_extra, info=info1)
        call assert(info1 == 0 .and. abs(AP_extra(NP+1) - (-99.0_wp)) < sqrt(epsilon(1.0_wp)), &
            "extra ap capacity mishandled by mfi_cpptrf")
    end block

    ! Non-PD input in the lower triangle
    block
        complex(REAL32) :: AP_n(NP), AP_n_rf(NP)
        integer :: info_n, info_n_rf
        AP_n = 0.0_wp
        AP_n(1) = -1.0_wp
        AP_n_rf = AP_n
        call cpptrf('L', N, AP_n_rf, info_n_rf)
        call mfi_cpptrf(AP_n, uplo='L', info=info_n)
        call assert(info_n == info_n_rf .and. info_n > 0, &
            "non-PD packed matrix (lower) not reported by mfi_cpptrf")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zpptrf_gpu
    use f77_lapack, only: zpptrf
    use mfi_blas
    use mfi_lapack, only: mfi_pptrf, mfi_zpptrf

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NP = N*(N+1)/2
    complex(REAL64) :: AP(NP), AP_rf(NP), AP_mfi(NP)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Packed upper triangle of an SPD matrix
    AP = 0.0_wp
    AP(1) = 4.0_wp; AP(2) = -1.0_wp; AP(3) = 4.0_wp
    AP(4) = 0.0_wp; AP(5) = -1.0_wp; AP(6) = 4.0_wp
    AP(7) = 0.0_wp; AP(8) = 0.0_wp; AP(9) = -1.0_wp; AP(10) = 4.0_wp

    ! Test f77 interface
    AP_rf = AP
    call zpptrf('U', N, AP_rf, info_rf)
    call assert(info_rf == 0, "f77 zpptrf failed")

    ! Test mfi interface
    AP_mfi = AP
    call mfi_zpptrf(AP_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_zpptrf")

    ! Lower triangle via the generic entry
    block
        complex(REAL64) :: AP_L(NP), AP_L_rf(NP)
        AP_L(1) = 4.0_wp; AP_L(2) = -1.0_wp; AP_L(3) = 0.0_wp; AP_L(4) = 0.0_wp
        AP_L(5) = 4.0_wp; AP_L(6) = -1.0_wp; AP_L(7) = 0.0_wp
        AP_L(8) = 4.0_wp; AP_L(9) = -1.0_wp; AP_L(10) = 4.0_wp
        AP_L_rf = AP_L
        call zpptrf('L', N, AP_L_rf, info_rf)
        call assert(info_rf == 0, "f77 zpptrf failed (uplo='L')")
        call mfi_pptrf(AP_L, uplo='L', info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(AP_L - AP_L_rf) < sqrt(epsilon(1.0_wp))), &
                    "uplo='L' results differ for mfi_pptrf")
    end block

    ! Non positive definite reports info > 0 (same as the reference)
    block
        complex(REAL64) :: AP_n(NP), AP_n_rf(NP)
        integer :: info_n, info_n_rf
        AP_n = 0.0_wp
        AP_n(1) = -1.0_wp
        AP_n_rf = AP_n
        call zpptrf('U', N, AP_n_rf, info_n_rf)
        call mfi_zpptrf(AP_n, info=info_n)
        call assert(info_n == info_n_rf .and. info_n > 0, &
            "non-PD packed matrix not reported by mfi_zpptrf")
    end block

    ! n=0 and invalid uplo
    block
        complex(REAL64) :: AP0(0)
        integer :: info0
        call mfi_zpptrf(AP0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_zpptrf")
        AP_mfi = AP
        call mfi_zpptrf(AP_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_zpptrf")
    end block

    ! n-derivation edges: n=1 and extra ap capacity
    block
        complex(REAL64) :: AP1(1), AP1_rf(1), AP_extra(NP+1)
        integer :: info1, info1_rf
        AP1 = 4.0_wp
        AP1_rf = AP1
        call zpptrf('U', 1, AP1_rf, info1_rf)
        call mfi_zpptrf(AP1, info=info1)
        call assert(info1 == info1_rf .and. abs(AP1(1) - AP1_rf(1)) < sqrt(epsilon(1.0_wp)), &
            "n=1 results differ for mfi_zpptrf")
        AP_extra = -99.0_wp
        AP_extra(1:NP) = AP
        call mfi_zpptrf(AP_extra, info=info1)
        call assert(info1 == 0 .and. abs(AP_extra(NP+1) - (-99.0_wp)) < sqrt(epsilon(1.0_wp)), &
            "extra ap capacity mishandled by mfi_zpptrf")
    end block

    ! Non-PD input in the lower triangle
    block
        complex(REAL64) :: AP_n(NP), AP_n_rf(NP)
        integer :: info_n, info_n_rf
        AP_n = 0.0_wp
        AP_n(1) = -1.0_wp
        AP_n_rf = AP_n
        call zpptrf('L', N, AP_n_rf, info_n_rf)
        call mfi_zpptrf(AP_n, uplo='L', info=info_n)
        call assert(info_n == info_n_rf .and. info_n > 0, &
            "non-PD packed matrix (lower) not reported by mfi_zpptrf")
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


