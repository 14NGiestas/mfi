  program test_pttrf_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: spttrf, dpttrf, cpttrf, zpttrf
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
 call test_spttrf_gpu 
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
        "testing [31ms[0m mfi_pttrf ([32mGPU[0m) against [31mspttrf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dpttrf_gpu 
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
        "testing [32md[0m mfi_pttrf ([32mGPU[0m) against [32mdpttrf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cpttrf_gpu 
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
        "testing [34mc[0m mfi_pttrf ([32mGPU[0m) against [34mcpttrf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zpttrf_gpu 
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
        "testing [33mz[0m mfi_pttrf ([32mGPU[0m) against [33mzpttrf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_spttrf_gpu
    use f77_lapack, only: spttrf, f77_pttrf
    use mfi_blas
    use mfi_lapack, only: mfi_pttrf, mfi_spttrf

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    real(REAL32) :: D(N), D_rf(N), D_mfi(N)
    real(REAL32) :: E(N-1), E_rf(N-1), E_mfi(N-1)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Positive definite tridiagonal matrix (d=4, e=-1)
    D = 4.0_wp
    E = -1.0_wp

    ! Test f77 interface
    D_rf = D
    E_rf = E
    call spttrf(N, D_rf, E_rf, info_rf)
    call assert(info_rf == 0, "f77 spttrf failed")

    ! Test mfi interface
    D_mfi = D
    E_mfi = E
    call mfi_spttrf(D_mfi, E_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(E_mfi - E_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_spttrf")

    ! Test the generic entry point
    D_mfi = D
    E_mfi = E
    call mfi_pttrf(D_mfi, E_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(E_mfi - E_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_pttrf")

    ! n=1 (empty E) is valid and a non-positive-definite matrix reports info > 0
    block
        real(REAL32) :: D1(1), D_neg(N)
        real(REAL32) :: E0(0), E_neg(N-1)
        integer :: info1
        D1 = 2.0_wp
        call mfi_spttrf(D1, E0, info=info1)
        call assert(info1 == 0 .and. abs(D1(1) - 2.0_wp) < sqrt(epsilon(1.0_wp)), &
            "n=1 results differ for mfi_spttrf")
        D_neg = -1.0_wp
        E_neg = 0.0_wp
        call mfi_spttrf(D_neg, E_neg, info=info1)
        call assert(info1 > 0, "non-positive-definite matrix not reported by mfi_spttrf")
    end block

    ! Short E must be rejected
    block
        real(REAL32) :: D_bad(N)
        real(REAL32) :: E_bad(1)
        D_bad = D
        E_bad = 0.0_wp
        call mfi_spttrf(D_bad, E_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short e not rejected by mfi_spttrf")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dpttrf_gpu
    use f77_lapack, only: dpttrf, f77_pttrf
    use mfi_blas
    use mfi_lapack, only: mfi_pttrf, mfi_dpttrf

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    real(REAL64) :: D(N), D_rf(N), D_mfi(N)
    real(REAL64) :: E(N-1), E_rf(N-1), E_mfi(N-1)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Positive definite tridiagonal matrix (d=4, e=-1)
    D = 4.0_wp
    E = -1.0_wp

    ! Test f77 interface
    D_rf = D
    E_rf = E
    call dpttrf(N, D_rf, E_rf, info_rf)
    call assert(info_rf == 0, "f77 dpttrf failed")

    ! Test mfi interface
    D_mfi = D
    E_mfi = E
    call mfi_dpttrf(D_mfi, E_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(E_mfi - E_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dpttrf")

    ! Test the generic entry point
    D_mfi = D
    E_mfi = E
    call mfi_pttrf(D_mfi, E_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(E_mfi - E_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_pttrf")

    ! n=1 (empty E) is valid and a non-positive-definite matrix reports info > 0
    block
        real(REAL64) :: D1(1), D_neg(N)
        real(REAL64) :: E0(0), E_neg(N-1)
        integer :: info1
        D1 = 2.0_wp
        call mfi_dpttrf(D1, E0, info=info1)
        call assert(info1 == 0 .and. abs(D1(1) - 2.0_wp) < sqrt(epsilon(1.0_wp)), &
            "n=1 results differ for mfi_dpttrf")
        D_neg = -1.0_wp
        E_neg = 0.0_wp
        call mfi_dpttrf(D_neg, E_neg, info=info1)
        call assert(info1 > 0, "non-positive-definite matrix not reported by mfi_dpttrf")
    end block

    ! Short E must be rejected
    block
        real(REAL64) :: D_bad(N)
        real(REAL64) :: E_bad(1)
        D_bad = D
        E_bad = 0.0_wp
        call mfi_dpttrf(D_bad, E_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short e not rejected by mfi_dpttrf")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_cpttrf_gpu
    use f77_lapack, only: cpttrf, f77_pttrf
    use mfi_blas
    use mfi_lapack, only: mfi_pttrf, mfi_cpttrf

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    real(REAL32) :: D(N), D_rf(N), D_mfi(N)
    complex(REAL32) :: E(N-1), E_rf(N-1), E_mfi(N-1)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Positive definite tridiagonal matrix (d=4, e=-1)
    D = 4.0_wp
    E = -1.0_wp

    ! Test f77 interface
    D_rf = D
    E_rf = E
    call cpttrf(N, D_rf, E_rf, info_rf)
    call assert(info_rf == 0, "f77 cpttrf failed")

    ! Test mfi interface
    D_mfi = D
    E_mfi = E
    call mfi_cpttrf(D_mfi, E_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(E_mfi - E_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_cpttrf")

    ! Test the generic entry point
    D_mfi = D
    E_mfi = E
    call mfi_pttrf(D_mfi, E_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(E_mfi - E_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_pttrf")

    ! n=1 (empty E) is valid and a non-positive-definite matrix reports info > 0
    block
        real(REAL32) :: D1(1), D_neg(N)
        complex(REAL32) :: E0(0), E_neg(N-1)
        integer :: info1
        D1 = 2.0_wp
        call mfi_cpttrf(D1, E0, info=info1)
        call assert(info1 == 0 .and. abs(D1(1) - 2.0_wp) < sqrt(epsilon(1.0_wp)), &
            "n=1 results differ for mfi_cpttrf")
        D_neg = -1.0_wp
        E_neg = 0.0_wp
        call mfi_cpttrf(D_neg, E_neg, info=info1)
        call assert(info1 > 0, "non-positive-definite matrix not reported by mfi_cpttrf")
    end block

    ! Short E must be rejected
    block
        real(REAL32) :: D_bad(N)
        complex(REAL32) :: E_bad(1)
        D_bad = D
        E_bad = 0.0_wp
        call mfi_cpttrf(D_bad, E_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short e not rejected by mfi_cpttrf")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zpttrf_gpu
    use f77_lapack, only: zpttrf, f77_pttrf
    use mfi_blas
    use mfi_lapack, only: mfi_pttrf, mfi_zpttrf

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    real(REAL64) :: D(N), D_rf(N), D_mfi(N)
    complex(REAL64) :: E(N-1), E_rf(N-1), E_mfi(N-1)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Positive definite tridiagonal matrix (d=4, e=-1)
    D = 4.0_wp
    E = -1.0_wp

    ! Test f77 interface
    D_rf = D
    E_rf = E
    call zpttrf(N, D_rf, E_rf, info_rf)
    call assert(info_rf == 0, "f77 zpttrf failed")

    ! Test mfi interface
    D_mfi = D
    E_mfi = E
    call mfi_zpttrf(D_mfi, E_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(E_mfi - E_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_zpttrf")

    ! Test the generic entry point
    D_mfi = D
    E_mfi = E
    call mfi_pttrf(D_mfi, E_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(E_mfi - E_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_pttrf")

    ! n=1 (empty E) is valid and a non-positive-definite matrix reports info > 0
    block
        real(REAL64) :: D1(1), D_neg(N)
        complex(REAL64) :: E0(0), E_neg(N-1)
        integer :: info1
        D1 = 2.0_wp
        call mfi_zpttrf(D1, E0, info=info1)
        call assert(info1 == 0 .and. abs(D1(1) - 2.0_wp) < sqrt(epsilon(1.0_wp)), &
            "n=1 results differ for mfi_zpttrf")
        D_neg = -1.0_wp
        E_neg = 0.0_wp
        call mfi_zpttrf(D_neg, E_neg, info=info1)
        call assert(info1 > 0, "non-positive-definite matrix not reported by mfi_zpttrf")
    end block

    ! Short E must be rejected
    block
        real(REAL64) :: D_bad(N)
        complex(REAL64) :: E_bad(1)
        D_bad = D
        E_bad = 0.0_wp
        call mfi_zpttrf(D_bad, E_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short e not rejected by mfi_zpttrf")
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


