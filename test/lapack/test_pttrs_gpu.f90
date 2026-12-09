  program test_pttrs_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: spttrs, dpttrs, cpttrs, zpttrs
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
 call test_spttrs_gpu 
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
        "testing [31ms[0m mfi_pttrs ([32mGPU[0m) against [31mspttrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dpttrs_gpu 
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
        "testing [32md[0m mfi_pttrs ([32mGPU[0m) against [32mdpttrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cpttrs_gpu 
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
        "testing [34mc[0m mfi_pttrs ([32mGPU[0m) against [34mcpttrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zpttrs_gpu 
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
        "testing [33mz[0m mfi_pttrs ([32mGPU[0m) against [33mzpttrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_spttrs_gpu
    use f77_lapack, only: spttrs, f77_pttrs, spttrf
    use mfi_blas
    use mfi_lapack, only: mfi_pttrs, mfi_spttrs, mfi_pttrf

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2
    real(REAL32) :: D(N)
    real(REAL32) :: E(N-1), B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    real(REAL32) :: E_rf(N-1)
    real(REAL32) :: D_rf(N), D_mfi(N)
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! Positive definite tridiagonal matrix and two right-hand sides
    D = 4.0_wp
    E = -1.0_wp
    B = reshape([1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp, &
                -1.0_wp, 0.5_wp, 2.0_wp, 1.0_wp], [N,NRHS])

    ! Reference: factor with f77 pttrf, then solve
    D_rf = D
    E_rf = E
    call spttrf(N, D_rf, E_rf, info)
    call assert(info == 0, "f77 spttrf failed")
    B_rf = B
    call spttrs(N, NRHS, D_rf, E_rf, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 spttrs failed")

    ! MFI: factor with the wrapper, then solve with the specific and generic
    D_mfi = D
    call mfi_pttrf(D_mfi, E, info=info_mfi)
    call assert(info_mfi == 0, "mfi_pttrf failed")
    B_mfi = B
    call mfi_spttrs(D_mfi, E, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_spttrs")

    B_mfi = B
    call mfi_pttrs(D_mfi, E, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_pttrs")

    ! Undersized E or B must be rejected
    block
        real(REAL32) :: E_bad(1), B_bad(1,NRHS)
        E_bad = 0.0_wp
        B_bad = 0.0_wp
        call mfi_spttrs(D_mfi, E_bad, B_mfi, info=info_mfi)
        call assert(info_mfi == -1001, "short e not rejected by mfi_spttrs")
        call mfi_spttrs(D_mfi, E, B_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short b not rejected by mfi_spttrs")
    end block

    ! n=1 (empty E) is valid
    block
        real(REAL32) :: D1(1), D1_rf(1)
        real(REAL32) :: E0(0), B1(1,NRHS), B1_rf(1,NRHS)
        integer :: info1
        D1 = 2.0_wp
        B1 = 1.0_wp
        D1_rf = D1
        B1_rf = B1
        call spttrf(1, D1_rf, E0, info1)
        call spttrs(1, NRHS, D1_rf, E0, B1_rf, 1, info1)
        call mfi_pttrf(D1, E0, info=info1)
        call mfi_spttrs(D1, E0, B1, info=info1)
        call assert(all(abs(B1 - B1_rf) < sqrt(epsilon(1.0_wp))), &
            "n=1 results differ for mfi_spttrs")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dpttrs_gpu
    use f77_lapack, only: dpttrs, f77_pttrs, dpttrf
    use mfi_blas
    use mfi_lapack, only: mfi_pttrs, mfi_dpttrs, mfi_pttrf

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2
    real(REAL64) :: D(N)
    real(REAL64) :: E(N-1), B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    real(REAL64) :: E_rf(N-1)
    real(REAL64) :: D_rf(N), D_mfi(N)
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! Positive definite tridiagonal matrix and two right-hand sides
    D = 4.0_wp
    E = -1.0_wp
    B = reshape([1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp, &
                -1.0_wp, 0.5_wp, 2.0_wp, 1.0_wp], [N,NRHS])

    ! Reference: factor with f77 pttrf, then solve
    D_rf = D
    E_rf = E
    call dpttrf(N, D_rf, E_rf, info)
    call assert(info == 0, "f77 dpttrf failed")
    B_rf = B
    call dpttrs(N, NRHS, D_rf, E_rf, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 dpttrs failed")

    ! MFI: factor with the wrapper, then solve with the specific and generic
    D_mfi = D
    call mfi_pttrf(D_mfi, E, info=info_mfi)
    call assert(info_mfi == 0, "mfi_pttrf failed")
    B_mfi = B
    call mfi_dpttrs(D_mfi, E, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dpttrs")

    B_mfi = B
    call mfi_pttrs(D_mfi, E, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_pttrs")

    ! Undersized E or B must be rejected
    block
        real(REAL64) :: E_bad(1), B_bad(1,NRHS)
        E_bad = 0.0_wp
        B_bad = 0.0_wp
        call mfi_dpttrs(D_mfi, E_bad, B_mfi, info=info_mfi)
        call assert(info_mfi == -1001, "short e not rejected by mfi_dpttrs")
        call mfi_dpttrs(D_mfi, E, B_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short b not rejected by mfi_dpttrs")
    end block

    ! n=1 (empty E) is valid
    block
        real(REAL64) :: D1(1), D1_rf(1)
        real(REAL64) :: E0(0), B1(1,NRHS), B1_rf(1,NRHS)
        integer :: info1
        D1 = 2.0_wp
        B1 = 1.0_wp
        D1_rf = D1
        B1_rf = B1
        call dpttrf(1, D1_rf, E0, info1)
        call dpttrs(1, NRHS, D1_rf, E0, B1_rf, 1, info1)
        call mfi_pttrf(D1, E0, info=info1)
        call mfi_dpttrs(D1, E0, B1, info=info1)
        call assert(all(abs(B1 - B1_rf) < sqrt(epsilon(1.0_wp))), &
            "n=1 results differ for mfi_dpttrs")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_cpttrs_gpu
    use f77_lapack, only: cpttrs, f77_pttrs, cpttrf
    use mfi_blas
    use mfi_lapack, only: mfi_pttrs, mfi_cpttrs, mfi_pttrf

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2
    real(REAL32) :: D(N)
    complex(REAL32) :: E(N-1), B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    complex(REAL32) :: E_rf(N-1)
    real(REAL32) :: D_rf(N), D_mfi(N)
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! Positive definite tridiagonal matrix and two right-hand sides
    D = 4.0_wp
    E = -1.0_wp
    B = reshape([1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp, &
                -1.0_wp, 0.5_wp, 2.0_wp, 1.0_wp], [N,NRHS])

    ! Reference: factor with f77 pttrf, then solve
    D_rf = D
    E_rf = E
    call cpttrf(N, D_rf, E_rf, info)
    call assert(info == 0, "f77 cpttrf failed")
    B_rf = B
    call cpttrs('U', N, NRHS, D_rf, E_rf, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 cpttrs failed")

    ! MFI: factor with the wrapper, then solve with the specific and generic
    D_mfi = D
    call mfi_pttrf(D_mfi, E, info=info_mfi)
    call assert(info_mfi == 0, "mfi_pttrf failed")
    B_mfi = B
    call mfi_cpttrs(D_mfi, E, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_cpttrs")

    B_mfi = B
    call mfi_pttrs(D_mfi, E, B_mfi, uplo='U', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_pttrs")

    ! Undersized E or B must be rejected
    block
        complex(REAL32) :: E_bad(1), B_bad(1,NRHS)
        E_bad = 0.0_wp
        B_bad = 0.0_wp
        call mfi_cpttrs(D_mfi, E_bad, B_mfi, info=info_mfi)
        call assert(info_mfi == -1001, "short e not rejected by mfi_cpttrs")
        call mfi_cpttrs(D_mfi, E, B_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short b not rejected by mfi_cpttrs")
    end block

    ! n=1 (empty E) is valid
    block
        real(REAL32) :: D1(1), D1_rf(1)
        complex(REAL32) :: E0(0), B1(1,NRHS), B1_rf(1,NRHS)
        integer :: info1
        D1 = 2.0_wp
        B1 = 1.0_wp
        D1_rf = D1
        B1_rf = B1
        call cpttrf(1, D1_rf, E0, info1)
        call cpttrs('U', 1, NRHS, D1_rf, E0, B1_rf, 1, info1)
        call mfi_pttrf(D1, E0, info=info1)
        call mfi_cpttrs(D1, E0, B1, info=info1)
        call assert(all(abs(B1 - B1_rf) < sqrt(epsilon(1.0_wp))), &
            "n=1 results differ for mfi_cpttrs")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zpttrs_gpu
    use f77_lapack, only: zpttrs, f77_pttrs, zpttrf
    use mfi_blas
    use mfi_lapack, only: mfi_pttrs, mfi_zpttrs, mfi_pttrf

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2
    real(REAL64) :: D(N)
    complex(REAL64) :: E(N-1), B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    complex(REAL64) :: E_rf(N-1)
    real(REAL64) :: D_rf(N), D_mfi(N)
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! Positive definite tridiagonal matrix and two right-hand sides
    D = 4.0_wp
    E = -1.0_wp
    B = reshape([1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp, &
                -1.0_wp, 0.5_wp, 2.0_wp, 1.0_wp], [N,NRHS])

    ! Reference: factor with f77 pttrf, then solve
    D_rf = D
    E_rf = E
    call zpttrf(N, D_rf, E_rf, info)
    call assert(info == 0, "f77 zpttrf failed")
    B_rf = B
    call zpttrs('U', N, NRHS, D_rf, E_rf, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 zpttrs failed")

    ! MFI: factor with the wrapper, then solve with the specific and generic
    D_mfi = D
    call mfi_pttrf(D_mfi, E, info=info_mfi)
    call assert(info_mfi == 0, "mfi_pttrf failed")
    B_mfi = B
    call mfi_zpttrs(D_mfi, E, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_zpttrs")

    B_mfi = B
    call mfi_pttrs(D_mfi, E, B_mfi, uplo='U', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_pttrs")

    ! Undersized E or B must be rejected
    block
        complex(REAL64) :: E_bad(1), B_bad(1,NRHS)
        E_bad = 0.0_wp
        B_bad = 0.0_wp
        call mfi_zpttrs(D_mfi, E_bad, B_mfi, info=info_mfi)
        call assert(info_mfi == -1001, "short e not rejected by mfi_zpttrs")
        call mfi_zpttrs(D_mfi, E, B_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short b not rejected by mfi_zpttrs")
    end block

    ! n=1 (empty E) is valid
    block
        real(REAL64) :: D1(1), D1_rf(1)
        complex(REAL64) :: E0(0), B1(1,NRHS), B1_rf(1,NRHS)
        integer :: info1
        D1 = 2.0_wp
        B1 = 1.0_wp
        D1_rf = D1
        B1_rf = B1
        call zpttrf(1, D1_rf, E0, info1)
        call zpttrs('U', 1, NRHS, D1_rf, E0, B1_rf, 1, info1)
        call mfi_pttrf(D1, E0, info=info1)
        call mfi_zpttrs(D1, E0, B1, info=info1)
        call assert(all(abs(B1 - B1_rf) < sqrt(epsilon(1.0_wp))), &
            "n=1 results differ for mfi_zpttrs")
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


