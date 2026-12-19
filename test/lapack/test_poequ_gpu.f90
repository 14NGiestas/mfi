  program test_poequ_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: spoequ, dpoequ, cpoequ, zpoequ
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
 call test_spoequ_gpu 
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
        "testing [31ms[0m mfi_poequ ([32mGPU[0m) against [31mspoequ[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dpoequ_gpu 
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
        "testing [32md[0m mfi_poequ ([32mGPU[0m) against [32mdpoequ[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cpoequ_gpu 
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
        "testing [34mc[0m mfi_poequ ([32mGPU[0m) against [34mcpoequ[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zpoequ_gpu 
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
        "testing [33mz[0m mfi_poequ ([32mGPU[0m) against [33mzpoequ[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_spoequ_gpu
    use f77_lapack, only: spoequ
    use mfi_blas
    use mfi_lapack, only: mfi_poequ

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    real(REAL32) :: A(N,N)
    real(REAL32) :: S_rf(N), S_mfi(N), sc_rf, sc_mfi, am_rf, am_mfi
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Symmetric matrix with a large spread of diagonal magnitudes
    A = 0.0_wp
    A(1,1) = 4.0_wp
    A(2,2) = 0.25_wp
    A(3,3) = 100.0_wp
    A(4,4) = 1.0_wp
    A(1,2) = 1.0_wp
    A(2,1) = 1.0_wp
    A(3,4) = 2.0_wp
    A(4,3) = 2.0_wp

    call spoequ(N, A, N, S_rf, sc_rf, am_rf, info_rf)
    call assert(info_rf == 0, "f77 spoequ failed")

    call mfi_poequ(A, S_mfi, scond=sc_mfi, amax=am_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(S_mfi - S_rf) < sqrt(epsilon(1.0_wp))) .and. &
                abs(sc_mfi - sc_rf) < sqrt(epsilon(1.0_wp)) .and. &
                abs(am_mfi - am_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_poequ")

    ! Diagnostics omitted
    S_mfi = -1.0_wp
    call mfi_poequ(A, S_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(S_mfi - S_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_poequ without diagnostics")

    ! Not positive definite: info = i
    A(2,2) = 0.0_wp
    call spoequ(N, A, N, S_rf, sc_rf, am_rf, info_rf)
    call mfi_poequ(A, S_mfi, info=info_mfi)
    call assert(info_rf == 2 .and. info_mfi == info_rf, &
                "non-positive diagonal not reported by mfi_poequ")

    ! Error paths
    call mfi_poequ(A(1:N-1,:), S_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short a not rejected by mfi_poequ")
    call mfi_poequ(A, S_mfi(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short s not rejected by mfi_poequ")

    call mfi_poequ(A(1:0,1:0), S_mfi(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_poequ")

    call mfi_force_cpu()
end subroutine
subroutine test_dpoequ_gpu
    use f77_lapack, only: dpoequ
    use mfi_blas
    use mfi_lapack, only: mfi_poequ

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    real(REAL64) :: A(N,N)
    real(REAL64) :: S_rf(N), S_mfi(N), sc_rf, sc_mfi, am_rf, am_mfi
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Symmetric matrix with a large spread of diagonal magnitudes
    A = 0.0_wp
    A(1,1) = 4.0_wp
    A(2,2) = 0.25_wp
    A(3,3) = 100.0_wp
    A(4,4) = 1.0_wp
    A(1,2) = 1.0_wp
    A(2,1) = 1.0_wp
    A(3,4) = 2.0_wp
    A(4,3) = 2.0_wp

    call dpoequ(N, A, N, S_rf, sc_rf, am_rf, info_rf)
    call assert(info_rf == 0, "f77 dpoequ failed")

    call mfi_poequ(A, S_mfi, scond=sc_mfi, amax=am_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(S_mfi - S_rf) < sqrt(epsilon(1.0_wp))) .and. &
                abs(sc_mfi - sc_rf) < sqrt(epsilon(1.0_wp)) .and. &
                abs(am_mfi - am_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_poequ")

    ! Diagnostics omitted
    S_mfi = -1.0_wp
    call mfi_poequ(A, S_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(S_mfi - S_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_poequ without diagnostics")

    ! Not positive definite: info = i
    A(2,2) = 0.0_wp
    call dpoequ(N, A, N, S_rf, sc_rf, am_rf, info_rf)
    call mfi_poequ(A, S_mfi, info=info_mfi)
    call assert(info_rf == 2 .and. info_mfi == info_rf, &
                "non-positive diagonal not reported by mfi_poequ")

    ! Error paths
    call mfi_poequ(A(1:N-1,:), S_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short a not rejected by mfi_poequ")
    call mfi_poequ(A, S_mfi(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short s not rejected by mfi_poequ")

    call mfi_poequ(A(1:0,1:0), S_mfi(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_poequ")

    call mfi_force_cpu()
end subroutine
subroutine test_cpoequ_gpu
    use f77_lapack, only: cpoequ
    use mfi_blas
    use mfi_lapack, only: mfi_poequ

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    complex(REAL32) :: A(N,N)
    real(REAL32) :: S_rf(N), S_mfi(N), sc_rf, sc_mfi, am_rf, am_mfi
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Symmetric matrix with a large spread of diagonal magnitudes
    A = 0.0_wp
    A(1,1) = 4.0_wp
    A(2,2) = 0.25_wp
    A(3,3) = 100.0_wp
    A(4,4) = 1.0_wp
    A(1,2) = 1.0_wp
    A(2,1) = 1.0_wp
    A(3,4) = 2.0_wp
    A(4,3) = 2.0_wp

    call cpoequ(N, A, N, S_rf, sc_rf, am_rf, info_rf)
    call assert(info_rf == 0, "f77 cpoequ failed")

    call mfi_poequ(A, S_mfi, scond=sc_mfi, amax=am_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(S_mfi - S_rf) < sqrt(epsilon(1.0_wp))) .and. &
                abs(sc_mfi - sc_rf) < sqrt(epsilon(1.0_wp)) .and. &
                abs(am_mfi - am_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_poequ")

    ! Diagnostics omitted
    S_mfi = -1.0_wp
    call mfi_poequ(A, S_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(S_mfi - S_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_poequ without diagnostics")

    ! Not positive definite: info = i
    A(2,2) = 0.0_wp
    call cpoequ(N, A, N, S_rf, sc_rf, am_rf, info_rf)
    call mfi_poequ(A, S_mfi, info=info_mfi)
    call assert(info_rf == 2 .and. info_mfi == info_rf, &
                "non-positive diagonal not reported by mfi_poequ")

    ! Error paths
    call mfi_poequ(A(1:N-1,:), S_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short a not rejected by mfi_poequ")
    call mfi_poequ(A, S_mfi(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short s not rejected by mfi_poequ")

    call mfi_poequ(A(1:0,1:0), S_mfi(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_poequ")

    call mfi_force_cpu()
end subroutine
subroutine test_zpoequ_gpu
    use f77_lapack, only: zpoequ
    use mfi_blas
    use mfi_lapack, only: mfi_poequ

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    complex(REAL64) :: A(N,N)
    real(REAL64) :: S_rf(N), S_mfi(N), sc_rf, sc_mfi, am_rf, am_mfi
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Symmetric matrix with a large spread of diagonal magnitudes
    A = 0.0_wp
    A(1,1) = 4.0_wp
    A(2,2) = 0.25_wp
    A(3,3) = 100.0_wp
    A(4,4) = 1.0_wp
    A(1,2) = 1.0_wp
    A(2,1) = 1.0_wp
    A(3,4) = 2.0_wp
    A(4,3) = 2.0_wp

    call zpoequ(N, A, N, S_rf, sc_rf, am_rf, info_rf)
    call assert(info_rf == 0, "f77 zpoequ failed")

    call mfi_poequ(A, S_mfi, scond=sc_mfi, amax=am_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(S_mfi - S_rf) < sqrt(epsilon(1.0_wp))) .and. &
                abs(sc_mfi - sc_rf) < sqrt(epsilon(1.0_wp)) .and. &
                abs(am_mfi - am_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_poequ")

    ! Diagnostics omitted
    S_mfi = -1.0_wp
    call mfi_poequ(A, S_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(S_mfi - S_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_poequ without diagnostics")

    ! Not positive definite: info = i
    A(2,2) = 0.0_wp
    call zpoequ(N, A, N, S_rf, sc_rf, am_rf, info_rf)
    call mfi_poequ(A, S_mfi, info=info_mfi)
    call assert(info_rf == 2 .and. info_mfi == info_rf, &
                "non-positive diagonal not reported by mfi_poequ")

    ! Error paths
    call mfi_poequ(A(1:N-1,:), S_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short a not rejected by mfi_poequ")
    call mfi_poequ(A, S_mfi(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short s not rejected by mfi_poequ")

    call mfi_poequ(A(1:0,1:0), S_mfi(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_poequ")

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


