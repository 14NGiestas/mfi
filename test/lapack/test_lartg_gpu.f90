  program test_lartg_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: slartg, dlartg, clartg, zlartg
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
 call test_slartg_gpu 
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
        "testing [31ms[0m mfi_lartg ([32mGPU[0m) against [31mslartg[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dlartg_gpu 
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
        "testing [32md[0m mfi_lartg ([32mGPU[0m) against [32mdlartg[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_clartg_gpu 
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
        "testing [34mc[0m mfi_lartg ([32mGPU[0m) against [34mclartg[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zlartg_gpu 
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
        "testing [33mz[0m mfi_lartg ([32mGPU[0m) against [33mzlartg[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_slartg_gpu
    use f77_lapack, only: slartg
    use mfi_blas
    use mfi_lapack, only: mfi_lartg, mfi_slartg

    integer, parameter :: wp = REAL32
    real(REAL32) :: f, g
    real(REAL32) :: c_rf, c_mfi
    real(REAL32) :: s_rf, s_mfi, r_rf, r_mfi

    call mfi_force_gpu()

    f = 3.0_wp
    g = 4.0_wp
    call slartg(f, g, c_rf, s_rf, r_rf)
    call mfi_slartg(3.0_wp, 2.0_wp * 2.0_wp, c_mfi, s_mfi, r_mfi)
    ! Also exercise the public generic entry point
    call mfi_lartg(3.0_wp, 2.0_wp * 2.0_wp, c_mfi, s_mfi, r_mfi)
    call assert(abs(c_mfi - c_rf) < sqrt(epsilon(1.0_wp)) .and. &
        abs(s_mfi - s_rf) < sqrt(epsilon(1.0_wp)) .and. &
        abs(r_mfi - r_rf) < sqrt(epsilon(1.0_wp)), &
        "different results for mfi_slartg")

    ! The rotation must be orthogonal and annihilate g
    call assert(abs(c_mfi**2 + abs(s_mfi)**2 - 1.0_wp) < sqrt(epsilon(1.0_wp)), &
        "rotation is not orthogonal")
    call assert(abs(-s_mfi*f + c_mfi*g) < sqrt(epsilon(1.0_wp))*(abs(f) + abs(g)), &
        "rotation did not annihilate g")

    call mfi_force_cpu()
end subroutine
subroutine test_dlartg_gpu
    use f77_lapack, only: dlartg
    use mfi_blas
    use mfi_lapack, only: mfi_lartg, mfi_dlartg

    integer, parameter :: wp = REAL64
    real(REAL64) :: f, g
    real(REAL64) :: c_rf, c_mfi
    real(REAL64) :: s_rf, s_mfi, r_rf, r_mfi

    call mfi_force_gpu()

    f = 3.0_wp
    g = 4.0_wp
    call dlartg(f, g, c_rf, s_rf, r_rf)
    call mfi_dlartg(3.0_wp, 2.0_wp * 2.0_wp, c_mfi, s_mfi, r_mfi)
    ! Also exercise the public generic entry point
    call mfi_lartg(3.0_wp, 2.0_wp * 2.0_wp, c_mfi, s_mfi, r_mfi)
    call assert(abs(c_mfi - c_rf) < sqrt(epsilon(1.0_wp)) .and. &
        abs(s_mfi - s_rf) < sqrt(epsilon(1.0_wp)) .and. &
        abs(r_mfi - r_rf) < sqrt(epsilon(1.0_wp)), &
        "different results for mfi_dlartg")

    ! The rotation must be orthogonal and annihilate g
    call assert(abs(c_mfi**2 + abs(s_mfi)**2 - 1.0_wp) < sqrt(epsilon(1.0_wp)), &
        "rotation is not orthogonal")
    call assert(abs(-s_mfi*f + c_mfi*g) < sqrt(epsilon(1.0_wp))*(abs(f) + abs(g)), &
        "rotation did not annihilate g")

    call mfi_force_cpu()
end subroutine
subroutine test_clartg_gpu
    use f77_lapack, only: clartg
    use mfi_blas
    use mfi_lapack, only: mfi_lartg, mfi_clartg

    integer, parameter :: wp = REAL32
    complex(REAL32) :: f, g
    real(REAL32) :: c_rf, c_mfi
    complex(REAL32) :: s_rf, s_mfi, r_rf, r_mfi

    call mfi_force_gpu()

    f = 3.0_wp
    g = 4.0_wp
    call clartg(f, g, c_rf, s_rf, r_rf)
    call mfi_clartg(cmplx(3.0_wp, 0.0_wp, wp), 2.0_wp * cmplx(2.0_wp, 0.0_wp, wp), c_mfi, s_mfi, r_mfi)
    ! Also exercise the public generic entry point
    call mfi_lartg(cmplx(3.0_wp, 0.0_wp, wp), 2.0_wp * cmplx(2.0_wp, 0.0_wp, wp), c_mfi, s_mfi, r_mfi)
    call assert(abs(c_mfi - c_rf) < sqrt(epsilon(1.0_wp)) .and. &
        abs(s_mfi - s_rf) < sqrt(epsilon(1.0_wp)) .and. &
        abs(r_mfi - r_rf) < sqrt(epsilon(1.0_wp)), &
        "different results for mfi_clartg")

    ! The rotation must be orthogonal and annihilate g
    call assert(abs(c_mfi**2 + abs(s_mfi)**2 - 1.0_wp) < sqrt(epsilon(1.0_wp)), &
        "rotation is not orthogonal")
    call assert(abs(-conjg(s_mfi)*f + c_mfi*g) < sqrt(epsilon(1.0_wp))*(abs(f) + abs(g)), &
        "rotation did not annihilate g")

    call mfi_force_cpu()
end subroutine
subroutine test_zlartg_gpu
    use f77_lapack, only: zlartg
    use mfi_blas
    use mfi_lapack, only: mfi_lartg, mfi_zlartg

    integer, parameter :: wp = REAL64
    complex(REAL64) :: f, g
    real(REAL64) :: c_rf, c_mfi
    complex(REAL64) :: s_rf, s_mfi, r_rf, r_mfi

    call mfi_force_gpu()

    f = 3.0_wp
    g = 4.0_wp
    call zlartg(f, g, c_rf, s_rf, r_rf)
    call mfi_zlartg(cmplx(3.0_wp, 0.0_wp, wp), 2.0_wp * cmplx(2.0_wp, 0.0_wp, wp), c_mfi, s_mfi, r_mfi)
    ! Also exercise the public generic entry point
    call mfi_lartg(cmplx(3.0_wp, 0.0_wp, wp), 2.0_wp * cmplx(2.0_wp, 0.0_wp, wp), c_mfi, s_mfi, r_mfi)
    call assert(abs(c_mfi - c_rf) < sqrt(epsilon(1.0_wp)) .and. &
        abs(s_mfi - s_rf) < sqrt(epsilon(1.0_wp)) .and. &
        abs(r_mfi - r_rf) < sqrt(epsilon(1.0_wp)), &
        "different results for mfi_zlartg")

    ! The rotation must be orthogonal and annihilate g
    call assert(abs(c_mfi**2 + abs(s_mfi)**2 - 1.0_wp) < sqrt(epsilon(1.0_wp)), &
        "rotation is not orthogonal")
    call assert(abs(-conjg(s_mfi)*f + c_mfi*g) < sqrt(epsilon(1.0_wp))*(abs(f) + abs(g)), &
        "rotation did not annihilate g")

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


