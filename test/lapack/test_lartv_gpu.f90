  program test_lartv_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: slartv, dlartv, clartv, zlartv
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
 call test_slartv_gpu 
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
        "testing [31ms[0m mfi_lartv ([32mGPU[0m) against [31mslartv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dlartv_gpu 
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
        "testing [32md[0m mfi_lartv ([32mGPU[0m) against [32mdlartv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_clartv_gpu 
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
        "testing [34mc[0m mfi_lartv ([32mGPU[0m) against [34mclartv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zlartv_gpu 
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
        "testing [33mz[0m mfi_lartv ([32mGPU[0m) against [33mzlartv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_slartv_gpu
    use f77_lapack, only: slartv
    use mfi_lapack, only: mfi_lartv

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    integer :: i
    real(REAL32) :: x(N), y(N), x_rf(N), y_rf(N), x_mfi(N), y_mfi(N)
    real(REAL32) :: c(N)
    real(REAL32) :: s(N)

    x = [1.0_wp, 2.0_wp, 3.0_wp]
    y = [4.0_wp, 5.0_wp, 6.0_wp]
    c = [0.6_wp, 0.8_wp, 1.0_wp]
    s = [0.8_wp, 0.6_wp, 0.0_wp]

    x_rf = x; y_rf = y
    x_mfi = x; y_mfi = y
    call slartv(N, x_rf, 1, y_rf, 1, c, s, 1)
    call mfi_lartv(x_mfi, y_mfi, c, s)

    call assert(all(abs(x_mfi-x_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp,abs(x_rf))), "x mismatch mfi_lartv")
    call assert(all(abs(y_mfi-y_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp,abs(y_rf))), "y mismatch mfi_lartv")

    block
        real(REAL32) :: x0(0), y0(0), s0(0)
        real(wp) :: c0(0)
        call mfi_lartv(x0, y0, c0, s0)
    end block
end subroutine
subroutine test_dlartv_gpu
    use f77_lapack, only: dlartv
    use mfi_lapack, only: mfi_lartv

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    integer :: i
    real(REAL64) :: x(N), y(N), x_rf(N), y_rf(N), x_mfi(N), y_mfi(N)
    real(REAL64) :: c(N)
    real(REAL64) :: s(N)

    x = [1.0_wp, 2.0_wp, 3.0_wp]
    y = [4.0_wp, 5.0_wp, 6.0_wp]
    c = [0.6_wp, 0.8_wp, 1.0_wp]
    s = [0.8_wp, 0.6_wp, 0.0_wp]

    x_rf = x; y_rf = y
    x_mfi = x; y_mfi = y
    call dlartv(N, x_rf, 1, y_rf, 1, c, s, 1)
    call mfi_lartv(x_mfi, y_mfi, c, s)

    call assert(all(abs(x_mfi-x_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp,abs(x_rf))), "x mismatch mfi_lartv")
    call assert(all(abs(y_mfi-y_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp,abs(y_rf))), "y mismatch mfi_lartv")

    block
        real(REAL64) :: x0(0), y0(0), s0(0)
        real(wp) :: c0(0)
        call mfi_lartv(x0, y0, c0, s0)
    end block
end subroutine
subroutine test_clartv_gpu
    use f77_lapack, only: clartv
    use mfi_lapack, only: mfi_lartv

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    integer :: i
    complex(REAL32) :: x(N), y(N), x_rf(N), y_rf(N), x_mfi(N), y_mfi(N)
    real(REAL32) :: c(N)
    complex(REAL32) :: s(N)

    x = [(cmplx(real(i,wp), 1.0_wp, wp), i=1,N)]
    y = [(cmplx(real(i+3,wp), -1.0_wp, wp), i=1,N)]
    c = [0.6_wp, 0.8_wp, 1.0_wp]
    s = [cmplx(0.8_wp, 0.1_wp, wp), cmplx(0.6_wp, -0.2_wp, wp), cmplx(0.0_wp, 0.0_wp, wp)]

    x_rf = x; y_rf = y
    x_mfi = x; y_mfi = y
    call clartv(N, x_rf, 1, y_rf, 1, c, s, 1)
    call mfi_lartv(x_mfi, y_mfi, c, s)

    call assert(all(abs(x_mfi-x_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp,abs(x_rf))), "x mismatch mfi_lartv")
    call assert(all(abs(y_mfi-y_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp,abs(y_rf))), "y mismatch mfi_lartv")

    block
        complex(REAL32) :: x0(0), y0(0), s0(0)
        real(wp) :: c0(0)
        call mfi_lartv(x0, y0, c0, s0)
    end block
end subroutine
subroutine test_zlartv_gpu
    use f77_lapack, only: zlartv
    use mfi_lapack, only: mfi_lartv

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    integer :: i
    complex(REAL64) :: x(N), y(N), x_rf(N), y_rf(N), x_mfi(N), y_mfi(N)
    real(REAL64) :: c(N)
    complex(REAL64) :: s(N)

    x = [(cmplx(real(i,wp), 1.0_wp, wp), i=1,N)]
    y = [(cmplx(real(i+3,wp), -1.0_wp, wp), i=1,N)]
    c = [0.6_wp, 0.8_wp, 1.0_wp]
    s = [cmplx(0.8_wp, 0.1_wp, wp), cmplx(0.6_wp, -0.2_wp, wp), cmplx(0.0_wp, 0.0_wp, wp)]

    x_rf = x; y_rf = y
    x_mfi = x; y_mfi = y
    call zlartv(N, x_rf, 1, y_rf, 1, c, s, 1)
    call mfi_lartv(x_mfi, y_mfi, c, s)

    call assert(all(abs(x_mfi-x_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp,abs(x_rf))), "x mismatch mfi_lartv")
    call assert(all(abs(y_mfi-y_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp,abs(y_rf))), "y mismatch mfi_lartv")

    block
        complex(REAL64) :: x0(0), y0(0), s0(0)
        real(wp) :: c0(0)
        call mfi_lartv(x0, y0, c0, s0)
    end block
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


