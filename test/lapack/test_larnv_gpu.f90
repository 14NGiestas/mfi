  program test_larnv_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: slarnv, dlarnv, clarnv, zlarnv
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
 call test_slarnv_gpu 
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
        "testing [31ms[0m mfi_larnv ([32mGPU[0m) against [31mslarnv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dlarnv_gpu 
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
        "testing [32md[0m mfi_larnv ([32mGPU[0m) against [32mdlarnv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_clarnv_gpu 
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
        "testing [34mc[0m mfi_larnv ([32mGPU[0m) against [34mclarnv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zlarnv_gpu 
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
        "testing [33mz[0m mfi_larnv ([32mGPU[0m) against [33mzlarnv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_slarnv_gpu
    use f77_lapack, only: slarnv
    use mfi_lapack, only: mfi_larnv

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 10
    integer :: iseed_rf(4), iseed_mfi(4)
    real(REAL32) :: x_rf(N), x_mfi(N)

    iseed_rf = [1, 2, 3, 5]
    iseed_mfi = iseed_rf
    x_rf = 0.0_wp
    x_mfi = 0.0_wp

    call slarnv(3, iseed_rf, N, x_rf)
    call mfi_larnv(3, iseed_mfi, x_mfi)

    call assert(all(iseed_mfi == iseed_rf), "iseed mismatch for mfi_larnv")
    call assert(all(abs(x_mfi - x_rf) <= 0.0_wp), "different result for mfi_larnv")

    ! different idist
    iseed_rf = [1, 2, 3, 5]
    iseed_mfi = iseed_rf
    x_rf = 0.0_wp
    x_mfi = 0.0_wp
    call slarnv(1, iseed_rf, N, x_rf)
    call mfi_larnv(1, iseed_mfi, x_mfi)
    call assert(all(iseed_mfi == iseed_rf), "iseed mismatch for mfi_larnv (idist=1)")
    call assert(all(abs(x_mfi - x_rf) <= 0.0_wp), "different result for mfi_larnv (idist=1)")

    block
        integer :: s(4)
        real(REAL32) :: x0(0)
        s = [1, 2, 3, 5]
        call mfi_larnv(2, s, x0)
    end block
end subroutine
subroutine test_dlarnv_gpu
    use f77_lapack, only: dlarnv
    use mfi_lapack, only: mfi_larnv

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 10
    integer :: iseed_rf(4), iseed_mfi(4)
    real(REAL64) :: x_rf(N), x_mfi(N)

    iseed_rf = [1, 2, 3, 5]
    iseed_mfi = iseed_rf
    x_rf = 0.0_wp
    x_mfi = 0.0_wp

    call dlarnv(3, iseed_rf, N, x_rf)
    call mfi_larnv(3, iseed_mfi, x_mfi)

    call assert(all(iseed_mfi == iseed_rf), "iseed mismatch for mfi_larnv")
    call assert(all(abs(x_mfi - x_rf) <= 0.0_wp), "different result for mfi_larnv")

    ! different idist
    iseed_rf = [1, 2, 3, 5]
    iseed_mfi = iseed_rf
    x_rf = 0.0_wp
    x_mfi = 0.0_wp
    call dlarnv(1, iseed_rf, N, x_rf)
    call mfi_larnv(1, iseed_mfi, x_mfi)
    call assert(all(iseed_mfi == iseed_rf), "iseed mismatch for mfi_larnv (idist=1)")
    call assert(all(abs(x_mfi - x_rf) <= 0.0_wp), "different result for mfi_larnv (idist=1)")

    block
        integer :: s(4)
        real(REAL64) :: x0(0)
        s = [1, 2, 3, 5]
        call mfi_larnv(2, s, x0)
    end block
end subroutine
subroutine test_clarnv_gpu
    use f77_lapack, only: clarnv
    use mfi_lapack, only: mfi_larnv

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 10
    integer :: iseed_rf(4), iseed_mfi(4)
    complex(REAL32) :: x_rf(N), x_mfi(N)

    iseed_rf = [1, 2, 3, 5]
    iseed_mfi = iseed_rf
    x_rf = 0.0_wp
    x_mfi = 0.0_wp

    call clarnv(3, iseed_rf, N, x_rf)
    call mfi_larnv(3, iseed_mfi, x_mfi)

    call assert(all(iseed_mfi == iseed_rf), "iseed mismatch for mfi_larnv")
    call assert(all(abs(x_mfi - x_rf) <= 0.0_wp), "different result for mfi_larnv")

    ! different idist
    iseed_rf = [1, 2, 3, 5]
    iseed_mfi = iseed_rf
    x_rf = 0.0_wp
    x_mfi = 0.0_wp
    call clarnv(1, iseed_rf, N, x_rf)
    call mfi_larnv(1, iseed_mfi, x_mfi)
    call assert(all(iseed_mfi == iseed_rf), "iseed mismatch for mfi_larnv (idist=1)")
    call assert(all(abs(x_mfi - x_rf) <= 0.0_wp), "different result for mfi_larnv (idist=1)")

    block
        integer :: s(4)
        complex(REAL32) :: x0(0)
        s = [1, 2, 3, 5]
        call mfi_larnv(2, s, x0)
    end block
end subroutine
subroutine test_zlarnv_gpu
    use f77_lapack, only: zlarnv
    use mfi_lapack, only: mfi_larnv

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 10
    integer :: iseed_rf(4), iseed_mfi(4)
    complex(REAL64) :: x_rf(N), x_mfi(N)

    iseed_rf = [1, 2, 3, 5]
    iseed_mfi = iseed_rf
    x_rf = 0.0_wp
    x_mfi = 0.0_wp

    call zlarnv(3, iseed_rf, N, x_rf)
    call mfi_larnv(3, iseed_mfi, x_mfi)

    call assert(all(iseed_mfi == iseed_rf), "iseed mismatch for mfi_larnv")
    call assert(all(abs(x_mfi - x_rf) <= 0.0_wp), "different result for mfi_larnv")

    ! different idist
    iseed_rf = [1, 2, 3, 5]
    iseed_mfi = iseed_rf
    x_rf = 0.0_wp
    x_mfi = 0.0_wp
    call zlarnv(1, iseed_rf, N, x_rf)
    call mfi_larnv(1, iseed_mfi, x_mfi)
    call assert(all(iseed_mfi == iseed_rf), "iseed mismatch for mfi_larnv (idist=1)")
    call assert(all(abs(x_mfi - x_rf) <= 0.0_wp), "different result for mfi_larnv (idist=1)")

    block
        integer :: s(4)
        complex(REAL64) :: x0(0)
        s = [1, 2, 3, 5]
        call mfi_larnv(2, s, x0)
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


