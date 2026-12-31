  program test_laruv_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: slaruv, dlaruv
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
 call test_slaruv_gpu 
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
        "testing [31ms[0m mfi_laruv ([32mGPU[0m) against [31mslaruv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dlaruv_gpu 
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
        "testing [32md[0m mfi_laruv ([32mGPU[0m) against [32mdlaruv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_slaruv_gpu
    use f77_lapack, only: slaruv
    use mfi_lapack, only: mfi_laruv

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 10
    integer :: iseed_rf(4), iseed_mfi(4)
    real(wp) :: x_rf(N), x_mfi(N)

    iseed_rf = [1, 2, 3, 5]
    iseed_mfi = iseed_rf
    x_rf = 0.0_wp
    x_mfi = 0.0_wp

    call slaruv(iseed_rf, N, x_rf)
    call mfi_laruv(iseed_mfi, x_mfi)

    call assert(all(iseed_mfi == iseed_rf), "iseed mismatch for mfi_laruv")
    call assert(all(abs(x_mfi - x_rf) <= 0.0_wp), "different result for mfi_laruv")

    block
        integer :: s(4)
        real(wp) :: x0(0)
        s = [1, 2, 3, 5]
        call mfi_laruv(s, x0)
    end block
end subroutine
subroutine test_dlaruv_gpu
    use f77_lapack, only: dlaruv
    use mfi_lapack, only: mfi_laruv

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 10
    integer :: iseed_rf(4), iseed_mfi(4)
    real(wp) :: x_rf(N), x_mfi(N)

    iseed_rf = [1, 2, 3, 5]
    iseed_mfi = iseed_rf
    x_rf = 0.0_wp
    x_mfi = 0.0_wp

    call dlaruv(iseed_rf, N, x_rf)
    call mfi_laruv(iseed_mfi, x_mfi)

    call assert(all(iseed_mfi == iseed_rf), "iseed mismatch for mfi_laruv")
    call assert(all(abs(x_mfi - x_rf) <= 0.0_wp), "different result for mfi_laruv")

    block
        integer :: s(4)
        real(wp) :: x0(0)
        s = [1, 2, 3, 5]
        call mfi_laruv(s, x0)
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


