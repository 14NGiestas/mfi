  program test_lasrt_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: slasrt, dlasrt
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
 call test_slasrt_gpu 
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
        "testing [31ms[0m mfi_lasrt ([32mGPU[0m) against [31mslasrt[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dlasrt_gpu 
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
        "testing [32md[0m mfi_lasrt ([32mGPU[0m) against [32mdlasrt[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_slasrt_gpu
    use f77_lapack, only: slasrt
    use mfi_lapack, only: mfi_lasrt

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 6
    real(wp) :: d_rf(N), d_mfi(N)
    integer :: info_rf, info_mfi

    ! increasing
    d_rf = [3.0_wp, 1.0_wp, 4.0_wp, 1.0_wp, 5.0_wp, 2.0_wp]
    d_mfi = d_rf
    call slasrt('I', N, d_rf, info_rf)
    call mfi_lasrt(d_mfi, id='I', info=info_mfi)
    call assert(info_rf == 0, "f77 info /= 0 for slasrt")
    call assert(info_mfi == 0, "mfi info /= 0 for mfi_lasrt")
    call assert(all(abs(d_mfi-d_rf) <= 0.0_wp), "different result for mfi_lasrt (I)")

    ! decreasing
    d_rf = [3.0_wp, 1.0_wp, 4.0_wp, 1.0_wp, 5.0_wp, 2.0_wp]
    d_mfi = d_rf
    call slasrt('D', N, d_rf, info_rf)
    call mfi_lasrt(d_mfi, id='D', info=info_mfi)
    call assert(info_rf == 0, "f77 info /= 0 for slasrt (D)")
    call assert(info_mfi == 0, "mfi info /= 0 for mfi_lasrt (D)")
    call assert(all(abs(d_mfi-d_rf) <= 0.0_wp), "different result for mfi_lasrt (D)")

    ! default id='I'
    d_rf = [2.0_wp, 1.0_wp, 3.0_wp, 0.0_wp, -1.0_wp, 5.0_wp]
    d_mfi = d_rf
    call slasrt('I', N, d_rf, info_rf)
    call mfi_lasrt(d_mfi, info=info_mfi)
    call assert(info_rf == 0, "f77 info /= 0 for slasrt (default)")
    call assert(info_mfi == 0, "mfi default id failed for mfi_lasrt")
    call assert(all(abs(d_mfi-d_rf) <= 0.0_wp), "default id mismatch for mfi_lasrt")

    ! lowercase id
    d_rf = [2.0_wp, 1.0_wp, 3.0_wp, 0.0_wp, -1.0_wp, 5.0_wp]
    d_mfi = d_rf
    call slasrt('i', N, d_rf, info_rf)
    call mfi_lasrt(d_mfi, id='i', info=info_mfi)
    call assert(info_rf == 0, "f77 info /= 0 for slasrt (i)")
    call assert(info_mfi == 0, "mfi info /= 0 for mfi_lasrt (i)")
    call assert(all(abs(d_mfi-d_rf) <= 0.0_wp), "lowercase id mismatch for mfi_lasrt")

    ! n=0
    block
        real(wp) :: d0(0)
        integer :: i0
        call mfi_lasrt(d0, info=i0)
        call assert(i0 == 0, "n=0 failed for mfi_lasrt")
    end block

    ! invalid id
    block
        real(wp) :: db(3)
        integer :: ib
        db = [1.0_wp, 2.0_wp, 3.0_wp]
        call mfi_lasrt(db, id='X', info=ib)
        call assert(ib == -1001, "invalid id not detected for mfi_lasrt")
    end block
end subroutine
subroutine test_dlasrt_gpu
    use f77_lapack, only: dlasrt
    use mfi_lapack, only: mfi_lasrt

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 6
    real(wp) :: d_rf(N), d_mfi(N)
    integer :: info_rf, info_mfi

    ! increasing
    d_rf = [3.0_wp, 1.0_wp, 4.0_wp, 1.0_wp, 5.0_wp, 2.0_wp]
    d_mfi = d_rf
    call dlasrt('I', N, d_rf, info_rf)
    call mfi_lasrt(d_mfi, id='I', info=info_mfi)
    call assert(info_rf == 0, "f77 info /= 0 for dlasrt")
    call assert(info_mfi == 0, "mfi info /= 0 for mfi_lasrt")
    call assert(all(abs(d_mfi-d_rf) <= 0.0_wp), "different result for mfi_lasrt (I)")

    ! decreasing
    d_rf = [3.0_wp, 1.0_wp, 4.0_wp, 1.0_wp, 5.0_wp, 2.0_wp]
    d_mfi = d_rf
    call dlasrt('D', N, d_rf, info_rf)
    call mfi_lasrt(d_mfi, id='D', info=info_mfi)
    call assert(info_rf == 0, "f77 info /= 0 for dlasrt (D)")
    call assert(info_mfi == 0, "mfi info /= 0 for mfi_lasrt (D)")
    call assert(all(abs(d_mfi-d_rf) <= 0.0_wp), "different result for mfi_lasrt (D)")

    ! default id='I'
    d_rf = [2.0_wp, 1.0_wp, 3.0_wp, 0.0_wp, -1.0_wp, 5.0_wp]
    d_mfi = d_rf
    call dlasrt('I', N, d_rf, info_rf)
    call mfi_lasrt(d_mfi, info=info_mfi)
    call assert(info_rf == 0, "f77 info /= 0 for dlasrt (default)")
    call assert(info_mfi == 0, "mfi default id failed for mfi_lasrt")
    call assert(all(abs(d_mfi-d_rf) <= 0.0_wp), "default id mismatch for mfi_lasrt")

    ! lowercase id
    d_rf = [2.0_wp, 1.0_wp, 3.0_wp, 0.0_wp, -1.0_wp, 5.0_wp]
    d_mfi = d_rf
    call dlasrt('i', N, d_rf, info_rf)
    call mfi_lasrt(d_mfi, id='i', info=info_mfi)
    call assert(info_rf == 0, "f77 info /= 0 for dlasrt (i)")
    call assert(info_mfi == 0, "mfi info /= 0 for mfi_lasrt (i)")
    call assert(all(abs(d_mfi-d_rf) <= 0.0_wp), "lowercase id mismatch for mfi_lasrt")

    ! n=0
    block
        real(wp) :: d0(0)
        integer :: i0
        call mfi_lasrt(d0, info=i0)
        call assert(i0 == 0, "n=0 failed for mfi_lasrt")
    end block

    ! invalid id
    block
        real(wp) :: db(3)
        integer :: ib
        db = [1.0_wp, 2.0_wp, 3.0_wp]
        call mfi_lasrt(db, id='X', info=ib)
        call assert(ib == -1001, "invalid id not detected for mfi_lasrt")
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


