  program test_lacrt_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: clacrt, zlacrt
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
 call test_clacrt_gpu 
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
        "testing [34mc[0m mfi_lacrt ([32mGPU[0m) against [34mclacrt[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zlacrt_gpu 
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
        "testing [33mz[0m mfi_lacrt ([32mGPU[0m) against [33mzlacrt[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_clacrt_gpu
    use f77_lapack, only: clacrt
    use mfi_lapack, only: mfi_lacrt

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    integer :: i
    complex(REAL32) :: cx(N), cy(N), cx_rf(N), cy_rf(N), cx_mfi(N), cy_mfi(N), c, s

    cx = [ (cmplx(real(i,wp), -real(i,wp), wp), i=1,N) ]
    cy = [ (cmplx(real(i+1,wp), real(i,wp), wp), i=1,N) ]
    c = cmplx(0.6_wp, 0.0_wp, wp)
    s = cmplx(0.8_wp, 0.1_wp, wp)

    cx_rf = cx; cy_rf = cy
    cx_mfi = cx; cy_mfi = cy
    call clacrt(N, cx_rf, 1, cy_rf, 1, c, s)
    call mfi_lacrt(cx_mfi, cy_mfi, c, s)

    call assert(all(abs(cx_mfi-cx_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp,abs(cx_rf))), "cx mismatch mfi_lacrt")
    call assert(all(abs(cy_mfi-cy_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp,abs(cy_rf))), "cy mismatch mfi_lacrt")

    block
        complex(REAL32) :: x0(0), y0(0)
        call mfi_lacrt(x0, y0, c, s)
    end block
end subroutine
subroutine test_zlacrt_gpu
    use f77_lapack, only: zlacrt
    use mfi_lapack, only: mfi_lacrt

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    integer :: i
    complex(REAL64) :: cx(N), cy(N), cx_rf(N), cy_rf(N), cx_mfi(N), cy_mfi(N), c, s

    cx = [ (cmplx(real(i,wp), -real(i,wp), wp), i=1,N) ]
    cy = [ (cmplx(real(i+1,wp), real(i,wp), wp), i=1,N) ]
    c = cmplx(0.6_wp, 0.0_wp, wp)
    s = cmplx(0.8_wp, 0.1_wp, wp)

    cx_rf = cx; cy_rf = cy
    cx_mfi = cx; cy_mfi = cy
    call zlacrt(N, cx_rf, 1, cy_rf, 1, c, s)
    call mfi_lacrt(cx_mfi, cy_mfi, c, s)

    call assert(all(abs(cx_mfi-cx_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp,abs(cx_rf))), "cx mismatch mfi_lacrt")
    call assert(all(abs(cy_mfi-cy_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp,abs(cy_rf))), "cy mismatch mfi_lacrt")

    block
        complex(REAL64) :: x0(0), y0(0)
        call mfi_lacrt(x0, y0, c, s)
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


