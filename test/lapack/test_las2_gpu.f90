  program test_las2_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: slas2, dlas2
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
 call test_slas2_gpu 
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
        "testing [31ms[0m mfi_las2 ([32mGPU[0m) against [31mslas2[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dlas2_gpu 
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
        "testing [32md[0m mfi_las2 ([32mGPU[0m) against [32mdlas2[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_slas2_gpu
    use f77_lapack, only: slas2
    use mfi_lapack, only: mfi_las2

    integer, parameter :: wp = REAL32
    real(wp) :: f, g, h, smin_rf, smax_rf, smin_mfi, smax_mfi

    f = 3.0_wp; g = 4.0_wp; h = 5.0_wp
    call slas2(f, g, h, smin_rf, smax_rf)
    call mfi_las2(f, g, h, smin_mfi, smax_mfi)
    call assert(abs(smin_mfi-smin_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(smin_rf)), "ssmin mismatch mfi_las2")
    call assert(abs(smax_mfi-smax_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(smax_rf)), "ssmax mismatch mfi_las2")

    f = 1.0_wp; g = 0.0_wp; h = 2.0_wp
    call slas2(f, g, h, smin_rf, smax_rf)
    call mfi_las2(f, g, h, smin_mfi, smax_mfi)
    call assert(abs(smin_mfi-smin_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(smin_rf)), "ssmin mismatch mfi_las2 (diag)")
    call assert(abs(smax_mfi-smax_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(smax_rf)), "ssmax mismatch mfi_las2 (diag)")

    ! mixed signs
    f = -3.0_wp; g = 4.0_wp; h = -5.0_wp
    call slas2(f, g, h, smin_rf, smax_rf)
    call mfi_las2(f, g, h, smin_mfi, smax_mfi)
    call assert(abs(smin_mfi-smin_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(smin_rf)), "ssmin mismatch mfi_las2 (signs)")
    call assert(abs(smax_mfi-smax_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(smax_rf)), "ssmax mismatch mfi_las2 (signs)")

    ! zero diagonal
    f = 0.0_wp; g = 2.0_wp; h = 0.0_wp
    call slas2(f, g, h, smin_rf, smax_rf)
    call mfi_las2(f, g, h, smin_mfi, smax_mfi)
    call assert(abs(smin_mfi-smin_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(smin_rf)), "ssmin mismatch mfi_las2 (zero)")
    call assert(abs(smax_mfi-smax_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(smax_rf)), "ssmax mismatch mfi_las2 (zero)")
end subroutine
subroutine test_dlas2_gpu
    use f77_lapack, only: dlas2
    use mfi_lapack, only: mfi_las2

    integer, parameter :: wp = REAL64
    real(wp) :: f, g, h, smin_rf, smax_rf, smin_mfi, smax_mfi

    f = 3.0_wp; g = 4.0_wp; h = 5.0_wp
    call dlas2(f, g, h, smin_rf, smax_rf)
    call mfi_las2(f, g, h, smin_mfi, smax_mfi)
    call assert(abs(smin_mfi-smin_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(smin_rf)), "ssmin mismatch mfi_las2")
    call assert(abs(smax_mfi-smax_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(smax_rf)), "ssmax mismatch mfi_las2")

    f = 1.0_wp; g = 0.0_wp; h = 2.0_wp
    call dlas2(f, g, h, smin_rf, smax_rf)
    call mfi_las2(f, g, h, smin_mfi, smax_mfi)
    call assert(abs(smin_mfi-smin_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(smin_rf)), "ssmin mismatch mfi_las2 (diag)")
    call assert(abs(smax_mfi-smax_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(smax_rf)), "ssmax mismatch mfi_las2 (diag)")

    ! mixed signs
    f = -3.0_wp; g = 4.0_wp; h = -5.0_wp
    call dlas2(f, g, h, smin_rf, smax_rf)
    call mfi_las2(f, g, h, smin_mfi, smax_mfi)
    call assert(abs(smin_mfi-smin_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(smin_rf)), "ssmin mismatch mfi_las2 (signs)")
    call assert(abs(smax_mfi-smax_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(smax_rf)), "ssmax mismatch mfi_las2 (signs)")

    ! zero diagonal
    f = 0.0_wp; g = 2.0_wp; h = 0.0_wp
    call dlas2(f, g, h, smin_rf, smax_rf)
    call mfi_las2(f, g, h, smin_mfi, smax_mfi)
    call assert(abs(smin_mfi-smin_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(smin_rf)), "ssmin mismatch mfi_las2 (zero)")
    call assert(abs(smax_mfi-smax_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(smax_rf)), "ssmax mismatch mfi_las2 (zero)")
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


