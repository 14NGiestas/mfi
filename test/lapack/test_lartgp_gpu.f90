  program test_lartgp_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: slartgp, dlartgp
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
 call test_slartgp_gpu 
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
        "testing [31ms[0m mfi_lartgp ([32mGPU[0m) against [31mslartgp[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dlartgp_gpu 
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
        "testing [32md[0m mfi_lartgp ([32mGPU[0m) against [32mdlartgp[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_slartgp_gpu
    use f77_lapack, only: slartgp
    use mfi_lapack, only: mfi_lartgp

    integer, parameter :: wp = REAL32
    real(wp) :: f, g, cs_rf, sn_rf, r_rf, cs_mfi, sn_mfi, r_mfi

    ! typical case
    f = 3.0_wp; g = 4.0_wp
    call slartgp(f, g, cs_rf, sn_rf, r_rf)
    call mfi_lartgp(f, g, cs_mfi, sn_mfi, r_mfi)
    call assert(abs(cs_mfi-cs_rf) <= 10*epsilon(1.0_wp), "cs mismatch mfi_lartgp")
    call assert(abs(sn_mfi-sn_rf) <= 10*epsilon(1.0_wp), "sn mismatch mfi_lartgp")
    call assert(abs(r_mfi-r_rf)   <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(r_rf)), "r mismatch mfi_lartgp")
    call assert(r_mfi >= 0.0_wp, "r not nonnegative mfi_lartgp")
    call assert(abs(cs_mfi**2 + sn_mfi**2 - 1.0_wp) <= 10*epsilon(1.0_wp), "rotation not orthogonal mfi_lartgp")
    call assert(abs(-sn_mfi*f + cs_mfi*g) <= 10*epsilon(1.0_wp)*(abs(f)+abs(g)), "rotation did not annihilate g mfi_lartgp")
    call assert(abs(cs_mfi*f + sn_mfi*g - r_mfi) <= 10*epsilon(1.0_wp)*(abs(f)+abs(g)), "rotation did not produce r mfi_lartgp")

    ! g = 0
    f = -5.0_wp; g = 0.0_wp
    call slartgp(f, g, cs_rf, sn_rf, r_rf)
    call mfi_lartgp(f, g, cs_mfi, sn_mfi, r_mfi)
    call assert(abs(cs_mfi-cs_rf) <= 10*epsilon(1.0_wp), "cs mismatch mfi_lartgp (g=0)")
    call assert(abs(sn_mfi-sn_rf) <= 10*epsilon(1.0_wp), "sn mismatch mfi_lartgp (g=0)")
    call assert(abs(r_mfi-r_rf)   <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(r_rf)), "r mismatch mfi_lartgp (g=0)")
    call assert(r_mfi >= 0.0_wp, "r not nonnegative mfi_lartgp (g=0)")

    ! f = 0, g != 0
    f = 0.0_wp; g = 7.0_wp
    call slartgp(f, g, cs_rf, sn_rf, r_rf)
    call mfi_lartgp(f, g, cs_mfi, sn_mfi, r_mfi)
    call assert(abs(cs_mfi-cs_rf) <= 10*epsilon(1.0_wp), "cs mismatch mfi_lartgp (f=0)")
    call assert(abs(sn_mfi-sn_rf) <= 10*epsilon(1.0_wp), "sn mismatch mfi_lartgp (f=0)")
    call assert(abs(r_mfi-r_rf)   <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(r_rf)), "r mismatch mfi_lartgp (f=0)")
    call assert(r_mfi >= 0.0_wp, "r not nonnegative mfi_lartgp (f=0)")

    ! mixed signs
    f = -3.0_wp; g = -4.0_wp
    call slartgp(f, g, cs_rf, sn_rf, r_rf)
    call mfi_lartgp(f, g, cs_mfi, sn_mfi, r_mfi)
    call assert(abs(cs_mfi-cs_rf) <= 10*epsilon(1.0_wp), "cs mismatch mfi_lartgp (signs)")
    call assert(abs(sn_mfi-sn_rf) <= 10*epsilon(1.0_wp), "sn mismatch mfi_lartgp (signs)")
    call assert(abs(r_mfi-r_rf)   <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(r_rf)), "r mismatch mfi_lartgp (signs)")
    call assert(r_mfi >= 0.0_wp, "r not nonnegative mfi_lartgp (signs)")
end subroutine
subroutine test_dlartgp_gpu
    use f77_lapack, only: dlartgp
    use mfi_lapack, only: mfi_lartgp

    integer, parameter :: wp = REAL64
    real(wp) :: f, g, cs_rf, sn_rf, r_rf, cs_mfi, sn_mfi, r_mfi

    ! typical case
    f = 3.0_wp; g = 4.0_wp
    call dlartgp(f, g, cs_rf, sn_rf, r_rf)
    call mfi_lartgp(f, g, cs_mfi, sn_mfi, r_mfi)
    call assert(abs(cs_mfi-cs_rf) <= 10*epsilon(1.0_wp), "cs mismatch mfi_lartgp")
    call assert(abs(sn_mfi-sn_rf) <= 10*epsilon(1.0_wp), "sn mismatch mfi_lartgp")
    call assert(abs(r_mfi-r_rf)   <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(r_rf)), "r mismatch mfi_lartgp")
    call assert(r_mfi >= 0.0_wp, "r not nonnegative mfi_lartgp")
    call assert(abs(cs_mfi**2 + sn_mfi**2 - 1.0_wp) <= 10*epsilon(1.0_wp), "rotation not orthogonal mfi_lartgp")
    call assert(abs(-sn_mfi*f + cs_mfi*g) <= 10*epsilon(1.0_wp)*(abs(f)+abs(g)), "rotation did not annihilate g mfi_lartgp")
    call assert(abs(cs_mfi*f + sn_mfi*g - r_mfi) <= 10*epsilon(1.0_wp)*(abs(f)+abs(g)), "rotation did not produce r mfi_lartgp")

    ! g = 0
    f = -5.0_wp; g = 0.0_wp
    call dlartgp(f, g, cs_rf, sn_rf, r_rf)
    call mfi_lartgp(f, g, cs_mfi, sn_mfi, r_mfi)
    call assert(abs(cs_mfi-cs_rf) <= 10*epsilon(1.0_wp), "cs mismatch mfi_lartgp (g=0)")
    call assert(abs(sn_mfi-sn_rf) <= 10*epsilon(1.0_wp), "sn mismatch mfi_lartgp (g=0)")
    call assert(abs(r_mfi-r_rf)   <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(r_rf)), "r mismatch mfi_lartgp (g=0)")
    call assert(r_mfi >= 0.0_wp, "r not nonnegative mfi_lartgp (g=0)")

    ! f = 0, g != 0
    f = 0.0_wp; g = 7.0_wp
    call dlartgp(f, g, cs_rf, sn_rf, r_rf)
    call mfi_lartgp(f, g, cs_mfi, sn_mfi, r_mfi)
    call assert(abs(cs_mfi-cs_rf) <= 10*epsilon(1.0_wp), "cs mismatch mfi_lartgp (f=0)")
    call assert(abs(sn_mfi-sn_rf) <= 10*epsilon(1.0_wp), "sn mismatch mfi_lartgp (f=0)")
    call assert(abs(r_mfi-r_rf)   <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(r_rf)), "r mismatch mfi_lartgp (f=0)")
    call assert(r_mfi >= 0.0_wp, "r not nonnegative mfi_lartgp (f=0)")

    ! mixed signs
    f = -3.0_wp; g = -4.0_wp
    call dlartgp(f, g, cs_rf, sn_rf, r_rf)
    call mfi_lartgp(f, g, cs_mfi, sn_mfi, r_mfi)
    call assert(abs(cs_mfi-cs_rf) <= 10*epsilon(1.0_wp), "cs mismatch mfi_lartgp (signs)")
    call assert(abs(sn_mfi-sn_rf) <= 10*epsilon(1.0_wp), "sn mismatch mfi_lartgp (signs)")
    call assert(abs(r_mfi-r_rf)   <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(r_rf)), "r mismatch mfi_lartgp (signs)")
    call assert(r_mfi >= 0.0_wp, "r not nonnegative mfi_lartgp (signs)")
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


