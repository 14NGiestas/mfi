  program test_lanv2_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: slanv2, dlanv2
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
 call test_slanv2_gpu 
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
        "testing [31ms[0m mfi_lanv2 ([32mGPU[0m) against [31mslanv2[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dlanv2_gpu 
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
        "testing [32md[0m mfi_lanv2 ([32mGPU[0m) against [32mdlanv2[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_slanv2_gpu
    use f77_lapack, only: slanv2
    use mfi_lapack, only: mfi_lanv2

    integer, parameter :: wp = REAL32
    real(wp) :: a, b, c, d
    real(wp) :: a_rf, b_rf, c_rf, d_rf, rt1r_rf, rt1i_rf, rt2r_rf, rt2i_rf, cs_rf, sn_rf
    real(wp) :: a_mfi, b_mfi, c_mfi, d_mfi, rt1r_mfi, rt1i_mfi, rt2r_mfi, rt2i_mfi, cs_mfi, sn_mfi

    ! real eigenvalues
    a = 4.0_wp; b = -5.0_wp; c = 2.0_wp; d = -3.0_wp
    a_rf=a; b_rf=b; c_rf=c; d_rf=d
    a_mfi=a; b_mfi=b; c_mfi=c; d_mfi=d
    call slanv2(a_rf, b_rf, c_rf, d_rf, rt1r_rf, rt1i_rf, rt2r_rf, rt2i_rf, cs_rf, sn_rf)
    call mfi_lanv2(a_mfi, b_mfi, c_mfi, d_mfi, rt1r_mfi, rt1i_mfi, rt2r_mfi, rt2i_mfi, cs_mfi, sn_mfi)
    call assert(abs(a_mfi-a_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(a_rf)), "a mismatch mfi_lanv2")
    call assert(abs(b_mfi-b_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(b_rf)), "b mismatch mfi_lanv2")
    call assert(abs(c_mfi-c_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(c_rf)), "c mismatch mfi_lanv2")
    call assert(abs(d_mfi-d_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(d_rf)), "d mismatch mfi_lanv2")
    call assert(abs(rt1r_mfi-rt1r_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(rt1r_rf)), "rt1r mismatch mfi_lanv2")
    call assert(abs(rt1i_mfi-rt1i_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(rt1i_rf)), "rt1i mismatch mfi_lanv2")
    call assert(abs(rt2r_mfi-rt2r_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(rt2r_rf)), "rt2r mismatch mfi_lanv2")
    call assert(abs(rt2i_mfi-rt2i_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(rt2i_rf)), "rt2i mismatch mfi_lanv2")
    call assert(abs(cs_mfi-cs_rf) <= 10*epsilon(1.0_wp), "cs mismatch mfi_lanv2")
    call assert(abs(sn_mfi-sn_rf) <= 10*epsilon(1.0_wp), "sn mismatch mfi_lanv2")

    ! complex conjugate eigenvalues
    a = 1.0_wp; b = 5.0_wp; c = -2.0_wp; d = 1.0_wp
    a_rf=a; b_rf=b; c_rf=c; d_rf=d
    a_mfi=a; b_mfi=b; c_mfi=c; d_mfi=d
    call slanv2(a_rf, b_rf, c_rf, d_rf, rt1r_rf, rt1i_rf, rt2r_rf, rt2i_rf, cs_rf, sn_rf)
    call mfi_lanv2(a_mfi, b_mfi, c_mfi, d_mfi, rt1r_mfi, rt1i_mfi, rt2r_mfi, rt2i_mfi, cs_mfi, sn_mfi)
    call assert(abs(a_mfi-a_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(a_rf)), "a mismatch mfi_lanv2 (complex)")
    call assert(abs(b_mfi-b_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(b_rf)), "b mismatch mfi_lanv2 (complex)")
    call assert(abs(c_mfi-c_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(c_rf)), "c mismatch mfi_lanv2 (complex)")
    call assert(abs(d_mfi-d_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(d_rf)), "d mismatch mfi_lanv2 (complex)")
    call assert(abs(rt1r_mfi-rt1r_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(rt1r_rf)), "rt1r mismatch mfi_lanv2 (complex)")
    call assert(abs(rt1i_mfi-rt1i_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(rt1i_rf)), "rt1i mismatch mfi_lanv2 (complex)")
    call assert(abs(rt2r_mfi-rt2r_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(rt2r_rf)), "rt2r mismatch mfi_lanv2 (complex)")
    call assert(abs(rt2i_mfi-rt2i_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(rt2i_rf)), "rt2i mismatch mfi_lanv2 (complex)")
    call assert(abs(cs_mfi-cs_rf) <= 10*epsilon(1.0_wp), "cs mismatch mfi_lanv2 (complex)")
    call assert(abs(sn_mfi-sn_rf) <= 10*epsilon(1.0_wp), "sn mismatch mfi_lanv2 (complex)")

    ! zero / trivial
    a = 0.0_wp; b = 0.0_wp; c = 0.0_wp; d = 0.0_wp
    a_rf=a; b_rf=b; c_rf=c; d_rf=d
    a_mfi=a; b_mfi=b; c_mfi=c; d_mfi=d
    call slanv2(a_rf, b_rf, c_rf, d_rf, rt1r_rf, rt1i_rf, rt2r_rf, rt2i_rf, cs_rf, sn_rf)
    call mfi_lanv2(a_mfi, b_mfi, c_mfi, d_mfi, rt1r_mfi, rt1i_mfi, rt2r_mfi, rt2i_mfi, cs_mfi, sn_mfi)
    call assert(abs(a_mfi-a_rf) <= 10*epsilon(1.0_wp), "a mismatch mfi_lanv2 (zero)")
    call assert(abs(b_mfi-b_rf) <= 10*epsilon(1.0_wp), "b mismatch mfi_lanv2 (zero)")
    call assert(abs(c_mfi-c_rf) <= 10*epsilon(1.0_wp), "c mismatch mfi_lanv2 (zero)")
    call assert(abs(d_mfi-d_rf) <= 10*epsilon(1.0_wp), "d mismatch mfi_lanv2 (zero)")
    call assert(abs(rt1r_mfi-rt1r_rf) <= 10*epsilon(1.0_wp), "rt1r mismatch mfi_lanv2 (zero)")
    call assert(abs(rt1i_mfi-rt1i_rf) <= 10*epsilon(1.0_wp), "rt1i mismatch mfi_lanv2 (zero)")
    call assert(abs(rt2r_mfi-rt2r_rf) <= 10*epsilon(1.0_wp), "rt2r mismatch mfi_lanv2 (zero)")
    call assert(abs(rt2i_mfi-rt2i_rf) <= 10*epsilon(1.0_wp), "rt2i mismatch mfi_lanv2 (zero)")
end subroutine
subroutine test_dlanv2_gpu
    use f77_lapack, only: dlanv2
    use mfi_lapack, only: mfi_lanv2

    integer, parameter :: wp = REAL64
    real(wp) :: a, b, c, d
    real(wp) :: a_rf, b_rf, c_rf, d_rf, rt1r_rf, rt1i_rf, rt2r_rf, rt2i_rf, cs_rf, sn_rf
    real(wp) :: a_mfi, b_mfi, c_mfi, d_mfi, rt1r_mfi, rt1i_mfi, rt2r_mfi, rt2i_mfi, cs_mfi, sn_mfi

    ! real eigenvalues
    a = 4.0_wp; b = -5.0_wp; c = 2.0_wp; d = -3.0_wp
    a_rf=a; b_rf=b; c_rf=c; d_rf=d
    a_mfi=a; b_mfi=b; c_mfi=c; d_mfi=d
    call dlanv2(a_rf, b_rf, c_rf, d_rf, rt1r_rf, rt1i_rf, rt2r_rf, rt2i_rf, cs_rf, sn_rf)
    call mfi_lanv2(a_mfi, b_mfi, c_mfi, d_mfi, rt1r_mfi, rt1i_mfi, rt2r_mfi, rt2i_mfi, cs_mfi, sn_mfi)
    call assert(abs(a_mfi-a_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(a_rf)), "a mismatch mfi_lanv2")
    call assert(abs(b_mfi-b_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(b_rf)), "b mismatch mfi_lanv2")
    call assert(abs(c_mfi-c_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(c_rf)), "c mismatch mfi_lanv2")
    call assert(abs(d_mfi-d_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(d_rf)), "d mismatch mfi_lanv2")
    call assert(abs(rt1r_mfi-rt1r_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(rt1r_rf)), "rt1r mismatch mfi_lanv2")
    call assert(abs(rt1i_mfi-rt1i_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(rt1i_rf)), "rt1i mismatch mfi_lanv2")
    call assert(abs(rt2r_mfi-rt2r_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(rt2r_rf)), "rt2r mismatch mfi_lanv2")
    call assert(abs(rt2i_mfi-rt2i_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(rt2i_rf)), "rt2i mismatch mfi_lanv2")
    call assert(abs(cs_mfi-cs_rf) <= 10*epsilon(1.0_wp), "cs mismatch mfi_lanv2")
    call assert(abs(sn_mfi-sn_rf) <= 10*epsilon(1.0_wp), "sn mismatch mfi_lanv2")

    ! complex conjugate eigenvalues
    a = 1.0_wp; b = 5.0_wp; c = -2.0_wp; d = 1.0_wp
    a_rf=a; b_rf=b; c_rf=c; d_rf=d
    a_mfi=a; b_mfi=b; c_mfi=c; d_mfi=d
    call dlanv2(a_rf, b_rf, c_rf, d_rf, rt1r_rf, rt1i_rf, rt2r_rf, rt2i_rf, cs_rf, sn_rf)
    call mfi_lanv2(a_mfi, b_mfi, c_mfi, d_mfi, rt1r_mfi, rt1i_mfi, rt2r_mfi, rt2i_mfi, cs_mfi, sn_mfi)
    call assert(abs(a_mfi-a_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(a_rf)), "a mismatch mfi_lanv2 (complex)")
    call assert(abs(b_mfi-b_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(b_rf)), "b mismatch mfi_lanv2 (complex)")
    call assert(abs(c_mfi-c_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(c_rf)), "c mismatch mfi_lanv2 (complex)")
    call assert(abs(d_mfi-d_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(d_rf)), "d mismatch mfi_lanv2 (complex)")
    call assert(abs(rt1r_mfi-rt1r_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(rt1r_rf)), "rt1r mismatch mfi_lanv2 (complex)")
    call assert(abs(rt1i_mfi-rt1i_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(rt1i_rf)), "rt1i mismatch mfi_lanv2 (complex)")
    call assert(abs(rt2r_mfi-rt2r_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(rt2r_rf)), "rt2r mismatch mfi_lanv2 (complex)")
    call assert(abs(rt2i_mfi-rt2i_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(rt2i_rf)), "rt2i mismatch mfi_lanv2 (complex)")
    call assert(abs(cs_mfi-cs_rf) <= 10*epsilon(1.0_wp), "cs mismatch mfi_lanv2 (complex)")
    call assert(abs(sn_mfi-sn_rf) <= 10*epsilon(1.0_wp), "sn mismatch mfi_lanv2 (complex)")

    ! zero / trivial
    a = 0.0_wp; b = 0.0_wp; c = 0.0_wp; d = 0.0_wp
    a_rf=a; b_rf=b; c_rf=c; d_rf=d
    a_mfi=a; b_mfi=b; c_mfi=c; d_mfi=d
    call dlanv2(a_rf, b_rf, c_rf, d_rf, rt1r_rf, rt1i_rf, rt2r_rf, rt2i_rf, cs_rf, sn_rf)
    call mfi_lanv2(a_mfi, b_mfi, c_mfi, d_mfi, rt1r_mfi, rt1i_mfi, rt2r_mfi, rt2i_mfi, cs_mfi, sn_mfi)
    call assert(abs(a_mfi-a_rf) <= 10*epsilon(1.0_wp), "a mismatch mfi_lanv2 (zero)")
    call assert(abs(b_mfi-b_rf) <= 10*epsilon(1.0_wp), "b mismatch mfi_lanv2 (zero)")
    call assert(abs(c_mfi-c_rf) <= 10*epsilon(1.0_wp), "c mismatch mfi_lanv2 (zero)")
    call assert(abs(d_mfi-d_rf) <= 10*epsilon(1.0_wp), "d mismatch mfi_lanv2 (zero)")
    call assert(abs(rt1r_mfi-rt1r_rf) <= 10*epsilon(1.0_wp), "rt1r mismatch mfi_lanv2 (zero)")
    call assert(abs(rt1i_mfi-rt1i_rf) <= 10*epsilon(1.0_wp), "rt1i mismatch mfi_lanv2 (zero)")
    call assert(abs(rt2r_mfi-rt2r_rf) <= 10*epsilon(1.0_wp), "rt2r mismatch mfi_lanv2 (zero)")
    call assert(abs(rt2i_mfi-rt2i_rf) <= 10*epsilon(1.0_wp), "rt2i mismatch mfi_lanv2 (zero)")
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


