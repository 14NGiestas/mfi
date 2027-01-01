  program test_lassq_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: slassq, dlassq, classq, zlassq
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
 call test_slassq_gpu 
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
        "testing [31ms[0m mfi_lassq ([32mGPU[0m) against [31mslassq[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dlassq_gpu 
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
        "testing [32md[0m mfi_lassq ([32mGPU[0m) against [32mdlassq[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_classq_gpu 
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
        "testing [34mc[0m mfi_lassq ([32mGPU[0m) against [34mclassq[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zlassq_gpu 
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
        "testing [33mz[0m mfi_lassq ([32mGPU[0m) against [33mzlassq[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_slassq_gpu
    use f77_lapack, only: slassq
    use mfi_lapack, only: mfi_lassq

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    integer :: i
    real(REAL32) :: x(N)
    real(wp) :: scale_rf, sumsq_rf, scale_mfi, sumsq_mfi

    x = [1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp]

    scale_rf = 1.0_wp; sumsq_rf = 0.0_wp
    scale_mfi = 1.0_wp; sumsq_mfi = 0.0_wp
    call slassq(N, x, 1, scale_rf, sumsq_rf)
    call mfi_lassq(x, scale_mfi, sumsq_mfi)

    call assert(abs(scale_mfi-scale_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(scale_rf)), "scale mismatch mfi_lassq")
    call assert(abs(sumsq_mfi-sumsq_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(sumsq_rf)), "sumsq mismatch mfi_lassq")

    ! nonzero initial scale/sumsq
    scale_rf = 2.0_wp; sumsq_rf = 3.0_wp
    scale_mfi = 2.0_wp; sumsq_mfi = 3.0_wp
    call slassq(N, x, 1, scale_rf, sumsq_rf)
    call mfi_lassq(x, scale_mfi, sumsq_mfi)
    call assert(abs(scale_mfi-scale_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(scale_rf)), "scale mismatch mfi_lassq (update)")
    call assert(abs(sumsq_mfi-sumsq_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(sumsq_rf)), "sumsq mismatch mfi_lassq (update)")

    ! n=0
    block
        real(REAL32) :: x0(0)
        real(wp) :: sc_rf, ss_rf, sc_mfi, ss_mfi
        sc_rf = 2.0_wp; ss_rf = 3.0_wp
        sc_mfi = 2.0_wp; ss_mfi = 3.0_wp
        call slassq(0, x0, 1, sc_rf, ss_rf)
        call mfi_lassq(x0, sc_mfi, ss_mfi)
        call assert(abs(sc_mfi-sc_rf) <= 0.0_wp .and. abs(ss_mfi-ss_rf) <= 0.0_wp, "n=0 mismatch mfi_lassq")
    end block
end subroutine
subroutine test_dlassq_gpu
    use f77_lapack, only: dlassq
    use mfi_lapack, only: mfi_lassq

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    integer :: i
    real(REAL64) :: x(N)
    real(wp) :: scale_rf, sumsq_rf, scale_mfi, sumsq_mfi

    x = [1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp]

    scale_rf = 1.0_wp; sumsq_rf = 0.0_wp
    scale_mfi = 1.0_wp; sumsq_mfi = 0.0_wp
    call dlassq(N, x, 1, scale_rf, sumsq_rf)
    call mfi_lassq(x, scale_mfi, sumsq_mfi)

    call assert(abs(scale_mfi-scale_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(scale_rf)), "scale mismatch mfi_lassq")
    call assert(abs(sumsq_mfi-sumsq_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(sumsq_rf)), "sumsq mismatch mfi_lassq")

    ! nonzero initial scale/sumsq
    scale_rf = 2.0_wp; sumsq_rf = 3.0_wp
    scale_mfi = 2.0_wp; sumsq_mfi = 3.0_wp
    call dlassq(N, x, 1, scale_rf, sumsq_rf)
    call mfi_lassq(x, scale_mfi, sumsq_mfi)
    call assert(abs(scale_mfi-scale_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(scale_rf)), "scale mismatch mfi_lassq (update)")
    call assert(abs(sumsq_mfi-sumsq_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(sumsq_rf)), "sumsq mismatch mfi_lassq (update)")

    ! n=0
    block
        real(REAL64) :: x0(0)
        real(wp) :: sc_rf, ss_rf, sc_mfi, ss_mfi
        sc_rf = 2.0_wp; ss_rf = 3.0_wp
        sc_mfi = 2.0_wp; ss_mfi = 3.0_wp
        call dlassq(0, x0, 1, sc_rf, ss_rf)
        call mfi_lassq(x0, sc_mfi, ss_mfi)
        call assert(abs(sc_mfi-sc_rf) <= 0.0_wp .and. abs(ss_mfi-ss_rf) <= 0.0_wp, "n=0 mismatch mfi_lassq")
    end block
end subroutine
subroutine test_classq_gpu
    use f77_lapack, only: classq
    use mfi_lapack, only: mfi_lassq

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    integer :: i
    complex(REAL32) :: x(N)
    real(wp) :: scale_rf, sumsq_rf, scale_mfi, sumsq_mfi

    x = [(cmplx(real(i,wp), real(i,wp)/2.0_wp, wp), i=1,N)]

    scale_rf = 1.0_wp; sumsq_rf = 0.0_wp
    scale_mfi = 1.0_wp; sumsq_mfi = 0.0_wp
    call classq(N, x, 1, scale_rf, sumsq_rf)
    call mfi_lassq(x, scale_mfi, sumsq_mfi)

    call assert(abs(scale_mfi-scale_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(scale_rf)), "scale mismatch mfi_lassq")
    call assert(abs(sumsq_mfi-sumsq_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(sumsq_rf)), "sumsq mismatch mfi_lassq")

    ! nonzero initial scale/sumsq
    scale_rf = 2.0_wp; sumsq_rf = 3.0_wp
    scale_mfi = 2.0_wp; sumsq_mfi = 3.0_wp
    call classq(N, x, 1, scale_rf, sumsq_rf)
    call mfi_lassq(x, scale_mfi, sumsq_mfi)
    call assert(abs(scale_mfi-scale_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(scale_rf)), "scale mismatch mfi_lassq (update)")
    call assert(abs(sumsq_mfi-sumsq_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(sumsq_rf)), "sumsq mismatch mfi_lassq (update)")

    ! n=0
    block
        complex(REAL32) :: x0(0)
        real(wp) :: sc_rf, ss_rf, sc_mfi, ss_mfi
        sc_rf = 2.0_wp; ss_rf = 3.0_wp
        sc_mfi = 2.0_wp; ss_mfi = 3.0_wp
        call classq(0, x0, 1, sc_rf, ss_rf)
        call mfi_lassq(x0, sc_mfi, ss_mfi)
        call assert(abs(sc_mfi-sc_rf) <= 0.0_wp .and. abs(ss_mfi-ss_rf) <= 0.0_wp, "n=0 mismatch mfi_lassq")
    end block
end subroutine
subroutine test_zlassq_gpu
    use f77_lapack, only: zlassq
    use mfi_lapack, only: mfi_lassq

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    integer :: i
    complex(REAL64) :: x(N)
    real(wp) :: scale_rf, sumsq_rf, scale_mfi, sumsq_mfi

    x = [(cmplx(real(i,wp), real(i,wp)/2.0_wp, wp), i=1,N)]

    scale_rf = 1.0_wp; sumsq_rf = 0.0_wp
    scale_mfi = 1.0_wp; sumsq_mfi = 0.0_wp
    call zlassq(N, x, 1, scale_rf, sumsq_rf)
    call mfi_lassq(x, scale_mfi, sumsq_mfi)

    call assert(abs(scale_mfi-scale_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(scale_rf)), "scale mismatch mfi_lassq")
    call assert(abs(sumsq_mfi-sumsq_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(sumsq_rf)), "sumsq mismatch mfi_lassq")

    ! nonzero initial scale/sumsq
    scale_rf = 2.0_wp; sumsq_rf = 3.0_wp
    scale_mfi = 2.0_wp; sumsq_mfi = 3.0_wp
    call zlassq(N, x, 1, scale_rf, sumsq_rf)
    call mfi_lassq(x, scale_mfi, sumsq_mfi)
    call assert(abs(scale_mfi-scale_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(scale_rf)), "scale mismatch mfi_lassq (update)")
    call assert(abs(sumsq_mfi-sumsq_rf) <= 10*epsilon(1.0_wp)*max(1.0_wp,abs(sumsq_rf)), "sumsq mismatch mfi_lassq (update)")

    ! n=0
    block
        complex(REAL64) :: x0(0)
        real(wp) :: sc_rf, ss_rf, sc_mfi, ss_mfi
        sc_rf = 2.0_wp; ss_rf = 3.0_wp
        sc_mfi = 2.0_wp; ss_mfi = 3.0_wp
        call zlassq(0, x0, 1, sc_rf, ss_rf)
        call mfi_lassq(x0, sc_mfi, ss_mfi)
        call assert(abs(sc_mfi-sc_rf) <= 0.0_wp .and. abs(ss_mfi-ss_rf) <= 0.0_wp, "n=0 mismatch mfi_lassq")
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


