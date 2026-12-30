  program test_lasr_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: slasr, dlasr, clasr, zlasr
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
 call test_slasr_gpu 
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
        "testing [31ms[0m mfi_lasr ([32mGPU[0m) against [31mslasr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dlasr_gpu 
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
        "testing [32md[0m mfi_lasr ([32mGPU[0m) against [32mdlasr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_clasr_gpu 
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
        "testing [34mc[0m mfi_lasr ([32mGPU[0m) against [34mclasr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zlasr_gpu 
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
        "testing [33mz[0m mfi_lasr ([32mGPU[0m) against [33mzlasr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_slasr_gpu
    use f77_lapack, only: slasr
    use mfi_lapack, only: mfi_lasr

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 3, N = 2
    real(wp) :: c(M-1), s(M-1)
    real(REAL32) :: a(M,N), a_rf(M,N), a_mfi(M,N)

    c = [0.6_wp, 0.8_wp]
    s = [0.8_wp, 0.6_wp]
    a = 0.0_wp
    a(1,1) = 1.0_wp; a(2,1) = 2.0_wp; a(3,1) = 3.0_wp
    a(1,2) = 4.0_wp; a(2,2) = 5.0_wp; a(3,2) = 6.0_wp

    a_rf = a; a_mfi = a
    call slasr('L','V','F', M, N, c, s, a_rf, M)
    call mfi_lasr(a_mfi, c, s)
    call assert(all(abs(a_mfi - a_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(a_rf))), &
        "different result for mfi_lasr")

    ! right side, backward, variable pivot (c/s size N-1)
    block
        real(wp) :: cr(N-1), sr(N-1)
        cr = [0.8_wp]
        sr = [0.6_wp]
        a_rf = a; a_mfi = a
        call slasr('R','V','B', M, N, cr, sr, a_rf, M)
        call mfi_lasr(a_mfi, cr, sr, side='R', pivot='V', direct='B')
        call assert(all(abs(a_mfi - a_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(a_rf))), &
            "different result for mfi_lasr (R,V,B)")
    end block

    block
        real(REAL32) :: a0(0,0)
        real(wp) :: c0(0), s0(0)
        call mfi_lasr(a0, c0, s0)
    end block
end subroutine
subroutine test_dlasr_gpu
    use f77_lapack, only: dlasr
    use mfi_lapack, only: mfi_lasr

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 3, N = 2
    real(wp) :: c(M-1), s(M-1)
    real(REAL64) :: a(M,N), a_rf(M,N), a_mfi(M,N)

    c = [0.6_wp, 0.8_wp]
    s = [0.8_wp, 0.6_wp]
    a = 0.0_wp
    a(1,1) = 1.0_wp; a(2,1) = 2.0_wp; a(3,1) = 3.0_wp
    a(1,2) = 4.0_wp; a(2,2) = 5.0_wp; a(3,2) = 6.0_wp

    a_rf = a; a_mfi = a
    call dlasr('L','V','F', M, N, c, s, a_rf, M)
    call mfi_lasr(a_mfi, c, s)
    call assert(all(abs(a_mfi - a_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(a_rf))), &
        "different result for mfi_lasr")

    ! right side, backward, variable pivot (c/s size N-1)
    block
        real(wp) :: cr(N-1), sr(N-1)
        cr = [0.8_wp]
        sr = [0.6_wp]
        a_rf = a; a_mfi = a
        call dlasr('R','V','B', M, N, cr, sr, a_rf, M)
        call mfi_lasr(a_mfi, cr, sr, side='R', pivot='V', direct='B')
        call assert(all(abs(a_mfi - a_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(a_rf))), &
            "different result for mfi_lasr (R,V,B)")
    end block

    block
        real(REAL64) :: a0(0,0)
        real(wp) :: c0(0), s0(0)
        call mfi_lasr(a0, c0, s0)
    end block
end subroutine
subroutine test_clasr_gpu
    use f77_lapack, only: clasr
    use mfi_lapack, only: mfi_lasr

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 3, N = 2
    real(wp) :: c(M-1), s(M-1)
    complex(REAL32) :: a(M,N), a_rf(M,N), a_mfi(M,N)

    c = [0.6_wp, 0.8_wp]
    s = [0.8_wp, 0.6_wp]
    a = 0.0_wp
    a(1,1) = 1.0_wp; a(2,1) = 2.0_wp; a(3,1) = 3.0_wp
    a(1,2) = 4.0_wp; a(2,2) = 5.0_wp; a(3,2) = 6.0_wp
    a(1,1) = cmplx(1.0_wp,  1.0_wp, wp)
    a(2,2) = cmplx(5.0_wp, -1.0_wp, wp)

    a_rf = a; a_mfi = a
    call clasr('L','V','F', M, N, c, s, a_rf, M)
    call mfi_lasr(a_mfi, c, s)
    call assert(all(abs(a_mfi - a_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(a_rf))), &
        "different result for mfi_lasr")

    ! right side, backward, variable pivot (c/s size N-1)
    block
        real(wp) :: cr(N-1), sr(N-1)
        cr = [0.8_wp]
        sr = [0.6_wp]
        a_rf = a; a_mfi = a
        call clasr('R','V','B', M, N, cr, sr, a_rf, M)
        call mfi_lasr(a_mfi, cr, sr, side='R', pivot='V', direct='B')
        call assert(all(abs(a_mfi - a_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(a_rf))), &
            "different result for mfi_lasr (R,V,B)")
    end block

    block
        complex(REAL32) :: a0(0,0)
        real(wp) :: c0(0), s0(0)
        call mfi_lasr(a0, c0, s0)
    end block
end subroutine
subroutine test_zlasr_gpu
    use f77_lapack, only: zlasr
    use mfi_lapack, only: mfi_lasr

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 3, N = 2
    real(wp) :: c(M-1), s(M-1)
    complex(REAL64) :: a(M,N), a_rf(M,N), a_mfi(M,N)

    c = [0.6_wp, 0.8_wp]
    s = [0.8_wp, 0.6_wp]
    a = 0.0_wp
    a(1,1) = 1.0_wp; a(2,1) = 2.0_wp; a(3,1) = 3.0_wp
    a(1,2) = 4.0_wp; a(2,2) = 5.0_wp; a(3,2) = 6.0_wp
    a(1,1) = cmplx(1.0_wp,  1.0_wp, wp)
    a(2,2) = cmplx(5.0_wp, -1.0_wp, wp)

    a_rf = a; a_mfi = a
    call zlasr('L','V','F', M, N, c, s, a_rf, M)
    call mfi_lasr(a_mfi, c, s)
    call assert(all(abs(a_mfi - a_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(a_rf))), &
        "different result for mfi_lasr")

    ! right side, backward, variable pivot (c/s size N-1)
    block
        real(wp) :: cr(N-1), sr(N-1)
        cr = [0.8_wp]
        sr = [0.6_wp]
        a_rf = a; a_mfi = a
        call zlasr('R','V','B', M, N, cr, sr, a_rf, M)
        call mfi_lasr(a_mfi, cr, sr, side='R', pivot='V', direct='B')
        call assert(all(abs(a_mfi - a_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(a_rf))), &
            "different result for mfi_lasr (R,V,B)")
    end block

    block
        complex(REAL64) :: a0(0,0)
        real(wp) :: c0(0), s0(0)
        call mfi_lasr(a0, c0, s0)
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


