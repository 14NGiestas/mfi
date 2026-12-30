  program test_lauu2_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: slauu2, dlauu2, clauu2, zlauu2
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
 call test_slauu2_gpu 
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
        "testing [31ms[0m mfi_lauu2 ([32mGPU[0m) against [31mslauu2[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dlauu2_gpu 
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
        "testing [32md[0m mfi_lauu2 ([32mGPU[0m) against [32mdlauu2[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_clauu2_gpu 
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
        "testing [34mc[0m mfi_lauu2 ([32mGPU[0m) against [34mclauu2[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zlauu2_gpu 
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
        "testing [33mz[0m mfi_lauu2 ([32mGPU[0m) against [33mzlauu2[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_slauu2_gpu
    use f77_lapack, only: slauu2
    use mfi_lapack, only: mfi_lauu2

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    real(REAL32) :: a(N,N), a_rf(N,N), a_mfi(N,N)
    integer :: info

    a = 0.0_wp
    a(1,1) = 2.0_wp; a(1,2) = 1.0_wp; a(1,3) = -1.0_wp
                     a(2,2) = 3.0_wp; a(2,3) = 2.0_wp
                                      a(3,3) = 4.0_wp

    a_rf = a; a_mfi = a
    call slauu2('U', N, a_rf, N, info)
    call assert(info == 0, "slauu2 failed")
    call mfi_lauu2(a_mfi)
    call assert(all(abs(a_mfi - a_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(a_rf))), &
        "different result for mfi_lauu2")

    ! explicit uplo='U' with info
    a_mfi = a
    call mfi_lauu2(a_mfi, uplo='U', info=info)
    call assert(info == 0, "mfi_lauu2 failed")
    call assert(all(abs(a_mfi - a_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(a_rf))), &
        "different result for mfi_lauu2 (uplo=U, info)")

    ! lower
    a = 0.0_wp
    a(1,1) = 2.0_wp
    a(2,1) = 1.0_wp; a(2,2) = 3.0_wp
    a(3,1) = -1.0_wp; a(3,2) = 2.0_wp; a(3,3) = 4.0_wp
    a_rf = a; a_mfi = a
    call slauu2('L', N, a_rf, N, info)
    call assert(info == 0, "slauu2 (L) failed")
    call mfi_lauu2(a_mfi, uplo='L', info=info)
    call assert(info == 0, "mfi_lauu2 (L) failed")
    call assert(all(abs(a_mfi - a_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(a_rf))), &
        "different result for mfi_lauu2 (L)")

    block
        real(REAL32) :: a0(0,0)
        call mfi_lauu2(a0, info=info)
        call assert(info == 0, "mfi_lauu2 (n=0) failed")
    end block
end subroutine
subroutine test_dlauu2_gpu
    use f77_lapack, only: dlauu2
    use mfi_lapack, only: mfi_lauu2

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    real(REAL64) :: a(N,N), a_rf(N,N), a_mfi(N,N)
    integer :: info

    a = 0.0_wp
    a(1,1) = 2.0_wp; a(1,2) = 1.0_wp; a(1,3) = -1.0_wp
                     a(2,2) = 3.0_wp; a(2,3) = 2.0_wp
                                      a(3,3) = 4.0_wp

    a_rf = a; a_mfi = a
    call dlauu2('U', N, a_rf, N, info)
    call assert(info == 0, "dlauu2 failed")
    call mfi_lauu2(a_mfi)
    call assert(all(abs(a_mfi - a_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(a_rf))), &
        "different result for mfi_lauu2")

    ! explicit uplo='U' with info
    a_mfi = a
    call mfi_lauu2(a_mfi, uplo='U', info=info)
    call assert(info == 0, "mfi_lauu2 failed")
    call assert(all(abs(a_mfi - a_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(a_rf))), &
        "different result for mfi_lauu2 (uplo=U, info)")

    ! lower
    a = 0.0_wp
    a(1,1) = 2.0_wp
    a(2,1) = 1.0_wp; a(2,2) = 3.0_wp
    a(3,1) = -1.0_wp; a(3,2) = 2.0_wp; a(3,3) = 4.0_wp
    a_rf = a; a_mfi = a
    call dlauu2('L', N, a_rf, N, info)
    call assert(info == 0, "dlauu2 (L) failed")
    call mfi_lauu2(a_mfi, uplo='L', info=info)
    call assert(info == 0, "mfi_lauu2 (L) failed")
    call assert(all(abs(a_mfi - a_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(a_rf))), &
        "different result for mfi_lauu2 (L)")

    block
        real(REAL64) :: a0(0,0)
        call mfi_lauu2(a0, info=info)
        call assert(info == 0, "mfi_lauu2 (n=0) failed")
    end block
end subroutine
subroutine test_clauu2_gpu
    use f77_lapack, only: clauu2
    use mfi_lapack, only: mfi_lauu2

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    complex(REAL32) :: a(N,N), a_rf(N,N), a_mfi(N,N)
    integer :: info

    a = 0.0_wp
    a(1,1) = 2.0_wp; a(1,2) = 1.0_wp; a(1,3) = -1.0_wp
                     a(2,2) = 3.0_wp; a(2,3) = 2.0_wp
                                      a(3,3) = 4.0_wp
    a(1,2) = cmplx(1.0_wp,  0.5_wp, wp)
    a(1,3) = cmplx(-1.0_wp, 1.0_wp, wp)
    a(2,3) = cmplx(2.0_wp, -0.5_wp, wp)

    a_rf = a; a_mfi = a
    call clauu2('U', N, a_rf, N, info)
    call assert(info == 0, "clauu2 failed")
    call mfi_lauu2(a_mfi)
    call assert(all(abs(a_mfi - a_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(a_rf))), &
        "different result for mfi_lauu2")

    ! explicit uplo='U' with info
    a_mfi = a
    call mfi_lauu2(a_mfi, uplo='U', info=info)
    call assert(info == 0, "mfi_lauu2 failed")
    call assert(all(abs(a_mfi - a_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(a_rf))), &
        "different result for mfi_lauu2 (uplo=U, info)")

    ! lower
    a = 0.0_wp
    a(1,1) = 2.0_wp
    a(2,1) = 1.0_wp; a(2,2) = 3.0_wp
    a(3,1) = -1.0_wp; a(3,2) = 2.0_wp; a(3,3) = 4.0_wp
    a(2,1) = cmplx(1.0_wp,  0.5_wp, wp)
    a(3,1) = cmplx(-1.0_wp, 1.0_wp, wp)
    a(3,2) = cmplx(2.0_wp, -0.5_wp, wp)
    a_rf = a; a_mfi = a
    call clauu2('L', N, a_rf, N, info)
    call assert(info == 0, "clauu2 (L) failed")
    call mfi_lauu2(a_mfi, uplo='L', info=info)
    call assert(info == 0, "mfi_lauu2 (L) failed")
    call assert(all(abs(a_mfi - a_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(a_rf))), &
        "different result for mfi_lauu2 (L)")

    block
        complex(REAL32) :: a0(0,0)
        call mfi_lauu2(a0, info=info)
        call assert(info == 0, "mfi_lauu2 (n=0) failed")
    end block
end subroutine
subroutine test_zlauu2_gpu
    use f77_lapack, only: zlauu2
    use mfi_lapack, only: mfi_lauu2

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    complex(REAL64) :: a(N,N), a_rf(N,N), a_mfi(N,N)
    integer :: info

    a = 0.0_wp
    a(1,1) = 2.0_wp; a(1,2) = 1.0_wp; a(1,3) = -1.0_wp
                     a(2,2) = 3.0_wp; a(2,3) = 2.0_wp
                                      a(3,3) = 4.0_wp
    a(1,2) = cmplx(1.0_wp,  0.5_wp, wp)
    a(1,3) = cmplx(-1.0_wp, 1.0_wp, wp)
    a(2,3) = cmplx(2.0_wp, -0.5_wp, wp)

    a_rf = a; a_mfi = a
    call zlauu2('U', N, a_rf, N, info)
    call assert(info == 0, "zlauu2 failed")
    call mfi_lauu2(a_mfi)
    call assert(all(abs(a_mfi - a_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(a_rf))), &
        "different result for mfi_lauu2")

    ! explicit uplo='U' with info
    a_mfi = a
    call mfi_lauu2(a_mfi, uplo='U', info=info)
    call assert(info == 0, "mfi_lauu2 failed")
    call assert(all(abs(a_mfi - a_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(a_rf))), &
        "different result for mfi_lauu2 (uplo=U, info)")

    ! lower
    a = 0.0_wp
    a(1,1) = 2.0_wp
    a(2,1) = 1.0_wp; a(2,2) = 3.0_wp
    a(3,1) = -1.0_wp; a(3,2) = 2.0_wp; a(3,3) = 4.0_wp
    a(2,1) = cmplx(1.0_wp,  0.5_wp, wp)
    a(3,1) = cmplx(-1.0_wp, 1.0_wp, wp)
    a(3,2) = cmplx(2.0_wp, -0.5_wp, wp)
    a_rf = a; a_mfi = a
    call zlauu2('L', N, a_rf, N, info)
    call assert(info == 0, "zlauu2 (L) failed")
    call mfi_lauu2(a_mfi, uplo='L', info=info)
    call assert(info == 0, "mfi_lauu2 (L) failed")
    call assert(all(abs(a_mfi - a_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(a_rf))), &
        "different result for mfi_lauu2 (L)")

    block
        complex(REAL64) :: a0(0,0)
        call mfi_lauu2(a0, info=info)
        call assert(info == 0, "mfi_lauu2 (n=0) failed")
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


