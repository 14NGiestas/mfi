  program test_lagtm_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: slagtm, dlagtm, clagtm, zlagtm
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
 call test_slagtm_gpu 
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
        "testing [31ms[0m mfi_lagtm ([32mGPU[0m) against [31mslagtm[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dlagtm_gpu 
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
        "testing [32md[0m mfi_lagtm ([32mGPU[0m) against [32mdlagtm[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_clagtm_gpu 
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
        "testing [34mc[0m mfi_lagtm ([32mGPU[0m) against [34mclagtm[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zlagtm_gpu 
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
        "testing [33mz[0m mfi_lagtm ([32mGPU[0m) against [33mzlagtm[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_slagtm_gpu
    use f77_lapack, only: slagtm
    use mfi_lapack, only: mfi_lagtm

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2
    real(wp), parameter :: alpha = 1.0_wp, beta = 0.0_wp
    real(REAL32) :: dl(N-1), d(N), du(N-1), x(N,NRHS), b(N,NRHS), b_rf(N,NRHS), b_mfi(N,NRHS)

    dl = -1.0_wp
    d  = 2.0_wp
    du = -1.0_wp
    x = 0.0_wp
    b = 1.0_wp
    x(1,1) = 1.0_wp; x(2,1) = 2.0_wp; x(3,1) = 3.0_wp; x(4,1) = 4.0_wp
    x(1,2) = 0.0_wp; x(2,2) = 1.0_wp; x(3,2) = 0.0_wp; x(4,2) = 1.0_wp

    b_rf = b
    b_mfi = b
    call slagtm('N', N, NRHS, alpha, dl, d, du, x, N, beta, b_rf, N)
    call mfi_lagtm(dl, d, du, x, b_mfi, alpha, beta)

    call assert(all(abs(b_mfi - b_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(b_rf))), &
        "different result for mfi_lagtm")

    ! transpose
    b_rf = b; b_mfi = b
    call slagtm('T', N, NRHS, alpha, dl, d, du, x, N, beta, b_rf, N)
    call mfi_lagtm(dl, d, du, x, b_mfi, alpha, beta, trans='T')
    call assert(all(abs(b_mfi - b_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(b_rf))), &
        "different result for mfi_lagtm (trans=T)")

    ! conjugate transpose (equivalent to T for real types)
    b_rf = b; b_mfi = b
    call slagtm('C', N, NRHS, alpha, dl, d, du, x, N, beta, b_rf, N)
    call mfi_lagtm(dl, d, du, x, b_mfi, alpha, beta, trans='C')
    call assert(all(abs(b_mfi - b_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(b_rf))), &
        "different result for mfi_lagtm (trans=C)")
end subroutine
subroutine test_dlagtm_gpu
    use f77_lapack, only: dlagtm
    use mfi_lapack, only: mfi_lagtm

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2
    real(wp), parameter :: alpha = 1.0_wp, beta = 0.0_wp
    real(REAL64) :: dl(N-1), d(N), du(N-1), x(N,NRHS), b(N,NRHS), b_rf(N,NRHS), b_mfi(N,NRHS)

    dl = -1.0_wp
    d  = 2.0_wp
    du = -1.0_wp
    x = 0.0_wp
    b = 1.0_wp
    x(1,1) = 1.0_wp; x(2,1) = 2.0_wp; x(3,1) = 3.0_wp; x(4,1) = 4.0_wp
    x(1,2) = 0.0_wp; x(2,2) = 1.0_wp; x(3,2) = 0.0_wp; x(4,2) = 1.0_wp

    b_rf = b
    b_mfi = b
    call dlagtm('N', N, NRHS, alpha, dl, d, du, x, N, beta, b_rf, N)
    call mfi_lagtm(dl, d, du, x, b_mfi, alpha, beta)

    call assert(all(abs(b_mfi - b_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(b_rf))), &
        "different result for mfi_lagtm")

    ! transpose
    b_rf = b; b_mfi = b
    call dlagtm('T', N, NRHS, alpha, dl, d, du, x, N, beta, b_rf, N)
    call mfi_lagtm(dl, d, du, x, b_mfi, alpha, beta, trans='T')
    call assert(all(abs(b_mfi - b_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(b_rf))), &
        "different result for mfi_lagtm (trans=T)")

    ! conjugate transpose (equivalent to T for real types)
    b_rf = b; b_mfi = b
    call dlagtm('C', N, NRHS, alpha, dl, d, du, x, N, beta, b_rf, N)
    call mfi_lagtm(dl, d, du, x, b_mfi, alpha, beta, trans='C')
    call assert(all(abs(b_mfi - b_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(b_rf))), &
        "different result for mfi_lagtm (trans=C)")
end subroutine
subroutine test_clagtm_gpu
    use f77_lapack, only: clagtm
    use mfi_lapack, only: mfi_lagtm

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2
    real(wp), parameter :: alpha = 1.0_wp, beta = 0.0_wp
    complex(REAL32) :: dl(N-1), d(N), du(N-1), x(N,NRHS), b(N,NRHS), b_rf(N,NRHS), b_mfi(N,NRHS)

    dl = -1.0_wp
    d  = 2.0_wp
    du = -1.0_wp
    x = 0.0_wp
    b = 1.0_wp
    x(1,1) = 1.0_wp; x(2,1) = 2.0_wp; x(3,1) = 3.0_wp; x(4,1) = 4.0_wp
    x(1,2) = 0.0_wp; x(2,2) = 1.0_wp; x(3,2) = 0.0_wp; x(4,2) = 1.0_wp
    dl = dl * cmplx(1.0_wp, 0.2_wp, wp)
    du = du * cmplx(1.0_wp,-0.1_wp, wp)
    d  = d  + cmplx(0.0_wp, 0.3_wp, wp)
    x(1,1) = cmplx(1.0_wp, -1.0_wp, wp)
    b(2,2) = cmplx(1.0_wp, 0.5_wp, wp)

    b_rf = b
    b_mfi = b
    call clagtm('N', N, NRHS, alpha, dl, d, du, x, N, beta, b_rf, N)
    call mfi_lagtm(dl, d, du, x, b_mfi, alpha, beta)

    call assert(all(abs(b_mfi - b_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(b_rf))), &
        "different result for mfi_lagtm")

    ! transpose
    b_rf = b; b_mfi = b
    call clagtm('T', N, NRHS, alpha, dl, d, du, x, N, beta, b_rf, N)
    call mfi_lagtm(dl, d, du, x, b_mfi, alpha, beta, trans='T')
    call assert(all(abs(b_mfi - b_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(b_rf))), &
        "different result for mfi_lagtm (trans=T)")

    ! conjugate transpose (equivalent to T for real types)
    b_rf = b; b_mfi = b
    call clagtm('C', N, NRHS, alpha, dl, d, du, x, N, beta, b_rf, N)
    call mfi_lagtm(dl, d, du, x, b_mfi, alpha, beta, trans='C')
    call assert(all(abs(b_mfi - b_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(b_rf))), &
        "different result for mfi_lagtm (trans=C)")
end subroutine
subroutine test_zlagtm_gpu
    use f77_lapack, only: zlagtm
    use mfi_lapack, only: mfi_lagtm

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2
    real(wp), parameter :: alpha = 1.0_wp, beta = 0.0_wp
    complex(REAL64) :: dl(N-1), d(N), du(N-1), x(N,NRHS), b(N,NRHS), b_rf(N,NRHS), b_mfi(N,NRHS)

    dl = -1.0_wp
    d  = 2.0_wp
    du = -1.0_wp
    x = 0.0_wp
    b = 1.0_wp
    x(1,1) = 1.0_wp; x(2,1) = 2.0_wp; x(3,1) = 3.0_wp; x(4,1) = 4.0_wp
    x(1,2) = 0.0_wp; x(2,2) = 1.0_wp; x(3,2) = 0.0_wp; x(4,2) = 1.0_wp
    dl = dl * cmplx(1.0_wp, 0.2_wp, wp)
    du = du * cmplx(1.0_wp,-0.1_wp, wp)
    d  = d  + cmplx(0.0_wp, 0.3_wp, wp)
    x(1,1) = cmplx(1.0_wp, -1.0_wp, wp)
    b(2,2) = cmplx(1.0_wp, 0.5_wp, wp)

    b_rf = b
    b_mfi = b
    call zlagtm('N', N, NRHS, alpha, dl, d, du, x, N, beta, b_rf, N)
    call mfi_lagtm(dl, d, du, x, b_mfi, alpha, beta)

    call assert(all(abs(b_mfi - b_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(b_rf))), &
        "different result for mfi_lagtm")

    ! transpose
    b_rf = b; b_mfi = b
    call zlagtm('T', N, NRHS, alpha, dl, d, du, x, N, beta, b_rf, N)
    call mfi_lagtm(dl, d, du, x, b_mfi, alpha, beta, trans='T')
    call assert(all(abs(b_mfi - b_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(b_rf))), &
        "different result for mfi_lagtm (trans=T)")

    ! conjugate transpose (equivalent to T for real types)
    b_rf = b; b_mfi = b
    call zlagtm('C', N, NRHS, alpha, dl, d, du, x, N, beta, b_rf, N)
    call mfi_lagtm(dl, d, du, x, b_mfi, alpha, beta, trans='C')
    call assert(all(abs(b_mfi - b_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(b_rf))), &
        "different result for mfi_lagtm (trans=C)")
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


