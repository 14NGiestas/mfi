  program test_gtts2_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sgtts2, dgtts2, cgtts2, zgtts2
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
 call test_sgtts2_gpu 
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
        "testing [31ms[0m mfi_gtts2 ([32mGPU[0m) against [31msgtts2[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dgtts2_gpu 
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
        "testing [32md[0m mfi_gtts2 ([32mGPU[0m) against [32mdgtts2[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cgtts2_gpu 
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
        "testing [34mc[0m mfi_gtts2 ([32mGPU[0m) against [34mcgtts2[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zgtts2_gpu 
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
        "testing [33mz[0m mfi_gtts2 ([32mGPU[0m) against [33mzgtts2[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sgtts2_gpu
    use f77_lapack, only: sgtts2, sgttrf
    use mfi_lapack, only: mfi_gtts2

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2
    real(REAL32) :: dl(N-1), d(N), du(N-1), du2(N-2)
    real(REAL32) :: dl_rf(N-1), d_rf(N), du_rf(N-1), du2_rf(N-2)
    real(REAL32) :: b(N,NRHS), b_rf(N,NRHS), b_mfi(N,NRHS)
    integer :: ipiv(N), ipiv_rf(N), info

    dl = -1.0_wp
    d  = 2.0_wp
    du = -1.0_wp
    du2 = 0.0_wp
    b = 0.0_wp
    b(1,1) = 1.0_wp; b(2,1) = 0.0_wp; b(3,1) = 0.0_wp; b(4,1) = 1.0_wp
    b(1,2) = 0.0_wp; b(2,2) = 1.0_wp; b(3,2) = 1.0_wp; b(4,2) = 0.0_wp

    dl_rf = dl; d_rf = d; du_rf = du; du2_rf = du2; ipiv_rf = 0
    call sgttrf(N, dl_rf, d_rf, du_rf, du2_rf, ipiv_rf, info)
    call assert(info == 0, "sgttrf factorization failed")

    dl = dl_rf; d = d_rf; du = du_rf; du2 = du2_rf; ipiv = ipiv_rf
    b_rf = b; b_mfi = b
    call sgtts2(0, N, NRHS, dl_rf, d_rf, du_rf, du2_rf, ipiv_rf, b_rf, N)
    call mfi_gtts2(dl, d, du, du2, ipiv, b_mfi)

    call assert(all(abs(b_mfi - b_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(b_rf))), &
        "different result for mfi_gtts2")

    ! transpose
    b_rf = b; b_mfi = b
    call sgtts2(1, N, NRHS, dl_rf, d_rf, du_rf, du2_rf, ipiv_rf, b_rf, N)
    call mfi_gtts2(dl, d, du, du2, ipiv, b_mfi, trans='T')

    call assert(all(abs(b_mfi - b_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(b_rf))), &
        "different result for mfi_gtts2 (trans=T)")

    ! conjugate transpose (equivalent to T for real types)
    b_rf = b; b_mfi = b
    call sgtts2(2, N, NRHS, dl_rf, d_rf, du_rf, du2_rf, ipiv_rf, b_rf, N)
    call mfi_gtts2(dl, d, du, du2, ipiv, b_mfi, trans='C')

    call assert(all(abs(b_mfi - b_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(b_rf))), &
        "different result for mfi_gtts2 (trans=C)")

    block
        real(REAL32) :: dl0(0), d0(0), du0(0), du20(0), b0(0,0)
        integer :: ipiv0(0)
        call mfi_gtts2(dl0, d0, du0, du20, ipiv0, b0)
    end block
end subroutine
subroutine test_dgtts2_gpu
    use f77_lapack, only: dgtts2, dgttrf
    use mfi_lapack, only: mfi_gtts2

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2
    real(REAL64) :: dl(N-1), d(N), du(N-1), du2(N-2)
    real(REAL64) :: dl_rf(N-1), d_rf(N), du_rf(N-1), du2_rf(N-2)
    real(REAL64) :: b(N,NRHS), b_rf(N,NRHS), b_mfi(N,NRHS)
    integer :: ipiv(N), ipiv_rf(N), info

    dl = -1.0_wp
    d  = 2.0_wp
    du = -1.0_wp
    du2 = 0.0_wp
    b = 0.0_wp
    b(1,1) = 1.0_wp; b(2,1) = 0.0_wp; b(3,1) = 0.0_wp; b(4,1) = 1.0_wp
    b(1,2) = 0.0_wp; b(2,2) = 1.0_wp; b(3,2) = 1.0_wp; b(4,2) = 0.0_wp

    dl_rf = dl; d_rf = d; du_rf = du; du2_rf = du2; ipiv_rf = 0
    call dgttrf(N, dl_rf, d_rf, du_rf, du2_rf, ipiv_rf, info)
    call assert(info == 0, "dgttrf factorization failed")

    dl = dl_rf; d = d_rf; du = du_rf; du2 = du2_rf; ipiv = ipiv_rf
    b_rf = b; b_mfi = b
    call dgtts2(0, N, NRHS, dl_rf, d_rf, du_rf, du2_rf, ipiv_rf, b_rf, N)
    call mfi_gtts2(dl, d, du, du2, ipiv, b_mfi)

    call assert(all(abs(b_mfi - b_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(b_rf))), &
        "different result for mfi_gtts2")

    ! transpose
    b_rf = b; b_mfi = b
    call dgtts2(1, N, NRHS, dl_rf, d_rf, du_rf, du2_rf, ipiv_rf, b_rf, N)
    call mfi_gtts2(dl, d, du, du2, ipiv, b_mfi, trans='T')

    call assert(all(abs(b_mfi - b_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(b_rf))), &
        "different result for mfi_gtts2 (trans=T)")

    ! conjugate transpose (equivalent to T for real types)
    b_rf = b; b_mfi = b
    call dgtts2(2, N, NRHS, dl_rf, d_rf, du_rf, du2_rf, ipiv_rf, b_rf, N)
    call mfi_gtts2(dl, d, du, du2, ipiv, b_mfi, trans='C')

    call assert(all(abs(b_mfi - b_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(b_rf))), &
        "different result for mfi_gtts2 (trans=C)")

    block
        real(REAL64) :: dl0(0), d0(0), du0(0), du20(0), b0(0,0)
        integer :: ipiv0(0)
        call mfi_gtts2(dl0, d0, du0, du20, ipiv0, b0)
    end block
end subroutine
subroutine test_cgtts2_gpu
    use f77_lapack, only: cgtts2, cgttrf
    use mfi_lapack, only: mfi_gtts2

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2
    complex(REAL32) :: dl(N-1), d(N), du(N-1), du2(N-2)
    complex(REAL32) :: dl_rf(N-1), d_rf(N), du_rf(N-1), du2_rf(N-2)
    complex(REAL32) :: b(N,NRHS), b_rf(N,NRHS), b_mfi(N,NRHS)
    integer :: ipiv(N), ipiv_rf(N), info

    dl = -1.0_wp
    d  = 2.0_wp
    du = -1.0_wp
    du2 = 0.0_wp
    b = 0.0_wp
    b(1,1) = 1.0_wp; b(2,1) = 0.0_wp; b(3,1) = 0.0_wp; b(4,1) = 1.0_wp
    b(1,2) = 0.0_wp; b(2,2) = 1.0_wp; b(3,2) = 1.0_wp; b(4,2) = 0.0_wp
    dl = dl * cmplx(1.0_wp, 0.2_wp, wp)
    du = du * cmplx(1.0_wp,-0.1_wp, wp)
    d  = d  + cmplx(0.0_wp, 0.5_wp, wp)
    b(1,1) = cmplx(1.0_wp,  1.0_wp, wp)
    b(4,2) = cmplx(0.0_wp, -1.0_wp, wp)

    dl_rf = dl; d_rf = d; du_rf = du; du2_rf = du2; ipiv_rf = 0
    call cgttrf(N, dl_rf, d_rf, du_rf, du2_rf, ipiv_rf, info)
    call assert(info == 0, "cgttrf factorization failed")

    dl = dl_rf; d = d_rf; du = du_rf; du2 = du2_rf; ipiv = ipiv_rf
    b_rf = b; b_mfi = b
    call cgtts2(0, N, NRHS, dl_rf, d_rf, du_rf, du2_rf, ipiv_rf, b_rf, N)
    call mfi_gtts2(dl, d, du, du2, ipiv, b_mfi)

    call assert(all(abs(b_mfi - b_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(b_rf))), &
        "different result for mfi_gtts2")

    ! transpose
    b_rf = b; b_mfi = b
    call cgtts2(1, N, NRHS, dl_rf, d_rf, du_rf, du2_rf, ipiv_rf, b_rf, N)
    call mfi_gtts2(dl, d, du, du2, ipiv, b_mfi, trans='T')

    call assert(all(abs(b_mfi - b_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(b_rf))), &
        "different result for mfi_gtts2 (trans=T)")

    ! conjugate transpose (equivalent to T for real types)
    b_rf = b; b_mfi = b
    call cgtts2(2, N, NRHS, dl_rf, d_rf, du_rf, du2_rf, ipiv_rf, b_rf, N)
    call mfi_gtts2(dl, d, du, du2, ipiv, b_mfi, trans='C')

    call assert(all(abs(b_mfi - b_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(b_rf))), &
        "different result for mfi_gtts2 (trans=C)")

    block
        complex(REAL32) :: dl0(0), d0(0), du0(0), du20(0), b0(0,0)
        integer :: ipiv0(0)
        call mfi_gtts2(dl0, d0, du0, du20, ipiv0, b0)
    end block
end subroutine
subroutine test_zgtts2_gpu
    use f77_lapack, only: zgtts2, zgttrf
    use mfi_lapack, only: mfi_gtts2

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2
    complex(REAL64) :: dl(N-1), d(N), du(N-1), du2(N-2)
    complex(REAL64) :: dl_rf(N-1), d_rf(N), du_rf(N-1), du2_rf(N-2)
    complex(REAL64) :: b(N,NRHS), b_rf(N,NRHS), b_mfi(N,NRHS)
    integer :: ipiv(N), ipiv_rf(N), info

    dl = -1.0_wp
    d  = 2.0_wp
    du = -1.0_wp
    du2 = 0.0_wp
    b = 0.0_wp
    b(1,1) = 1.0_wp; b(2,1) = 0.0_wp; b(3,1) = 0.0_wp; b(4,1) = 1.0_wp
    b(1,2) = 0.0_wp; b(2,2) = 1.0_wp; b(3,2) = 1.0_wp; b(4,2) = 0.0_wp
    dl = dl * cmplx(1.0_wp, 0.2_wp, wp)
    du = du * cmplx(1.0_wp,-0.1_wp, wp)
    d  = d  + cmplx(0.0_wp, 0.5_wp, wp)
    b(1,1) = cmplx(1.0_wp,  1.0_wp, wp)
    b(4,2) = cmplx(0.0_wp, -1.0_wp, wp)

    dl_rf = dl; d_rf = d; du_rf = du; du2_rf = du2; ipiv_rf = 0
    call zgttrf(N, dl_rf, d_rf, du_rf, du2_rf, ipiv_rf, info)
    call assert(info == 0, "zgttrf factorization failed")

    dl = dl_rf; d = d_rf; du = du_rf; du2 = du2_rf; ipiv = ipiv_rf
    b_rf = b; b_mfi = b
    call zgtts2(0, N, NRHS, dl_rf, d_rf, du_rf, du2_rf, ipiv_rf, b_rf, N)
    call mfi_gtts2(dl, d, du, du2, ipiv, b_mfi)

    call assert(all(abs(b_mfi - b_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(b_rf))), &
        "different result for mfi_gtts2")

    ! transpose
    b_rf = b; b_mfi = b
    call zgtts2(1, N, NRHS, dl_rf, d_rf, du_rf, du2_rf, ipiv_rf, b_rf, N)
    call mfi_gtts2(dl, d, du, du2, ipiv, b_mfi, trans='T')

    call assert(all(abs(b_mfi - b_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(b_rf))), &
        "different result for mfi_gtts2 (trans=T)")

    ! conjugate transpose (equivalent to T for real types)
    b_rf = b; b_mfi = b
    call zgtts2(2, N, NRHS, dl_rf, d_rf, du_rf, du2_rf, ipiv_rf, b_rf, N)
    call mfi_gtts2(dl, d, du, du2, ipiv, b_mfi, trans='C')

    call assert(all(abs(b_mfi - b_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp, abs(b_rf))), &
        "different result for mfi_gtts2 (trans=C)")

    block
        complex(REAL64) :: dl0(0), d0(0), du0(0), du20(0), b0(0,0)
        integer :: ipiv0(0)
        call mfi_gtts2(dl0, d0, du0, du20, ipiv0, b0)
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


