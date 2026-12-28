  program test_lange_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: slange, dlange, clange, zlange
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
 call test_slange_gpu 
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
        "testing [31ms[0m mfi_lange ([32mGPU[0m) against [31mslange[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dlange_gpu 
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
        "testing [32md[0m mfi_lange ([32mGPU[0m) against [32mdlange[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_clange_gpu 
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
        "testing [34mc[0m mfi_lange ([32mGPU[0m) against [34mclange[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zlange_gpu 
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
        "testing [33mz[0m mfi_lange ([32mGPU[0m) against [33mzlange[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_slange_gpu
    use f77_lapack, only: slange
    use mfi_blas
    use mfi_lapack, only: mfi_lange

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 3, N = 2
    real(REAL32) :: r_rf, r_mfi, tol, work(M)
    real(REAL32) :: A(M,N)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    A(1,1) =  1.0_wp; A(1,2) = -2.0_wp
    A(2,1) =  3.0_wp; A(2,2) =  0.5_wp
    A(3,1) = -1.0_wp; A(3,2) =  4.0_wp

    r_rf = slange('1', M, N, A, M, work)
    r_mfi = mfi_lange(A)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_lange")

    r_rf = slange('I', M, N, A, M, work)
    r_mfi = mfi_lange(A, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different infinity-norm for mfi_lange")

    r_rf = slange('F', M, N, A, M, work)
    r_mfi = mfi_lange(A, norm='F')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different Frobenius-norm for mfi_lange")

    r_rf = slange('M', M, N, A, M, work)
    r_mfi = mfi_lange(A, norm='M')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different max-norm for mfi_lange")

    r_rf = slange('O', M, N, A, M, work)
    r_mfi = mfi_lange(A, norm='O')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different one-norm alias for mfi_lange")

    r_rf = slange('E', M, N, A, M, work)
    r_mfi = mfi_lange(A, norm='E')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different E-norm alias for mfi_lange")

    r_rf = slange('i', M, N, A, M, work)
    r_mfi = mfi_lange(A, norm='i')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lowercase i-norm for mfi_lange")

    ! n=0 / m=0
    block
        real(REAL32) :: A0(0,2), A1(2,0)
        real(REAL32) :: w0(1)
        r_rf = slange('I', 0, 2, A0, 1, w0)
        r_mfi = mfi_lange(A0, norm='I')
        call assert(abs(r_mfi - r_rf) <= tol, "different m=0 norm for mfi_lange")
        r_rf = slange('1', 2, 0, A1, 2, w0)
        r_mfi = mfi_lange(A1)
        call assert(abs(r_mfi - r_rf) <= tol, "different n=0 norm for mfi_lange")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dlange_gpu
    use f77_lapack, only: dlange
    use mfi_blas
    use mfi_lapack, only: mfi_lange

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 3, N = 2
    real(REAL64) :: r_rf, r_mfi, tol, work(M)
    real(REAL64) :: A(M,N)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    A(1,1) =  1.0_wp; A(1,2) = -2.0_wp
    A(2,1) =  3.0_wp; A(2,2) =  0.5_wp
    A(3,1) = -1.0_wp; A(3,2) =  4.0_wp

    r_rf = dlange('1', M, N, A, M, work)
    r_mfi = mfi_lange(A)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_lange")

    r_rf = dlange('I', M, N, A, M, work)
    r_mfi = mfi_lange(A, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different infinity-norm for mfi_lange")

    r_rf = dlange('F', M, N, A, M, work)
    r_mfi = mfi_lange(A, norm='F')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different Frobenius-norm for mfi_lange")

    r_rf = dlange('M', M, N, A, M, work)
    r_mfi = mfi_lange(A, norm='M')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different max-norm for mfi_lange")

    r_rf = dlange('O', M, N, A, M, work)
    r_mfi = mfi_lange(A, norm='O')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different one-norm alias for mfi_lange")

    r_rf = dlange('E', M, N, A, M, work)
    r_mfi = mfi_lange(A, norm='E')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different E-norm alias for mfi_lange")

    r_rf = dlange('i', M, N, A, M, work)
    r_mfi = mfi_lange(A, norm='i')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lowercase i-norm for mfi_lange")

    ! n=0 / m=0
    block
        real(REAL64) :: A0(0,2), A1(2,0)
        real(REAL64) :: w0(1)
        r_rf = dlange('I', 0, 2, A0, 1, w0)
        r_mfi = mfi_lange(A0, norm='I')
        call assert(abs(r_mfi - r_rf) <= tol, "different m=0 norm for mfi_lange")
        r_rf = dlange('1', 2, 0, A1, 2, w0)
        r_mfi = mfi_lange(A1)
        call assert(abs(r_mfi - r_rf) <= tol, "different n=0 norm for mfi_lange")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_clange_gpu
    use f77_lapack, only: clange
    use mfi_blas
    use mfi_lapack, only: mfi_lange

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 3, N = 2
    real(REAL32) :: r_rf, r_mfi, tol, work(M)
    complex(REAL32) :: A(M,N)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    A(1,1) =  1.0_wp; A(1,2) = -2.0_wp
    A(2,1) =  3.0_wp; A(2,2) =  0.5_wp
    A(3,1) = -1.0_wp; A(3,2) =  4.0_wp
    A(2,1) = cmplx(3.0_wp, -1.0_wp, wp)
    A(3,2) = cmplx(4.0_wp,  0.5_wp, wp)

    r_rf = clange('1', M, N, A, M, work)
    r_mfi = mfi_lange(A)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_lange")

    r_rf = clange('I', M, N, A, M, work)
    r_mfi = mfi_lange(A, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different infinity-norm for mfi_lange")

    r_rf = clange('F', M, N, A, M, work)
    r_mfi = mfi_lange(A, norm='F')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different Frobenius-norm for mfi_lange")

    r_rf = clange('M', M, N, A, M, work)
    r_mfi = mfi_lange(A, norm='M')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different max-norm for mfi_lange")

    r_rf = clange('O', M, N, A, M, work)
    r_mfi = mfi_lange(A, norm='O')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different one-norm alias for mfi_lange")

    r_rf = clange('E', M, N, A, M, work)
    r_mfi = mfi_lange(A, norm='E')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different E-norm alias for mfi_lange")

    r_rf = clange('i', M, N, A, M, work)
    r_mfi = mfi_lange(A, norm='i')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lowercase i-norm for mfi_lange")

    ! n=0 / m=0
    block
        complex(REAL32) :: A0(0,2), A1(2,0)
        real(REAL32) :: w0(1)
        r_rf = clange('I', 0, 2, A0, 1, w0)
        r_mfi = mfi_lange(A0, norm='I')
        call assert(abs(r_mfi - r_rf) <= tol, "different m=0 norm for mfi_lange")
        r_rf = clange('1', 2, 0, A1, 2, w0)
        r_mfi = mfi_lange(A1)
        call assert(abs(r_mfi - r_rf) <= tol, "different n=0 norm for mfi_lange")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zlange_gpu
    use f77_lapack, only: zlange
    use mfi_blas
    use mfi_lapack, only: mfi_lange

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 3, N = 2
    real(REAL64) :: r_rf, r_mfi, tol, work(M)
    complex(REAL64) :: A(M,N)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    A(1,1) =  1.0_wp; A(1,2) = -2.0_wp
    A(2,1) =  3.0_wp; A(2,2) =  0.5_wp
    A(3,1) = -1.0_wp; A(3,2) =  4.0_wp
    A(2,1) = cmplx(3.0_wp, -1.0_wp, wp)
    A(3,2) = cmplx(4.0_wp,  0.5_wp, wp)

    r_rf = zlange('1', M, N, A, M, work)
    r_mfi = mfi_lange(A)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_lange")

    r_rf = zlange('I', M, N, A, M, work)
    r_mfi = mfi_lange(A, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different infinity-norm for mfi_lange")

    r_rf = zlange('F', M, N, A, M, work)
    r_mfi = mfi_lange(A, norm='F')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different Frobenius-norm for mfi_lange")

    r_rf = zlange('M', M, N, A, M, work)
    r_mfi = mfi_lange(A, norm='M')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different max-norm for mfi_lange")

    r_rf = zlange('O', M, N, A, M, work)
    r_mfi = mfi_lange(A, norm='O')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different one-norm alias for mfi_lange")

    r_rf = zlange('E', M, N, A, M, work)
    r_mfi = mfi_lange(A, norm='E')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different E-norm alias for mfi_lange")

    r_rf = zlange('i', M, N, A, M, work)
    r_mfi = mfi_lange(A, norm='i')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lowercase i-norm for mfi_lange")

    ! n=0 / m=0
    block
        complex(REAL64) :: A0(0,2), A1(2,0)
        real(REAL64) :: w0(1)
        r_rf = zlange('I', 0, 2, A0, 1, w0)
        r_mfi = mfi_lange(A0, norm='I')
        call assert(abs(r_mfi - r_rf) <= tol, "different m=0 norm for mfi_lange")
        r_rf = zlange('1', 2, 0, A1, 2, w0)
        r_mfi = mfi_lange(A1)
        call assert(abs(r_mfi - r_rf) <= tol, "different n=0 norm for mfi_lange")
    end block

    call mfi_force_cpu()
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


