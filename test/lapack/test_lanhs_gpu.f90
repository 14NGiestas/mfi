  program test_lanhs_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: slanhs, dlanhs, clanhs, zlanhs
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
 call test_slanhs_gpu 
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
        "testing [31ms[0m mfi_lanhs ([32mGPU[0m) against [31mslanhs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dlanhs_gpu 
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
        "testing [32md[0m mfi_lanhs ([32mGPU[0m) against [32mdlanhs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_clanhs_gpu 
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
        "testing [34mc[0m mfi_lanhs ([32mGPU[0m) against [34mclanhs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zlanhs_gpu 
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
        "testing [33mz[0m mfi_lanhs ([32mGPU[0m) against [33mzlanhs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_slanhs_gpu
    use f77_lapack, only: slanhs
    use mfi_blas
    use mfi_lapack, only: mfi_lanhs

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    real(REAL32) :: r_rf, r_mfi, tol
    real(REAL32) :: A(N,N)
    real(REAL32) :: work(N)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    A(1,1) = 4.0_wp; A(1,2) = 1.0_wp; A(1,3) = -2.0_wp; A(1,4) = 0.5_wp
    A(2,1) = 3.0_wp; A(2,2) = 5.0_wp; A(2,3) = 1.0_wp;  A(2,4) = -1.0_wp
                     A(3,2) = 2.0_wp; A(3,3) = 6.0_wp;  A(3,4) = 1.0_wp
                                      A(4,3) = 1.0_wp;  A(4,4) = 7.0_wp

    r_rf = slanhs('1', N, A, N, work)
    r_mfi = mfi_lanhs(A)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_lanhs")

    r_rf = slanhs('I', N, A, N, work)
    r_mfi = mfi_lanhs(A, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different infinity-norm for mfi_lanhs")

    r_rf = slanhs('F', N, A, N, work)
    r_mfi = mfi_lanhs(A, norm='F')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different Frobenius-norm for mfi_lanhs")

    r_rf = slanhs('M', N, A, N, work)
    r_mfi = mfi_lanhs(A, norm='M')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different max-norm for mfi_lanhs")

    call mfi_force_cpu()
end subroutine
subroutine test_dlanhs_gpu
    use f77_lapack, only: dlanhs
    use mfi_blas
    use mfi_lapack, only: mfi_lanhs

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    real(REAL64) :: r_rf, r_mfi, tol
    real(REAL64) :: A(N,N)
    real(REAL64) :: work(N)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    A(1,1) = 4.0_wp; A(1,2) = 1.0_wp; A(1,3) = -2.0_wp; A(1,4) = 0.5_wp
    A(2,1) = 3.0_wp; A(2,2) = 5.0_wp; A(2,3) = 1.0_wp;  A(2,4) = -1.0_wp
                     A(3,2) = 2.0_wp; A(3,3) = 6.0_wp;  A(3,4) = 1.0_wp
                                      A(4,3) = 1.0_wp;  A(4,4) = 7.0_wp

    r_rf = dlanhs('1', N, A, N, work)
    r_mfi = mfi_lanhs(A)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_lanhs")

    r_rf = dlanhs('I', N, A, N, work)
    r_mfi = mfi_lanhs(A, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different infinity-norm for mfi_lanhs")

    r_rf = dlanhs('F', N, A, N, work)
    r_mfi = mfi_lanhs(A, norm='F')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different Frobenius-norm for mfi_lanhs")

    r_rf = dlanhs('M', N, A, N, work)
    r_mfi = mfi_lanhs(A, norm='M')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different max-norm for mfi_lanhs")

    call mfi_force_cpu()
end subroutine
subroutine test_clanhs_gpu
    use f77_lapack, only: clanhs
    use mfi_blas
    use mfi_lapack, only: mfi_lanhs

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    real(REAL32) :: r_rf, r_mfi, tol
    complex(REAL32) :: A(N,N)
    real(REAL32) :: work(N)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    A(1,1) = 4.0_wp; A(1,2) = 1.0_wp; A(1,3) = -2.0_wp; A(1,4) = 0.5_wp
    A(2,1) = 3.0_wp; A(2,2) = 5.0_wp; A(2,3) = 1.0_wp;  A(2,4) = -1.0_wp
                     A(3,2) = 2.0_wp; A(3,3) = 6.0_wp;  A(3,4) = 1.0_wp
                                      A(4,3) = 1.0_wp;  A(4,4) = 7.0_wp
    A(1,2) = cmplx(1.0_wp, 0.5_wp, wp)
    A(3,2) = cmplx(2.0_wp, -1.0_wp, wp)

    r_rf = clanhs('1', N, A, N, work)
    r_mfi = mfi_lanhs(A)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_lanhs")

    r_rf = clanhs('I', N, A, N, work)
    r_mfi = mfi_lanhs(A, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different infinity-norm for mfi_lanhs")

    r_rf = clanhs('F', N, A, N, work)
    r_mfi = mfi_lanhs(A, norm='F')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different Frobenius-norm for mfi_lanhs")

    r_rf = clanhs('M', N, A, N, work)
    r_mfi = mfi_lanhs(A, norm='M')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different max-norm for mfi_lanhs")

    call mfi_force_cpu()
end subroutine
subroutine test_zlanhs_gpu
    use f77_lapack, only: zlanhs
    use mfi_blas
    use mfi_lapack, only: mfi_lanhs

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    real(REAL64) :: r_rf, r_mfi, tol
    complex(REAL64) :: A(N,N)
    real(REAL64) :: work(N)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    A(1,1) = 4.0_wp; A(1,2) = 1.0_wp; A(1,3) = -2.0_wp; A(1,4) = 0.5_wp
    A(2,1) = 3.0_wp; A(2,2) = 5.0_wp; A(2,3) = 1.0_wp;  A(2,4) = -1.0_wp
                     A(3,2) = 2.0_wp; A(3,3) = 6.0_wp;  A(3,4) = 1.0_wp
                                      A(4,3) = 1.0_wp;  A(4,4) = 7.0_wp
    A(1,2) = cmplx(1.0_wp, 0.5_wp, wp)
    A(3,2) = cmplx(2.0_wp, -1.0_wp, wp)

    r_rf = zlanhs('1', N, A, N, work)
    r_mfi = mfi_lanhs(A)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_lanhs")

    r_rf = zlanhs('I', N, A, N, work)
    r_mfi = mfi_lanhs(A, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different infinity-norm for mfi_lanhs")

    r_rf = zlanhs('F', N, A, N, work)
    r_mfi = mfi_lanhs(A, norm='F')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different Frobenius-norm for mfi_lanhs")

    r_rf = zlanhs('M', N, A, N, work)
    r_mfi = mfi_lanhs(A, norm='M')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different max-norm for mfi_lanhs")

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


