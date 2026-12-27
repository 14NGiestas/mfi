  program test_lansp_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: slansp, dlansp, clansp, zlansp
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
 call test_slansp_gpu 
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
        "testing [31ms[0m mfi_lansp ([32mGPU[0m) against [31mslansp[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dlansp_gpu 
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
        "testing [32md[0m mfi_lansp ([32mGPU[0m) against [32mdlansp[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_clansp_gpu 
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
        "testing [34mc[0m mfi_lansp ([32mGPU[0m) against [34mclansp[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zlansp_gpu 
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
        "testing [33mz[0m mfi_lansp ([32mGPU[0m) against [33mzlansp[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_slansp_gpu
    use f77_lapack, only: slansp
    use mfi_blas
    use mfi_lapack, only: mfi_lansp

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    real(REAL32) :: r_rf, r_mfi, tol, work(N)
    real(REAL32) :: APU(N*(N+1)/2), APL(N*(N+1)/2)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Upper packed: col1 (1,1), col2 (1,2),(2,2), col3 (1,3),(2,3),(3,3), col4 (1,4),(2,4),(3,4),(4,4)
    APU = [real(REAL32) :: &
        4.0_wp, &
        1.0_wp, 5.0_wp, &
       -2.0_wp, 2.0_wp, 6.0_wp, &
        0.5_wp,-1.0_wp, 3.0_wp, 7.0_wp]

    r_rf = slansp('1', 'U', N, APU, work)
    r_mfi = mfi_lansp(APU)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_lansp")

    r_rf = slansp('I', 'U', N, APU, work)
    r_mfi = mfi_lansp(APU, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different infinity-norm for mfi_lansp")

    r_rf = slansp('F', 'U', N, APU, work)
    r_mfi = mfi_lansp(APU, norm='F')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different Frobenius-norm for mfi_lansp")

    r_rf = slansp('M', 'U', N, APU, work)
    r_mfi = mfi_lansp(APU, norm='M')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different max-norm for mfi_lansp")

    ! Lower packed: col1 (1,1),(2,1),(3,1),(4,1), col2 (2,2),(3,2),(4,2), col3 (3,3),(4,3), col4 (4,4)
    APL = [real(REAL32) :: &
        4.0_wp, 1.0_wp, -2.0_wp, 0.5_wp, &
                5.0_wp,  2.0_wp,-1.0_wp, &
                         6.0_wp, 3.0_wp, &
                                 7.0_wp]

    r_rf = slansp('1', 'L', N, APL, work)
    r_mfi = mfi_lansp(APL, uplo='L')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower 1-norm for mfi_lansp")

    r_rf = slansp('O', 'L', N, APL, work)
    r_mfi = mfi_lansp(APL, uplo='L', norm='O')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower one-norm alias for mfi_lansp")

    r_rf = slansp('E', 'L', N, APL, work)
    r_mfi = mfi_lansp(APL, uplo='L', norm='E')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower E-norm alias for mfi_lansp")

    call mfi_force_cpu()
end subroutine
subroutine test_dlansp_gpu
    use f77_lapack, only: dlansp
    use mfi_blas
    use mfi_lapack, only: mfi_lansp

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    real(REAL64) :: r_rf, r_mfi, tol, work(N)
    real(REAL64) :: APU(N*(N+1)/2), APL(N*(N+1)/2)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Upper packed: col1 (1,1), col2 (1,2),(2,2), col3 (1,3),(2,3),(3,3), col4 (1,4),(2,4),(3,4),(4,4)
    APU = [real(REAL64) :: &
        4.0_wp, &
        1.0_wp, 5.0_wp, &
       -2.0_wp, 2.0_wp, 6.0_wp, &
        0.5_wp,-1.0_wp, 3.0_wp, 7.0_wp]

    r_rf = dlansp('1', 'U', N, APU, work)
    r_mfi = mfi_lansp(APU)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_lansp")

    r_rf = dlansp('I', 'U', N, APU, work)
    r_mfi = mfi_lansp(APU, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different infinity-norm for mfi_lansp")

    r_rf = dlansp('F', 'U', N, APU, work)
    r_mfi = mfi_lansp(APU, norm='F')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different Frobenius-norm for mfi_lansp")

    r_rf = dlansp('M', 'U', N, APU, work)
    r_mfi = mfi_lansp(APU, norm='M')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different max-norm for mfi_lansp")

    ! Lower packed: col1 (1,1),(2,1),(3,1),(4,1), col2 (2,2),(3,2),(4,2), col3 (3,3),(4,3), col4 (4,4)
    APL = [real(REAL64) :: &
        4.0_wp, 1.0_wp, -2.0_wp, 0.5_wp, &
                5.0_wp,  2.0_wp,-1.0_wp, &
                         6.0_wp, 3.0_wp, &
                                 7.0_wp]

    r_rf = dlansp('1', 'L', N, APL, work)
    r_mfi = mfi_lansp(APL, uplo='L')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower 1-norm for mfi_lansp")

    r_rf = dlansp('O', 'L', N, APL, work)
    r_mfi = mfi_lansp(APL, uplo='L', norm='O')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower one-norm alias for mfi_lansp")

    r_rf = dlansp('E', 'L', N, APL, work)
    r_mfi = mfi_lansp(APL, uplo='L', norm='E')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower E-norm alias for mfi_lansp")

    call mfi_force_cpu()
end subroutine
subroutine test_clansp_gpu
    use f77_lapack, only: clansp
    use mfi_blas
    use mfi_lapack, only: mfi_lansp

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    real(REAL32) :: r_rf, r_mfi, tol, work(N)
    complex(REAL32) :: APU(N*(N+1)/2), APL(N*(N+1)/2)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Upper packed: col1 (1,1), col2 (1,2),(2,2), col3 (1,3),(2,3),(3,3), col4 (1,4),(2,4),(3,4),(4,4)
    APU = [complex(REAL32) :: &
        cmplx(4.0_wp,0.0_wp,wp), &
        cmplx(1.0_wp,0.0_wp,wp), cmplx(5.0_wp,0.0_wp,wp), &
        cmplx(-2.0_wp,0.5_wp,wp), cmplx(2.0_wp,0.0_wp,wp), cmplx(6.0_wp,0.0_wp,wp), &
        cmplx(0.5_wp,0.0_wp,wp), cmplx(-1.0_wp,0.0_wp,wp), cmplx(3.0_wp,-1.0_wp,wp), cmplx(7.0_wp,0.0_wp,wp)]

    r_rf = clansp('1', 'U', N, APU, work)
    r_mfi = mfi_lansp(APU)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_lansp")

    r_rf = clansp('I', 'U', N, APU, work)
    r_mfi = mfi_lansp(APU, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different infinity-norm for mfi_lansp")

    r_rf = clansp('F', 'U', N, APU, work)
    r_mfi = mfi_lansp(APU, norm='F')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different Frobenius-norm for mfi_lansp")

    r_rf = clansp('M', 'U', N, APU, work)
    r_mfi = mfi_lansp(APU, norm='M')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different max-norm for mfi_lansp")

    ! Lower packed: col1 (1,1),(2,1),(3,1),(4,1), col2 (2,2),(3,2),(4,2), col3 (3,3),(4,3), col4 (4,4)
    APL = [complex(REAL32) :: &
        cmplx(4.0_wp,0.0_wp,wp), cmplx(1.0_wp,0.0_wp,wp), cmplx(-2.0_wp,0.5_wp,wp), cmplx(0.5_wp,0.0_wp,wp), &
        cmplx(5.0_wp,0.0_wp,wp), cmplx(2.0_wp,0.0_wp,wp), cmplx(-1.0_wp,0.0_wp,wp), &
        cmplx(6.0_wp,0.0_wp,wp), cmplx(3.0_wp,-1.0_wp,wp), &
        cmplx(7.0_wp,0.0_wp,wp)]

    r_rf = clansp('1', 'L', N, APL, work)
    r_mfi = mfi_lansp(APL, uplo='L')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower 1-norm for mfi_lansp")

    r_rf = clansp('O', 'L', N, APL, work)
    r_mfi = mfi_lansp(APL, uplo='L', norm='O')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower one-norm alias for mfi_lansp")

    r_rf = clansp('E', 'L', N, APL, work)
    r_mfi = mfi_lansp(APL, uplo='L', norm='E')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower E-norm alias for mfi_lansp")

    call mfi_force_cpu()
end subroutine
subroutine test_zlansp_gpu
    use f77_lapack, only: zlansp
    use mfi_blas
    use mfi_lapack, only: mfi_lansp

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    real(REAL64) :: r_rf, r_mfi, tol, work(N)
    complex(REAL64) :: APU(N*(N+1)/2), APL(N*(N+1)/2)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Upper packed: col1 (1,1), col2 (1,2),(2,2), col3 (1,3),(2,3),(3,3), col4 (1,4),(2,4),(3,4),(4,4)
    APU = [complex(REAL64) :: &
        cmplx(4.0_wp,0.0_wp,wp), &
        cmplx(1.0_wp,0.0_wp,wp), cmplx(5.0_wp,0.0_wp,wp), &
        cmplx(-2.0_wp,0.5_wp,wp), cmplx(2.0_wp,0.0_wp,wp), cmplx(6.0_wp,0.0_wp,wp), &
        cmplx(0.5_wp,0.0_wp,wp), cmplx(-1.0_wp,0.0_wp,wp), cmplx(3.0_wp,-1.0_wp,wp), cmplx(7.0_wp,0.0_wp,wp)]

    r_rf = zlansp('1', 'U', N, APU, work)
    r_mfi = mfi_lansp(APU)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_lansp")

    r_rf = zlansp('I', 'U', N, APU, work)
    r_mfi = mfi_lansp(APU, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different infinity-norm for mfi_lansp")

    r_rf = zlansp('F', 'U', N, APU, work)
    r_mfi = mfi_lansp(APU, norm='F')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different Frobenius-norm for mfi_lansp")

    r_rf = zlansp('M', 'U', N, APU, work)
    r_mfi = mfi_lansp(APU, norm='M')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different max-norm for mfi_lansp")

    ! Lower packed: col1 (1,1),(2,1),(3,1),(4,1), col2 (2,2),(3,2),(4,2), col3 (3,3),(4,3), col4 (4,4)
    APL = [complex(REAL64) :: &
        cmplx(4.0_wp,0.0_wp,wp), cmplx(1.0_wp,0.0_wp,wp), cmplx(-2.0_wp,0.5_wp,wp), cmplx(0.5_wp,0.0_wp,wp), &
        cmplx(5.0_wp,0.0_wp,wp), cmplx(2.0_wp,0.0_wp,wp), cmplx(-1.0_wp,0.0_wp,wp), &
        cmplx(6.0_wp,0.0_wp,wp), cmplx(3.0_wp,-1.0_wp,wp), &
        cmplx(7.0_wp,0.0_wp,wp)]

    r_rf = zlansp('1', 'L', N, APL, work)
    r_mfi = mfi_lansp(APL, uplo='L')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower 1-norm for mfi_lansp")

    r_rf = zlansp('O', 'L', N, APL, work)
    r_mfi = mfi_lansp(APL, uplo='L', norm='O')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower one-norm alias for mfi_lansp")

    r_rf = zlansp('E', 'L', N, APL, work)
    r_mfi = mfi_lansp(APL, uplo='L', norm='E')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower E-norm alias for mfi_lansp")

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


