  program test_lanhf_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: clanhf, zlanhf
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
 call test_clanhf_gpu 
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
        "testing [34mc[0m mfi_lanhf ([32mGPU[0m) against [34mclanhf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zlanhf_gpu 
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
        "testing [33mz[0m mfi_lanhf ([32mGPU[0m) against [33mzlanhf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_clanhf_gpu
    use f77_lapack, only: clanhf
    use mfi_blas
    use mfi_lapack, only: mfi_lanhf

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NT = N*(N+1)/2
    real(REAL32) :: r_rf, r_mfi, tol, work(N)
    complex(REAL32) :: A(NT)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = [complex(REAL32) :: &
        cmplx(4.0_wp,0.0_wp,wp), cmplx(1.0_wp,0.5_wp,wp), cmplx(-2.0_wp,-1.0_wp,wp), cmplx(0.5_wp,0.2_wp,wp), &
        cmplx(5.0_wp,0.0_wp,wp), cmplx(2.0_wp,0.3_wp,wp), cmplx(-1.0_wp,0.1_wp,wp), &
        cmplx(6.0_wp,0.0_wp,wp), cmplx(3.0_wp,-0.4_wp,wp), &
        cmplx(7.0_wp,0.0_wp,wp)]

    r_rf = clanhf('1', 'N', 'U', N, A, work)
    r_mfi = mfi_lanhf(A)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_lanhf")

    r_rf = clanhf('I', 'N', 'U', N, A, work)
    r_mfi = mfi_lanhf(A, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different infinity-norm for mfi_lanhf")

    r_rf = clanhf('F', 'N', 'U', N, A, work)
    r_mfi = mfi_lanhf(A, norm='F')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different Frobenius-norm for mfi_lanhf")

    r_rf = clanhf('M', 'N', 'L', N, A, work)
    r_mfi = mfi_lanhf(A, uplo='L', norm='M')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower max-norm for mfi_lanhf")

    r_rf = clanhf('1', 'C', 'U', N, A, work)
    r_mfi = mfi_lanhf(A, transr='C')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different transr=C 1-norm for mfi_lanhf")

    r_rf = clanhf('O', 'N', 'L', N, A, work)
    r_mfi = mfi_lanhf(A, uplo='L', norm='O')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different one-norm alias for mfi_lanhf")

    r_rf = clanhf('E', 'N', 'U', N, A, work)
    r_mfi = mfi_lanhf(A, norm='E')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different E-norm alias for mfi_lanhf")

    call mfi_force_cpu()
end subroutine
subroutine test_zlanhf_gpu
    use f77_lapack, only: zlanhf
    use mfi_blas
    use mfi_lapack, only: mfi_lanhf

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NT = N*(N+1)/2
    real(REAL64) :: r_rf, r_mfi, tol, work(N)
    complex(REAL64) :: A(NT)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = [complex(REAL64) :: &
        cmplx(4.0_wp,0.0_wp,wp), cmplx(1.0_wp,0.5_wp,wp), cmplx(-2.0_wp,-1.0_wp,wp), cmplx(0.5_wp,0.2_wp,wp), &
        cmplx(5.0_wp,0.0_wp,wp), cmplx(2.0_wp,0.3_wp,wp), cmplx(-1.0_wp,0.1_wp,wp), &
        cmplx(6.0_wp,0.0_wp,wp), cmplx(3.0_wp,-0.4_wp,wp), &
        cmplx(7.0_wp,0.0_wp,wp)]

    r_rf = zlanhf('1', 'N', 'U', N, A, work)
    r_mfi = mfi_lanhf(A)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_lanhf")

    r_rf = zlanhf('I', 'N', 'U', N, A, work)
    r_mfi = mfi_lanhf(A, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different infinity-norm for mfi_lanhf")

    r_rf = zlanhf('F', 'N', 'U', N, A, work)
    r_mfi = mfi_lanhf(A, norm='F')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different Frobenius-norm for mfi_lanhf")

    r_rf = zlanhf('M', 'N', 'L', N, A, work)
    r_mfi = mfi_lanhf(A, uplo='L', norm='M')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower max-norm for mfi_lanhf")

    r_rf = zlanhf('1', 'C', 'U', N, A, work)
    r_mfi = mfi_lanhf(A, transr='C')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different transr=C 1-norm for mfi_lanhf")

    r_rf = zlanhf('O', 'N', 'L', N, A, work)
    r_mfi = mfi_lanhf(A, uplo='L', norm='O')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different one-norm alias for mfi_lanhf")

    r_rf = zlanhf('E', 'N', 'U', N, A, work)
    r_mfi = mfi_lanhf(A, norm='E')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different E-norm alias for mfi_lanhf")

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


