  program test_lansf_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: slansf, dlansf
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
 call test_slansf_gpu 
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
        "testing [31ms[0m mfi_lansf ([32mGPU[0m) against [31mslansf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dlansf_gpu 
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
        "testing [32md[0m mfi_lansf ([32mGPU[0m) against [32mdlansf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_slansf_gpu
    use f77_lapack, only: slansf
    use mfi_blas
    use mfi_lapack, only: mfi_lansf

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NT = N*(N+1)/2
    real(REAL32) :: r_rf, r_mfi, tol, work(N)
    real(REAL32) :: A(NT)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = [real(REAL32) :: &
        4.0_wp, 1.0_wp, -2.0_wp, 0.5_wp, &
        5.0_wp, 2.0_wp, -1.0_wp, &
        6.0_wp, 3.0_wp, &
        7.0_wp]

    r_rf = slansf('1', 'N', 'U', N, A, work)
    r_mfi = mfi_lansf(A)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_lansf")

    r_rf = slansf('I', 'N', 'U', N, A, work)
    r_mfi = mfi_lansf(A, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different infinity-norm for mfi_lansf")

    r_rf = slansf('F', 'N', 'U', N, A, work)
    r_mfi = mfi_lansf(A, norm='F')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different Frobenius-norm for mfi_lansf")

    r_rf = slansf('M', 'N', 'L', N, A, work)
    r_mfi = mfi_lansf(A, uplo='L', norm='M')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower max-norm for mfi_lansf")

    r_rf = slansf('1', 'T', 'U', N, A, work)
    r_mfi = mfi_lansf(A, transr='T')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different transr=T 1-norm for mfi_lansf")

    r_rf = slansf('O', 'N', 'L', N, A, work)
    r_mfi = mfi_lansf(A, uplo='L', norm='O')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different one-norm alias for mfi_lansf")

    r_rf = slansf('E', 'N', 'U', N, A, work)
    r_mfi = mfi_lansf(A, norm='E')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different E-norm alias for mfi_lansf")

    call mfi_force_cpu()
end subroutine
subroutine test_dlansf_gpu
    use f77_lapack, only: dlansf
    use mfi_blas
    use mfi_lapack, only: mfi_lansf

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NT = N*(N+1)/2
    real(REAL64) :: r_rf, r_mfi, tol, work(N)
    real(REAL64) :: A(NT)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = [real(REAL64) :: &
        4.0_wp, 1.0_wp, -2.0_wp, 0.5_wp, &
        5.0_wp, 2.0_wp, -1.0_wp, &
        6.0_wp, 3.0_wp, &
        7.0_wp]

    r_rf = dlansf('1', 'N', 'U', N, A, work)
    r_mfi = mfi_lansf(A)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_lansf")

    r_rf = dlansf('I', 'N', 'U', N, A, work)
    r_mfi = mfi_lansf(A, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different infinity-norm for mfi_lansf")

    r_rf = dlansf('F', 'N', 'U', N, A, work)
    r_mfi = mfi_lansf(A, norm='F')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different Frobenius-norm for mfi_lansf")

    r_rf = dlansf('M', 'N', 'L', N, A, work)
    r_mfi = mfi_lansf(A, uplo='L', norm='M')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower max-norm for mfi_lansf")

    r_rf = dlansf('1', 'T', 'U', N, A, work)
    r_mfi = mfi_lansf(A, transr='T')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different transr=T 1-norm for mfi_lansf")

    r_rf = dlansf('O', 'N', 'L', N, A, work)
    r_mfi = mfi_lansf(A, uplo='L', norm='O')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different one-norm alias for mfi_lansf")

    r_rf = dlansf('E', 'N', 'U', N, A, work)
    r_mfi = mfi_lansf(A, norm='E')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different E-norm alias for mfi_lansf")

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


