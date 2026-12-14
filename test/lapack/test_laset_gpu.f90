  program test_laset_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: slaset, dlaset, claset, zlaset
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
 call test_slaset_gpu 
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
        "testing [31ms[0m mfi_laset ([32mGPU[0m) against [31mslaset[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dlaset_gpu 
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
        "testing [32md[0m mfi_laset ([32mGPU[0m) against [32mdlaset[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_claset_gpu 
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
        "testing [34mc[0m mfi_laset ([32mGPU[0m) against [34mclaset[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zlaset_gpu 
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
        "testing [33mz[0m mfi_laset ([32mGPU[0m) against [33mzlaset[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_slaset_gpu
    use f77_lapack, only: slaset
    use mfi_blas
    use mfi_lapack, only: mfi_laset, mfi_slaset

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 3, N = 4
    real(REAL32) :: A_rf(M,N), A_mfi(M,N)
    integer :: info, k
    character :: uplo

    call mfi_force_gpu()

    do k = 1, 3
        uplo = 'AUL'(k:k)
        A_rf = -9.0_wp
        call slaset(uplo, M, N, 2.0_wp, 5.0_wp, A_rf, M)
        A_mfi = -9.0_wp
        call mfi_laset(A_mfi, uplo=uplo, alpha=2.0_wp, beta=5.0_wp)
        call assert(all(A_mfi == A_rf), "laset differs for mfi_laset (uplo="//uplo//")")
    end do

    ! Default alpha/beta (beta=1 on the diagonal, alpha=0 elsewhere)
    A_rf = -9.0_wp
    call slaset('A', M, N, 0.0_wp, 1.0_wp, A_rf, M)
    A_mfi = -9.0_wp
    call mfi_slaset(A_mfi, info=info)
    call assert(info == 0 .and. all(A_mfi == A_rf), "laset defaults differ for mfi_slaset")

    ! Invalid uplo is reported
    A_mfi = -9.0_wp
    call mfi_slaset(A_mfi, uplo='X', info=info)
    call assert(info == -1001 .and. all(A_mfi == -9.0_wp), "invalid uplo not reported by mfi_slaset")

    call mfi_force_cpu()
end subroutine
subroutine test_dlaset_gpu
    use f77_lapack, only: dlaset
    use mfi_blas
    use mfi_lapack, only: mfi_laset, mfi_dlaset

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 3, N = 4
    real(REAL64) :: A_rf(M,N), A_mfi(M,N)
    integer :: info, k
    character :: uplo

    call mfi_force_gpu()

    do k = 1, 3
        uplo = 'AUL'(k:k)
        A_rf = -9.0_wp
        call dlaset(uplo, M, N, 2.0_wp, 5.0_wp, A_rf, M)
        A_mfi = -9.0_wp
        call mfi_laset(A_mfi, uplo=uplo, alpha=2.0_wp, beta=5.0_wp)
        call assert(all(A_mfi == A_rf), "laset differs for mfi_laset (uplo="//uplo//")")
    end do

    ! Default alpha/beta (beta=1 on the diagonal, alpha=0 elsewhere)
    A_rf = -9.0_wp
    call dlaset('A', M, N, 0.0_wp, 1.0_wp, A_rf, M)
    A_mfi = -9.0_wp
    call mfi_dlaset(A_mfi, info=info)
    call assert(info == 0 .and. all(A_mfi == A_rf), "laset defaults differ for mfi_dlaset")

    ! Invalid uplo is reported
    A_mfi = -9.0_wp
    call mfi_dlaset(A_mfi, uplo='X', info=info)
    call assert(info == -1001 .and. all(A_mfi == -9.0_wp), "invalid uplo not reported by mfi_dlaset")

    call mfi_force_cpu()
end subroutine
subroutine test_claset_gpu
    use f77_lapack, only: claset
    use mfi_blas
    use mfi_lapack, only: mfi_laset, mfi_claset

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 3, N = 4
    complex(REAL32) :: A_rf(M,N), A_mfi(M,N)
    integer :: info, k
    character :: uplo

    call mfi_force_gpu()

    do k = 1, 3
        uplo = 'AUL'(k:k)
        A_rf = -9.0_wp
        call claset(uplo, M, N, cmplx(2.0_wp, 0.0_wp, wp), cmplx(5.0_wp, 0.0_wp, wp), A_rf, M)
        A_mfi = -9.0_wp
        call mfi_laset(A_mfi, uplo=uplo, alpha=cmplx(2.0_wp, 0.0_wp, wp), beta=cmplx(5.0_wp, 0.0_wp, wp))
        call assert(all(A_mfi == A_rf), "laset differs for mfi_laset (uplo="//uplo//")")
    end do

    ! Default alpha/beta (beta=1 on the diagonal, alpha=0 elsewhere)
    A_rf = -9.0_wp
    call claset('A', M, N, cmplx(0.0_wp, 0.0_wp, wp), cmplx(1.0_wp, 0.0_wp, wp), A_rf, M)
    A_mfi = -9.0_wp
    call mfi_claset(A_mfi, info=info)
    call assert(info == 0 .and. all(A_mfi == A_rf), "laset defaults differ for mfi_claset")

    ! Invalid uplo is reported
    A_mfi = -9.0_wp
    call mfi_claset(A_mfi, uplo='X', info=info)
    call assert(info == -1001 .and. all(A_mfi == -9.0_wp), "invalid uplo not reported by mfi_claset")

    call mfi_force_cpu()
end subroutine
subroutine test_zlaset_gpu
    use f77_lapack, only: zlaset
    use mfi_blas
    use mfi_lapack, only: mfi_laset, mfi_zlaset

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 3, N = 4
    complex(REAL64) :: A_rf(M,N), A_mfi(M,N)
    integer :: info, k
    character :: uplo

    call mfi_force_gpu()

    do k = 1, 3
        uplo = 'AUL'(k:k)
        A_rf = -9.0_wp
        call zlaset(uplo, M, N, cmplx(2.0_wp, 0.0_wp, wp), cmplx(5.0_wp, 0.0_wp, wp), A_rf, M)
        A_mfi = -9.0_wp
        call mfi_laset(A_mfi, uplo=uplo, alpha=cmplx(2.0_wp, 0.0_wp, wp), beta=cmplx(5.0_wp, 0.0_wp, wp))
        call assert(all(A_mfi == A_rf), "laset differs for mfi_laset (uplo="//uplo//")")
    end do

    ! Default alpha/beta (beta=1 on the diagonal, alpha=0 elsewhere)
    A_rf = -9.0_wp
    call zlaset('A', M, N, cmplx(0.0_wp, 0.0_wp, wp), cmplx(1.0_wp, 0.0_wp, wp), A_rf, M)
    A_mfi = -9.0_wp
    call mfi_zlaset(A_mfi, info=info)
    call assert(info == 0 .and. all(A_mfi == A_rf), "laset defaults differ for mfi_zlaset")

    ! Invalid uplo is reported
    A_mfi = -9.0_wp
    call mfi_zlaset(A_mfi, uplo='X', info=info)
    call assert(info == -1001 .and. all(A_mfi == -9.0_wp), "invalid uplo not reported by mfi_zlaset")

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


