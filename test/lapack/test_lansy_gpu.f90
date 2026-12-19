  program test_lansy_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: slansy, dlansy, clansy, zlansy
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
 call test_slansy_gpu 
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
        "testing [31ms[0m mfi_lansy ([32mGPU[0m) against [31mslansy[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dlansy_gpu 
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
        "testing [32md[0m mfi_lansy ([32mGPU[0m) against [32mdlansy[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_clansy_gpu 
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
        "testing [34mc[0m mfi_lansy ([32mGPU[0m) against [34mclansy[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zlansy_gpu 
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
        "testing [33mz[0m mfi_lansy ([32mGPU[0m) against [33mzlansy[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_slansy_gpu
    use f77_lapack, only: slansy
    use mfi_blas
    use mfi_lapack, only: mfi_lansy

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    real(REAL32) :: A(N,N)
    real(REAL32) :: work(N), r_rf, r_mfi, tol
    integer :: i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    do j = 1, N
        do i = 1, N
            A(i,j) = real(i + 2*j, wp)
        end do
    end do
    do i = 1, N
        A(i,i) = real(10 + i, wp)
    end do

    r_rf = slansy('1', 'U', N, A, N, work)
    r_mfi = mfi_lansy(A)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_lansy")

    r_rf = slansy('I', 'U', N, A, N, work)
    r_mfi = mfi_lansy(A, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different infinity-norm for mfi_lansy")

    r_rf = slansy('F', 'U', N, A, N, work)
    r_mfi = mfi_lansy(A, norm='F')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different Frobenius-norm for mfi_lansy")

    r_rf = slansy('M', 'U', N, A, N, work)
    r_mfi = mfi_lansy(A, norm='M')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different max-norm for mfi_lansy")

    r_rf = slansy('1', 'L', N, A, N, work)
    r_mfi = mfi_lansy(A, uplo='L')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_lansy (uplo = 'L')")

    call mfi_force_cpu()
end subroutine
subroutine test_dlansy_gpu
    use f77_lapack, only: dlansy
    use mfi_blas
    use mfi_lapack, only: mfi_lansy

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    real(REAL64) :: A(N,N)
    real(REAL64) :: work(N), r_rf, r_mfi, tol
    integer :: i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    do j = 1, N
        do i = 1, N
            A(i,j) = real(i + 2*j, wp)
        end do
    end do
    do i = 1, N
        A(i,i) = real(10 + i, wp)
    end do

    r_rf = dlansy('1', 'U', N, A, N, work)
    r_mfi = mfi_lansy(A)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_lansy")

    r_rf = dlansy('I', 'U', N, A, N, work)
    r_mfi = mfi_lansy(A, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different infinity-norm for mfi_lansy")

    r_rf = dlansy('F', 'U', N, A, N, work)
    r_mfi = mfi_lansy(A, norm='F')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different Frobenius-norm for mfi_lansy")

    r_rf = dlansy('M', 'U', N, A, N, work)
    r_mfi = mfi_lansy(A, norm='M')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different max-norm for mfi_lansy")

    r_rf = dlansy('1', 'L', N, A, N, work)
    r_mfi = mfi_lansy(A, uplo='L')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_lansy (uplo = 'L')")

    call mfi_force_cpu()
end subroutine
subroutine test_clansy_gpu
    use f77_lapack, only: clansy
    use mfi_blas
    use mfi_lapack, only: mfi_lansy

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    complex(REAL32) :: A(N,N)
    real(REAL32) :: work(N), r_rf, r_mfi, tol
    integer :: i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    do j = 1, N
        do i = 1, N
            A(i,j) = real(i + 2*j, wp)
        end do
    end do
    A(1,2) = cmplx(1.0_wp, 0.5_wp, wp)
    A(2,1) = conjg(A(1,2))
    A(2,3) = cmplx(-0.5_wp, 1.0_wp, wp)
    A(3,2) = conjg(A(2,3))
    do i = 1, N
        A(i,i) = real(10 + i, wp)
    end do

    r_rf = clansy('1', 'U', N, A, N, work)
    r_mfi = mfi_lansy(A)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_lansy")

    r_rf = clansy('I', 'U', N, A, N, work)
    r_mfi = mfi_lansy(A, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different infinity-norm for mfi_lansy")

    r_rf = clansy('F', 'U', N, A, N, work)
    r_mfi = mfi_lansy(A, norm='F')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different Frobenius-norm for mfi_lansy")

    r_rf = clansy('M', 'U', N, A, N, work)
    r_mfi = mfi_lansy(A, norm='M')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different max-norm for mfi_lansy")

    r_rf = clansy('1', 'L', N, A, N, work)
    r_mfi = mfi_lansy(A, uplo='L')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_lansy (uplo = 'L')")

    call mfi_force_cpu()
end subroutine
subroutine test_zlansy_gpu
    use f77_lapack, only: zlansy
    use mfi_blas
    use mfi_lapack, only: mfi_lansy

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    complex(REAL64) :: A(N,N)
    real(REAL64) :: work(N), r_rf, r_mfi, tol
    integer :: i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    do j = 1, N
        do i = 1, N
            A(i,j) = real(i + 2*j, wp)
        end do
    end do
    A(1,2) = cmplx(1.0_wp, 0.5_wp, wp)
    A(2,1) = conjg(A(1,2))
    A(2,3) = cmplx(-0.5_wp, 1.0_wp, wp)
    A(3,2) = conjg(A(2,3))
    do i = 1, N
        A(i,i) = real(10 + i, wp)
    end do

    r_rf = zlansy('1', 'U', N, A, N, work)
    r_mfi = mfi_lansy(A)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_lansy")

    r_rf = zlansy('I', 'U', N, A, N, work)
    r_mfi = mfi_lansy(A, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different infinity-norm for mfi_lansy")

    r_rf = zlansy('F', 'U', N, A, N, work)
    r_mfi = mfi_lansy(A, norm='F')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different Frobenius-norm for mfi_lansy")

    r_rf = zlansy('M', 'U', N, A, N, work)
    r_mfi = mfi_lansy(A, norm='M')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different max-norm for mfi_lansy")

    r_rf = zlansy('1', 'L', N, A, N, work)
    r_mfi = mfi_lansy(A, uplo='L')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_lansy (uplo = 'L')")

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


