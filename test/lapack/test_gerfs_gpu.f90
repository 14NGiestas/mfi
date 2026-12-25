  program test_gerfs_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sgerfs, dgerfs, cgerfs, zgerfs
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
 call test_sgerfs_gpu 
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
        "testing [31ms[0m mfi_gerfs ([32mGPU[0m) against [31msgerfs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dgerfs_gpu 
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
        "testing [32md[0m mfi_gerfs ([32mGPU[0m) against [32mdgerfs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cgerfs_gpu 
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
        "testing [34mc[0m mfi_gerfs ([32mGPU[0m) against [34mcgerfs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zgerfs_gpu 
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
        "testing [33mz[0m mfi_gerfs ([32mGPU[0m) against [33mzgerfs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sgerfs_gpu
    use f77_lapack, only: sgerfs, sgetrf, sgetrs
    use mfi_blas
    use mfi_lapack, only: mfi_gerfs

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2
    real(REAL32) :: A(N,N), AF(N,N), B(N,NRHS)
    real(REAL32) :: X(N,NRHS), X_rf(N,NRHS), X_mfi(N,NRHS)
    real(REAL32) :: FERR_rf(NRHS), BERR_rf(NRHS), FERR(NRHS), BERR(NRHS)
    real(REAL32) :: work_rf(3*N)
    integer :: iwork_rf(N)
    integer :: IPIV(N)
    real(REAL32) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    do j = 1, N
        do i = 1, N
            A(i,j) = 1.0_wp / real(i + j - 1, wp)
        end do
    end do
    do i = 1, N
        A(i,i) = A(i,i) + real(N, wp)
    end do
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i + 2*j, wp)
        end do
    end do

    AF = A
    call sgetrf(N, N, AF, N, IPIV, info)
    call assert(info == 0, "getrf failed")
    X = B
    call sgetrs('N', N, NRHS, AF, N, IPIV, X, N, info)
    call assert(info == 0, "getrs failed")
    X = X + 0.01_wp * B

    X_rf = X
    call sgerfs('N', N, NRHS, A, N, AF, N, IPIV, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, iwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 sgerfs failed")

    X_mfi = X
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_gerfs(A, AF, B, X_mfi, IPIV, FERR, BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X_mfi - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_gerfs")

    ! Transposed
    X = B
    call sgetrs('T', N, NRHS, AF, N, IPIV, X, N, info)
    call assert(info == 0, "getrs (T) failed")
    X = X + 0.01_wp * B
    X_rf = X
    call sgerfs('T', N, NRHS, A, N, AF, N, IPIV, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, iwork_rf, info)
    info_rf = info
    X_mfi = X
    call mfi_gerfs(A, AF, B, X_mfi, IPIV, FERR, BERR, trans='T', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X_mfi - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_gerfs (trans)")

    ! n == 0 quick return
    X_mfi = X
    call mfi_gerfs(A(1:0,1:0), AF(1:0,1:0), B(1:0,1:0), X_mfi(1:0,1:0), IPIV(1:0), FERR(1:0), BERR(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n=0 not accepted by mfi_gerfs")

    ! Error paths
    X_mfi = X
    call mfi_gerfs(A, AF, B, X_mfi, IPIV, FERR, BERR, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_gerfs")
    X_mfi = X
    call mfi_gerfs(A, AF, B(1:N-1,:), X_mfi, IPIV, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short b not rejected by mfi_gerfs")
    X_mfi = X
    call mfi_gerfs(A, AF, B, X_mfi, IPIV(1:N-1), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_gerfs")
    X_mfi = X
    call mfi_gerfs(A, AF, B, X_mfi(1:N-1,:), IPIV, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_gerfs")
    X_mfi = X
    call mfi_gerfs(A, AF, B, X_mfi, IPIV, FERR(1:NRHS-1), BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_gerfs")

    call mfi_force_cpu()
end subroutine
subroutine test_dgerfs_gpu
    use f77_lapack, only: dgerfs, dgetrf, dgetrs
    use mfi_blas
    use mfi_lapack, only: mfi_gerfs

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2
    real(REAL64) :: A(N,N), AF(N,N), B(N,NRHS)
    real(REAL64) :: X(N,NRHS), X_rf(N,NRHS), X_mfi(N,NRHS)
    real(REAL64) :: FERR_rf(NRHS), BERR_rf(NRHS), FERR(NRHS), BERR(NRHS)
    real(REAL64) :: work_rf(3*N)
    integer :: iwork_rf(N)
    integer :: IPIV(N)
    real(REAL64) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    do j = 1, N
        do i = 1, N
            A(i,j) = 1.0_wp / real(i + j - 1, wp)
        end do
    end do
    do i = 1, N
        A(i,i) = A(i,i) + real(N, wp)
    end do
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i + 2*j, wp)
        end do
    end do

    AF = A
    call dgetrf(N, N, AF, N, IPIV, info)
    call assert(info == 0, "getrf failed")
    X = B
    call dgetrs('N', N, NRHS, AF, N, IPIV, X, N, info)
    call assert(info == 0, "getrs failed")
    X = X + 0.01_wp * B

    X_rf = X
    call dgerfs('N', N, NRHS, A, N, AF, N, IPIV, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, iwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 dgerfs failed")

    X_mfi = X
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_gerfs(A, AF, B, X_mfi, IPIV, FERR, BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X_mfi - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_gerfs")

    ! Transposed
    X = B
    call dgetrs('T', N, NRHS, AF, N, IPIV, X, N, info)
    call assert(info == 0, "getrs (T) failed")
    X = X + 0.01_wp * B
    X_rf = X
    call dgerfs('T', N, NRHS, A, N, AF, N, IPIV, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, iwork_rf, info)
    info_rf = info
    X_mfi = X
    call mfi_gerfs(A, AF, B, X_mfi, IPIV, FERR, BERR, trans='T', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X_mfi - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_gerfs (trans)")

    ! n == 0 quick return
    X_mfi = X
    call mfi_gerfs(A(1:0,1:0), AF(1:0,1:0), B(1:0,1:0), X_mfi(1:0,1:0), IPIV(1:0), FERR(1:0), BERR(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n=0 not accepted by mfi_gerfs")

    ! Error paths
    X_mfi = X
    call mfi_gerfs(A, AF, B, X_mfi, IPIV, FERR, BERR, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_gerfs")
    X_mfi = X
    call mfi_gerfs(A, AF, B(1:N-1,:), X_mfi, IPIV, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short b not rejected by mfi_gerfs")
    X_mfi = X
    call mfi_gerfs(A, AF, B, X_mfi, IPIV(1:N-1), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_gerfs")
    X_mfi = X
    call mfi_gerfs(A, AF, B, X_mfi(1:N-1,:), IPIV, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_gerfs")
    X_mfi = X
    call mfi_gerfs(A, AF, B, X_mfi, IPIV, FERR(1:NRHS-1), BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_gerfs")

    call mfi_force_cpu()
end subroutine
subroutine test_cgerfs_gpu
    use f77_lapack, only: cgerfs, cgetrf, cgetrs
    use mfi_blas
    use mfi_lapack, only: mfi_gerfs

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2
    complex(REAL32) :: A(N,N), AF(N,N), B(N,NRHS)
    complex(REAL32) :: X(N,NRHS), X_rf(N,NRHS), X_mfi(N,NRHS)
    real(REAL32) :: FERR_rf(NRHS), BERR_rf(NRHS), FERR(NRHS), BERR(NRHS)
    complex(REAL32) :: work_rf(2*N)
    real(REAL32) :: rwork_rf(N)
    integer :: IPIV(N)
    real(REAL32) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    do j = 1, N
        do i = 1, N
            A(i,j) = 1.0_wp / real(i + j - 1, wp)
        end do
    end do
    do i = 1, N
        A(i,i) = A(i,i) + real(N, wp)
    end do
    A(1,2) = A(1,2) + cmplx(0.5_wp, -0.3_wp, wp)
    A(3,1) = A(3,1) + cmplx(-0.2_wp, 0.7_wp, wp)
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i + 2*j, wp)
        end do
    end do

    AF = A
    call cgetrf(N, N, AF, N, IPIV, info)
    call assert(info == 0, "getrf failed")
    X = B
    call cgetrs('N', N, NRHS, AF, N, IPIV, X, N, info)
    call assert(info == 0, "getrs failed")
    X = X + 0.01_wp * B

    X_rf = X
    call cgerfs('N', N, NRHS, A, N, AF, N, IPIV, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 cgerfs failed")

    X_mfi = X
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_gerfs(A, AF, B, X_mfi, IPIV, FERR, BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X_mfi - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_gerfs")

    ! Transposed
    X = B
    call cgetrs('C', N, NRHS, AF, N, IPIV, X, N, info)
    call assert(info == 0, "getrs (C) failed")
    X = X + 0.01_wp * B
    X_rf = X
    call cgerfs('C', N, NRHS, A, N, AF, N, IPIV, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, rwork_rf, info)
    info_rf = info
    X_mfi = X
    call mfi_gerfs(A, AF, B, X_mfi, IPIV, FERR, BERR, trans='C', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X_mfi - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_gerfs (trans)")

    ! n == 0 quick return
    X_mfi = X
    call mfi_gerfs(A(1:0,1:0), AF(1:0,1:0), B(1:0,1:0), X_mfi(1:0,1:0), IPIV(1:0), FERR(1:0), BERR(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n=0 not accepted by mfi_gerfs")

    ! Error paths
    X_mfi = X
    call mfi_gerfs(A, AF, B, X_mfi, IPIV, FERR, BERR, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_gerfs")
    X_mfi = X
    call mfi_gerfs(A, AF, B(1:N-1,:), X_mfi, IPIV, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short b not rejected by mfi_gerfs")
    X_mfi = X
    call mfi_gerfs(A, AF, B, X_mfi, IPIV(1:N-1), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_gerfs")
    X_mfi = X
    call mfi_gerfs(A, AF, B, X_mfi(1:N-1,:), IPIV, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_gerfs")
    X_mfi = X
    call mfi_gerfs(A, AF, B, X_mfi, IPIV, FERR(1:NRHS-1), BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_gerfs")

    call mfi_force_cpu()
end subroutine
subroutine test_zgerfs_gpu
    use f77_lapack, only: zgerfs, zgetrf, zgetrs
    use mfi_blas
    use mfi_lapack, only: mfi_gerfs

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2
    complex(REAL64) :: A(N,N), AF(N,N), B(N,NRHS)
    complex(REAL64) :: X(N,NRHS), X_rf(N,NRHS), X_mfi(N,NRHS)
    real(REAL64) :: FERR_rf(NRHS), BERR_rf(NRHS), FERR(NRHS), BERR(NRHS)
    complex(REAL64) :: work_rf(2*N)
    real(REAL64) :: rwork_rf(N)
    integer :: IPIV(N)
    real(REAL64) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    do j = 1, N
        do i = 1, N
            A(i,j) = 1.0_wp / real(i + j - 1, wp)
        end do
    end do
    do i = 1, N
        A(i,i) = A(i,i) + real(N, wp)
    end do
    A(1,2) = A(1,2) + cmplx(0.5_wp, -0.3_wp, wp)
    A(3,1) = A(3,1) + cmplx(-0.2_wp, 0.7_wp, wp)
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i + 2*j, wp)
        end do
    end do

    AF = A
    call zgetrf(N, N, AF, N, IPIV, info)
    call assert(info == 0, "getrf failed")
    X = B
    call zgetrs('N', N, NRHS, AF, N, IPIV, X, N, info)
    call assert(info == 0, "getrs failed")
    X = X + 0.01_wp * B

    X_rf = X
    call zgerfs('N', N, NRHS, A, N, AF, N, IPIV, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 zgerfs failed")

    X_mfi = X
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_gerfs(A, AF, B, X_mfi, IPIV, FERR, BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X_mfi - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_gerfs")

    ! Transposed
    X = B
    call zgetrs('C', N, NRHS, AF, N, IPIV, X, N, info)
    call assert(info == 0, "getrs (C) failed")
    X = X + 0.01_wp * B
    X_rf = X
    call zgerfs('C', N, NRHS, A, N, AF, N, IPIV, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, rwork_rf, info)
    info_rf = info
    X_mfi = X
    call mfi_gerfs(A, AF, B, X_mfi, IPIV, FERR, BERR, trans='C', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X_mfi - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_gerfs (trans)")

    ! n == 0 quick return
    X_mfi = X
    call mfi_gerfs(A(1:0,1:0), AF(1:0,1:0), B(1:0,1:0), X_mfi(1:0,1:0), IPIV(1:0), FERR(1:0), BERR(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n=0 not accepted by mfi_gerfs")

    ! Error paths
    X_mfi = X
    call mfi_gerfs(A, AF, B, X_mfi, IPIV, FERR, BERR, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_gerfs")
    X_mfi = X
    call mfi_gerfs(A, AF, B(1:N-1,:), X_mfi, IPIV, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short b not rejected by mfi_gerfs")
    X_mfi = X
    call mfi_gerfs(A, AF, B, X_mfi, IPIV(1:N-1), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_gerfs")
    X_mfi = X
    call mfi_gerfs(A, AF, B, X_mfi(1:N-1,:), IPIV, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_gerfs")
    X_mfi = X
    call mfi_gerfs(A, AF, B, X_mfi, IPIV, FERR(1:NRHS-1), BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_gerfs")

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


