  program test_ptrfs_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sptrfs, dptrfs, cptrfs, zptrfs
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
 call test_sptrfs_gpu 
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
        "testing [31ms[0m mfi_ptrfs ([32mGPU[0m) against [31msptrfs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dptrfs_gpu 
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
        "testing [32md[0m mfi_ptrfs ([32mGPU[0m) against [32mdptrfs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cptrfs_gpu 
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
        "testing [34mc[0m mfi_ptrfs ([32mGPU[0m) against [34mcptrfs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zptrfs_gpu 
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
        "testing [33mz[0m mfi_ptrfs ([32mGPU[0m) against [33mzptrfs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sptrfs_gpu
    use f77_lapack, only: sptrfs, spttrf, spttrs
    use mfi_blas
    use mfi_lapack, only: mfi_ptrfs

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 5, NRHS = 2
    real(REAL32) :: D(N), DF(N), D0(N)
    real(REAL32) :: E(N-1), EF(N-1), E0(N-1)
    real(REAL32) :: B(N,NRHS), X(N,NRHS), X_rf(N,NRHS), B0(N,NRHS)
    real(REAL32) :: FERR_rf(NRHS), BERR_rf(NRHS), FERR(NRHS), BERR(NRHS)
    real(REAL32) :: work_rf(2*N)
    real(REAL32) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Positive definite tridiagonal matrix
    do i = 1, N
        D(i) = 4.0_wp
    end do
    do i = 1, N-1
        E(i) = 1.0_wp
    end do
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i + j, wp) - 1.0_wp
        end do
    end do
    D0 = D
    E0 = E

    ! Factor and initial solution (f77, covered elsewhere)
    call spttrf(N, D, E, info)
    call assert(info == 0, "pttrf failed")
    X = B
    call spttrs(N, NRHS, D, E, X, N, info)
    call assert(info == 0, "pttrs failed")
    X = X + 0.01_wp * B

    B0 = B
    ! Reference
    X_rf = X
    call sptrfs(N, NRHS, D0, E0, D, E, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 sptrfs failed")

    ! mfi
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_ptrfs(D0, E0, D, E, B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(B == B0) .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_ptrfs")

    ! n = 0
    call mfi_ptrfs(D0(1:0), E0(1:0), D(1:0), E(1:0), B(1:0,1:0), X(1:0,1:0), FERR(1:0), &
        BERR(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_ptrfs")

    ! Error paths
    call mfi_ptrfs(D0, E0, D, EF(1:N-2), B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ef not rejected by mfi_ptrfs")
    call mfi_ptrfs(D0, E0(1:N-2), D, E, B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short e not rejected by mfi_ptrfs")
    call mfi_ptrfs(D0, E0, D, E, B, X(1:N-1,:), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_ptrfs")
    call mfi_ptrfs(D0, E0, D, E, B, X, FERR(1:1), BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_ptrfs")
    call mfi_ptrfs(D0, E0, D(1:N-1), E, B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short df not rejected by mfi_ptrfs")
    call mfi_ptrfs(D0, E0, D, E, B(1:N-1,:), X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short b not rejected by mfi_ptrfs")
    call mfi_ptrfs(D0, E0, D, E, B, X(:,1:1), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short x (cols) not rejected by mfi_ptrfs")
    call mfi_ptrfs(D0, E0, D, E, B, X, FERR, BERR(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short berr not rejected by mfi_ptrfs")

    call mfi_force_cpu()
end subroutine
subroutine test_dptrfs_gpu
    use f77_lapack, only: dptrfs, dpttrf, dpttrs
    use mfi_blas
    use mfi_lapack, only: mfi_ptrfs

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 5, NRHS = 2
    real(REAL64) :: D(N), DF(N), D0(N)
    real(REAL64) :: E(N-1), EF(N-1), E0(N-1)
    real(REAL64) :: B(N,NRHS), X(N,NRHS), X_rf(N,NRHS), B0(N,NRHS)
    real(REAL64) :: FERR_rf(NRHS), BERR_rf(NRHS), FERR(NRHS), BERR(NRHS)
    real(REAL64) :: work_rf(2*N)
    real(REAL64) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Positive definite tridiagonal matrix
    do i = 1, N
        D(i) = 4.0_wp
    end do
    do i = 1, N-1
        E(i) = 1.0_wp
    end do
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i + j, wp) - 1.0_wp
        end do
    end do
    D0 = D
    E0 = E

    ! Factor and initial solution (f77, covered elsewhere)
    call dpttrf(N, D, E, info)
    call assert(info == 0, "pttrf failed")
    X = B
    call dpttrs(N, NRHS, D, E, X, N, info)
    call assert(info == 0, "pttrs failed")
    X = X + 0.01_wp * B

    B0 = B
    ! Reference
    X_rf = X
    call dptrfs(N, NRHS, D0, E0, D, E, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 dptrfs failed")

    ! mfi
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_ptrfs(D0, E0, D, E, B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(B == B0) .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_ptrfs")

    ! n = 0
    call mfi_ptrfs(D0(1:0), E0(1:0), D(1:0), E(1:0), B(1:0,1:0), X(1:0,1:0), FERR(1:0), &
        BERR(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_ptrfs")

    ! Error paths
    call mfi_ptrfs(D0, E0, D, EF(1:N-2), B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ef not rejected by mfi_ptrfs")
    call mfi_ptrfs(D0, E0(1:N-2), D, E, B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short e not rejected by mfi_ptrfs")
    call mfi_ptrfs(D0, E0, D, E, B, X(1:N-1,:), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_ptrfs")
    call mfi_ptrfs(D0, E0, D, E, B, X, FERR(1:1), BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_ptrfs")
    call mfi_ptrfs(D0, E0, D(1:N-1), E, B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short df not rejected by mfi_ptrfs")
    call mfi_ptrfs(D0, E0, D, E, B(1:N-1,:), X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short b not rejected by mfi_ptrfs")
    call mfi_ptrfs(D0, E0, D, E, B, X(:,1:1), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short x (cols) not rejected by mfi_ptrfs")
    call mfi_ptrfs(D0, E0, D, E, B, X, FERR, BERR(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short berr not rejected by mfi_ptrfs")

    call mfi_force_cpu()
end subroutine
subroutine test_cptrfs_gpu
    use f77_lapack, only: cptrfs, cpttrf, cpttrs
    use mfi_blas
    use mfi_lapack, only: mfi_ptrfs

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 5, NRHS = 2
    real(REAL32) :: D(N), DF(N), D0(N)
    complex(REAL32) :: E(N-1), EF(N-1), E0(N-1)
    complex(REAL32) :: B(N,NRHS), X(N,NRHS), X_rf(N,NRHS), B0(N,NRHS)
    real(REAL32) :: FERR_rf(NRHS), BERR_rf(NRHS), FERR(NRHS), BERR(NRHS)
    complex(REAL32) :: work_rf(2*N)
    real(REAL32) :: rwork_rf(N)
    real(REAL32) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Positive definite tridiagonal matrix
    do i = 1, N
        D(i) = 4.0_wp
    end do
    do i = 1, N-1
        E(i) = 1.0_wp
    end do
    do i = 1, N-1
        E(i) = cmplx(1.0_wp, 0.5_wp, wp)
    end do
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i + j, wp) - 1.0_wp
        end do
    end do
    D0 = D
    E0 = E

    ! Factor and initial solution (f77, covered elsewhere)
    call cpttrf(N, D, E, info)
    call assert(info == 0, "pttrf failed")
    X = B
    call cpttrs('U', N, NRHS, D, E, X, N, info)
    call assert(info == 0, "pttrs failed")
    X = X + 0.01_wp * B

    B0 = B
    ! Reference
    X_rf = X
    call cptrfs('U', N, NRHS, D0, E0, D, E, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, &
                 rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 cptrfs failed")

    ! mfi
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_ptrfs(D0, E0, D, E, B, X, FERR, BERR, uplo='U', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(B == B0) .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_ptrfs")

    ! n = 0
    call mfi_ptrfs(D0(1:0), E0(1:0), D(1:0), E(1:0), B(1:0,1:0), X(1:0,1:0), FERR(1:0), &
        BERR(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_ptrfs")

    ! Error paths
    call mfi_ptrfs(D0, E0, D, EF(1:N-2), B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ef not rejected by mfi_ptrfs")
    call mfi_ptrfs(D0, E0(1:N-2), D, E, B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short e not rejected by mfi_ptrfs")
    call mfi_ptrfs(D0, E0, D, E, B, X(1:N-1,:), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_ptrfs")
    call mfi_ptrfs(D0, E0, D, E, B, X, FERR(1:1), BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_ptrfs")
    call mfi_ptrfs(D0, E0, D(1:N-1), E, B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short df not rejected by mfi_ptrfs")
    call mfi_ptrfs(D0, E0, D, E, B(1:N-1,:), X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short b not rejected by mfi_ptrfs")
    call mfi_ptrfs(D0, E0, D, E, B, X(:,1:1), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short x (cols) not rejected by mfi_ptrfs")
    call mfi_ptrfs(D0, E0, D, E, B, X, FERR, BERR(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short berr not rejected by mfi_ptrfs")
    call mfi_ptrfs(D0, E0, D, E, B, X, FERR, BERR, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_ptrfs")

    call mfi_force_cpu()
end subroutine
subroutine test_zptrfs_gpu
    use f77_lapack, only: zptrfs, zpttrf, zpttrs
    use mfi_blas
    use mfi_lapack, only: mfi_ptrfs

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 5, NRHS = 2
    real(REAL64) :: D(N), DF(N), D0(N)
    complex(REAL64) :: E(N-1), EF(N-1), E0(N-1)
    complex(REAL64) :: B(N,NRHS), X(N,NRHS), X_rf(N,NRHS), B0(N,NRHS)
    real(REAL64) :: FERR_rf(NRHS), BERR_rf(NRHS), FERR(NRHS), BERR(NRHS)
    complex(REAL64) :: work_rf(2*N)
    real(REAL64) :: rwork_rf(N)
    real(REAL64) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Positive definite tridiagonal matrix
    do i = 1, N
        D(i) = 4.0_wp
    end do
    do i = 1, N-1
        E(i) = 1.0_wp
    end do
    do i = 1, N-1
        E(i) = cmplx(1.0_wp, 0.5_wp, wp)
    end do
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i + j, wp) - 1.0_wp
        end do
    end do
    D0 = D
    E0 = E

    ! Factor and initial solution (f77, covered elsewhere)
    call zpttrf(N, D, E, info)
    call assert(info == 0, "pttrf failed")
    X = B
    call zpttrs('U', N, NRHS, D, E, X, N, info)
    call assert(info == 0, "pttrs failed")
    X = X + 0.01_wp * B

    B0 = B
    ! Reference
    X_rf = X
    call zptrfs('U', N, NRHS, D0, E0, D, E, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, &
                 rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 zptrfs failed")

    ! mfi
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_ptrfs(D0, E0, D, E, B, X, FERR, BERR, uplo='U', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(B == B0) .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_ptrfs")

    ! n = 0
    call mfi_ptrfs(D0(1:0), E0(1:0), D(1:0), E(1:0), B(1:0,1:0), X(1:0,1:0), FERR(1:0), &
        BERR(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_ptrfs")

    ! Error paths
    call mfi_ptrfs(D0, E0, D, EF(1:N-2), B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ef not rejected by mfi_ptrfs")
    call mfi_ptrfs(D0, E0(1:N-2), D, E, B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short e not rejected by mfi_ptrfs")
    call mfi_ptrfs(D0, E0, D, E, B, X(1:N-1,:), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_ptrfs")
    call mfi_ptrfs(D0, E0, D, E, B, X, FERR(1:1), BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_ptrfs")
    call mfi_ptrfs(D0, E0, D(1:N-1), E, B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short df not rejected by mfi_ptrfs")
    call mfi_ptrfs(D0, E0, D, E, B(1:N-1,:), X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short b not rejected by mfi_ptrfs")
    call mfi_ptrfs(D0, E0, D, E, B, X(:,1:1), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short x (cols) not rejected by mfi_ptrfs")
    call mfi_ptrfs(D0, E0, D, E, B, X, FERR, BERR(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short berr not rejected by mfi_ptrfs")
    call mfi_ptrfs(D0, E0, D, E, B, X, FERR, BERR, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_ptrfs")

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


