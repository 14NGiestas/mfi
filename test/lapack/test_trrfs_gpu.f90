  program test_trrfs_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: strrfs, dtrrfs, ctrrfs, ztrrfs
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
 call test_strrfs_gpu 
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
        "testing [31ms[0m mfi_trrfs ([32mGPU[0m) against [31mstrrfs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dtrrfs_gpu 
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
        "testing [32md[0m mfi_trrfs ([32mGPU[0m) against [32mdtrrfs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ctrrfs_gpu 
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
        "testing [34mc[0m mfi_trrfs ([32mGPU[0m) against [34mctrrfs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ztrrfs_gpu 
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
        "testing [33mz[0m mfi_trrfs ([32mGPU[0m) against [33mztrrfs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_strrfs_gpu
    use f77_lapack, only: strrfs, strtrs
    use mfi_blas
    use mfi_lapack, only: mfi_trrfs

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2
    real(REAL32) :: A(N,N), B(N,NRHS), X(N,NRHS), X_rf(N,NRHS)
    real(REAL32) :: A0(N,N), B0(N,NRHS), X0(N,NRHS)
    real(REAL32) :: FERR_rf(NRHS), BERR_rf(NRHS), FERR(NRHS), BERR(NRHS)
    real(REAL32) :: work_rf(3*N)
    integer :: iwork_rf(N)
    real(REAL32) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Upper triangular matrix
    A = 0.0_wp
    do j = 1, N
        A(j,j) = real(j + 2, wp)
        do i = 1, j-1
            A(i,j) = 0.5_wp * real(i - j, wp)
        end do
    end do
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i + j, wp) - 1.0_wp
        end do
    end do

    ! Perturbed initial solution (f77 ?trtrs is covered elsewhere)
    X = B
    call strtrs('U', 'N', 'N', N, NRHS, A, N, X, N, info)
    call assert(info == 0, "trtrs failed")
    X = X + 0.01_wp * B

    ! Reference
    X_rf = X
    call strrfs('U', 'N', 'N', N, NRHS, A, N, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, iwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 strrfs failed")

    ! mfi
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_trrfs(A, B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_trrfs")

    ! Transposed system
    X = B
    call strtrs('U', 'T', 'N', N, NRHS, A, N, X, N, info)
    call assert(info == 0, "trtrs failed (trans)")
    X = X + 0.01_wp * B
    X_rf = X
    call strrfs('U', 'T', 'N', N, NRHS, A, N, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, iwork_rf, info)
    call assert(info == 0, "f77 strrfs failed (trans)")
    call mfi_trrfs(A, B, X, FERR, BERR, trans='T', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_trrfs (trans)")

    ! Unit diagonal
    X = B
    call strtrs('U', 'N', 'U', N, NRHS, A, N, X, N, info)
    call assert(info == 0, "trtrs failed (unit diagonal)")
    X = X + 0.01_wp * B
    X_rf = X
    call strrfs('U', 'N', 'U', N, NRHS, A, N, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, iwork_rf, info)
    call assert(info == 0, "f77 strrfs failed (unit diagonal)")
    call mfi_trrfs(A, B, X, FERR, BERR, diag='U', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_trrfs (unit diagonal)")

    ! Lower triangle
    A = 0.0_wp
    do j = 1, N
        A(j,j) = real(j + 2, wp)
        do i = j+1, N
            A(i,j) = 0.5_wp * real(i - j, wp)
        end do
    end do
    X = B
    call strtrs('L', 'N', 'N', N, NRHS, A, N, X, N, info)
    call assert(info == 0, "trtrs failed (lower)")
    X = X + 0.01_wp * B
    X_rf = X
    call strrfs('L', 'N', 'N', N, NRHS, A, N, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, iwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 strrfs failed (lower)")
    A0 = A
    B0 = B
    X0 = X
    call mfi_trrfs(A, B, X, FERR, BERR, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_trrfs (lower)")
    call assert(all(A == A0) .and. all(B == B0) .and. all(X == X0), &
        "a, b or x modified by mfi_trrfs")

    ! n = 0
    call mfi_trrfs(A(1:0,1:0), B(1:0,1:0), X(1:0,1:0), FERR(1:0), BERR(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_trrfs")

    ! Error paths
    call mfi_trrfs(A, B, X(1:N-1,:), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_trrfs")
    call mfi_trrfs(A, B(1:N-1,:), X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short b not rejected by mfi_trrfs")
    call mfi_trrfs(A, B, X, FERR(1:1), BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_trrfs")
    call mfi_trrfs(A, B, X, FERR, BERR, diag='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid diag not rejected by mfi_trrfs")
    call mfi_trrfs(A, B, X, FERR, BERR, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_trrfs")
    call mfi_trrfs(A, B, X, FERR, BERR, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_trrfs")
    call mfi_trrfs(A, B, X, FERR, BERR(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short berr not rejected by mfi_trrfs")

    call mfi_force_cpu()
end subroutine
subroutine test_dtrrfs_gpu
    use f77_lapack, only: dtrrfs, dtrtrs
    use mfi_blas
    use mfi_lapack, only: mfi_trrfs

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2
    real(REAL64) :: A(N,N), B(N,NRHS), X(N,NRHS), X_rf(N,NRHS)
    real(REAL64) :: A0(N,N), B0(N,NRHS), X0(N,NRHS)
    real(REAL64) :: FERR_rf(NRHS), BERR_rf(NRHS), FERR(NRHS), BERR(NRHS)
    real(REAL64) :: work_rf(3*N)
    integer :: iwork_rf(N)
    real(REAL64) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Upper triangular matrix
    A = 0.0_wp
    do j = 1, N
        A(j,j) = real(j + 2, wp)
        do i = 1, j-1
            A(i,j) = 0.5_wp * real(i - j, wp)
        end do
    end do
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i + j, wp) - 1.0_wp
        end do
    end do

    ! Perturbed initial solution (f77 ?trtrs is covered elsewhere)
    X = B
    call dtrtrs('U', 'N', 'N', N, NRHS, A, N, X, N, info)
    call assert(info == 0, "trtrs failed")
    X = X + 0.01_wp * B

    ! Reference
    X_rf = X
    call dtrrfs('U', 'N', 'N', N, NRHS, A, N, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, iwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 dtrrfs failed")

    ! mfi
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_trrfs(A, B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_trrfs")

    ! Transposed system
    X = B
    call dtrtrs('U', 'T', 'N', N, NRHS, A, N, X, N, info)
    call assert(info == 0, "trtrs failed (trans)")
    X = X + 0.01_wp * B
    X_rf = X
    call dtrrfs('U', 'T', 'N', N, NRHS, A, N, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, iwork_rf, info)
    call assert(info == 0, "f77 dtrrfs failed (trans)")
    call mfi_trrfs(A, B, X, FERR, BERR, trans='T', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_trrfs (trans)")

    ! Unit diagonal
    X = B
    call dtrtrs('U', 'N', 'U', N, NRHS, A, N, X, N, info)
    call assert(info == 0, "trtrs failed (unit diagonal)")
    X = X + 0.01_wp * B
    X_rf = X
    call dtrrfs('U', 'N', 'U', N, NRHS, A, N, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, iwork_rf, info)
    call assert(info == 0, "f77 dtrrfs failed (unit diagonal)")
    call mfi_trrfs(A, B, X, FERR, BERR, diag='U', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_trrfs (unit diagonal)")

    ! Lower triangle
    A = 0.0_wp
    do j = 1, N
        A(j,j) = real(j + 2, wp)
        do i = j+1, N
            A(i,j) = 0.5_wp * real(i - j, wp)
        end do
    end do
    X = B
    call dtrtrs('L', 'N', 'N', N, NRHS, A, N, X, N, info)
    call assert(info == 0, "trtrs failed (lower)")
    X = X + 0.01_wp * B
    X_rf = X
    call dtrrfs('L', 'N', 'N', N, NRHS, A, N, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, iwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 dtrrfs failed (lower)")
    A0 = A
    B0 = B
    X0 = X
    call mfi_trrfs(A, B, X, FERR, BERR, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_trrfs (lower)")
    call assert(all(A == A0) .and. all(B == B0) .and. all(X == X0), &
        "a, b or x modified by mfi_trrfs")

    ! n = 0
    call mfi_trrfs(A(1:0,1:0), B(1:0,1:0), X(1:0,1:0), FERR(1:0), BERR(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_trrfs")

    ! Error paths
    call mfi_trrfs(A, B, X(1:N-1,:), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_trrfs")
    call mfi_trrfs(A, B(1:N-1,:), X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short b not rejected by mfi_trrfs")
    call mfi_trrfs(A, B, X, FERR(1:1), BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_trrfs")
    call mfi_trrfs(A, B, X, FERR, BERR, diag='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid diag not rejected by mfi_trrfs")
    call mfi_trrfs(A, B, X, FERR, BERR, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_trrfs")
    call mfi_trrfs(A, B, X, FERR, BERR, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_trrfs")
    call mfi_trrfs(A, B, X, FERR, BERR(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short berr not rejected by mfi_trrfs")

    call mfi_force_cpu()
end subroutine
subroutine test_ctrrfs_gpu
    use f77_lapack, only: ctrrfs, ctrtrs
    use mfi_blas
    use mfi_lapack, only: mfi_trrfs

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2
    complex(REAL32) :: A(N,N), B(N,NRHS), X(N,NRHS), X_rf(N,NRHS)
    complex(REAL32) :: A0(N,N), B0(N,NRHS), X0(N,NRHS)
    real(REAL32) :: FERR_rf(NRHS), BERR_rf(NRHS), FERR(NRHS), BERR(NRHS)
    complex(REAL32) :: work_rf(3*N)
    real(REAL32) :: rwork_rf(N)
    real(REAL32) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Upper triangular matrix
    A = 0.0_wp
    do j = 1, N
        A(j,j) = real(j + 2, wp)
        do i = 1, j-1
            A(i,j) = 0.5_wp * real(i - j, wp)
        end do
    end do
    A(1,3) = cmplx(0.5_wp, 0.25_wp, wp)
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i + j, wp) - 1.0_wp
        end do
    end do

    ! Perturbed initial solution (f77 ?trtrs is covered elsewhere)
    X = B
    call ctrtrs('U', 'N', 'N', N, NRHS, A, N, X, N, info)
    call assert(info == 0, "trtrs failed")
    X = X + 0.01_wp * B

    ! Reference
    X_rf = X
    call ctrrfs('U', 'N', 'N', N, NRHS, A, N, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 ctrrfs failed")

    ! mfi
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_trrfs(A, B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_trrfs")

    ! Transposed system
    X = B
    call ctrtrs('U', 'C', 'N', N, NRHS, A, N, X, N, info)
    call assert(info == 0, "trtrs failed (trans)")
    X = X + 0.01_wp * B
    X_rf = X
    call ctrrfs('U', 'C', 'N', N, NRHS, A, N, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, rwork_rf, info)
    call assert(info == 0, "f77 ctrrfs failed (trans)")
    call mfi_trrfs(A, B, X, FERR, BERR, trans='C', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_trrfs (trans)")

    ! Unit diagonal
    X = B
    call ctrtrs('U', 'N', 'U', N, NRHS, A, N, X, N, info)
    call assert(info == 0, "trtrs failed (unit diagonal)")
    X = X + 0.01_wp * B
    X_rf = X
    call ctrrfs('U', 'N', 'U', N, NRHS, A, N, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, rwork_rf, info)
    call assert(info == 0, "f77 ctrrfs failed (unit diagonal)")
    call mfi_trrfs(A, B, X, FERR, BERR, diag='U', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_trrfs (unit diagonal)")

    ! Lower triangle
    A = 0.0_wp
    do j = 1, N
        A(j,j) = real(j + 2, wp)
        do i = j+1, N
            A(i,j) = 0.5_wp * real(i - j, wp)
        end do
    end do
    X = B
    call ctrtrs('L', 'N', 'N', N, NRHS, A, N, X, N, info)
    call assert(info == 0, "trtrs failed (lower)")
    X = X + 0.01_wp * B
    X_rf = X
    call ctrrfs('L', 'N', 'N', N, NRHS, A, N, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 ctrrfs failed (lower)")
    A0 = A
    B0 = B
    X0 = X
    call mfi_trrfs(A, B, X, FERR, BERR, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_trrfs (lower)")
    call assert(all(A == A0) .and. all(B == B0) .and. all(X == X0), &
        "a, b or x modified by mfi_trrfs")

    ! n = 0
    call mfi_trrfs(A(1:0,1:0), B(1:0,1:0), X(1:0,1:0), FERR(1:0), BERR(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_trrfs")

    ! Error paths
    call mfi_trrfs(A, B, X(1:N-1,:), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_trrfs")
    call mfi_trrfs(A, B(1:N-1,:), X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short b not rejected by mfi_trrfs")
    call mfi_trrfs(A, B, X, FERR(1:1), BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_trrfs")
    call mfi_trrfs(A, B, X, FERR, BERR, diag='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid diag not rejected by mfi_trrfs")
    call mfi_trrfs(A, B, X, FERR, BERR, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_trrfs")
    call mfi_trrfs(A, B, X, FERR, BERR, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_trrfs")
    call mfi_trrfs(A, B, X, FERR, BERR(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short berr not rejected by mfi_trrfs")

    call mfi_force_cpu()
end subroutine
subroutine test_ztrrfs_gpu
    use f77_lapack, only: ztrrfs, ztrtrs
    use mfi_blas
    use mfi_lapack, only: mfi_trrfs

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2
    complex(REAL64) :: A(N,N), B(N,NRHS), X(N,NRHS), X_rf(N,NRHS)
    complex(REAL64) :: A0(N,N), B0(N,NRHS), X0(N,NRHS)
    real(REAL64) :: FERR_rf(NRHS), BERR_rf(NRHS), FERR(NRHS), BERR(NRHS)
    complex(REAL64) :: work_rf(3*N)
    real(REAL64) :: rwork_rf(N)
    real(REAL64) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Upper triangular matrix
    A = 0.0_wp
    do j = 1, N
        A(j,j) = real(j + 2, wp)
        do i = 1, j-1
            A(i,j) = 0.5_wp * real(i - j, wp)
        end do
    end do
    A(1,3) = cmplx(0.5_wp, 0.25_wp, wp)
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i + j, wp) - 1.0_wp
        end do
    end do

    ! Perturbed initial solution (f77 ?trtrs is covered elsewhere)
    X = B
    call ztrtrs('U', 'N', 'N', N, NRHS, A, N, X, N, info)
    call assert(info == 0, "trtrs failed")
    X = X + 0.01_wp * B

    ! Reference
    X_rf = X
    call ztrrfs('U', 'N', 'N', N, NRHS, A, N, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 ztrrfs failed")

    ! mfi
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_trrfs(A, B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_trrfs")

    ! Transposed system
    X = B
    call ztrtrs('U', 'C', 'N', N, NRHS, A, N, X, N, info)
    call assert(info == 0, "trtrs failed (trans)")
    X = X + 0.01_wp * B
    X_rf = X
    call ztrrfs('U', 'C', 'N', N, NRHS, A, N, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, rwork_rf, info)
    call assert(info == 0, "f77 ztrrfs failed (trans)")
    call mfi_trrfs(A, B, X, FERR, BERR, trans='C', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_trrfs (trans)")

    ! Unit diagonal
    X = B
    call ztrtrs('U', 'N', 'U', N, NRHS, A, N, X, N, info)
    call assert(info == 0, "trtrs failed (unit diagonal)")
    X = X + 0.01_wp * B
    X_rf = X
    call ztrrfs('U', 'N', 'U', N, NRHS, A, N, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, rwork_rf, info)
    call assert(info == 0, "f77 ztrrfs failed (unit diagonal)")
    call mfi_trrfs(A, B, X, FERR, BERR, diag='U', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_trrfs (unit diagonal)")

    ! Lower triangle
    A = 0.0_wp
    do j = 1, N
        A(j,j) = real(j + 2, wp)
        do i = j+1, N
            A(i,j) = 0.5_wp * real(i - j, wp)
        end do
    end do
    X = B
    call ztrtrs('L', 'N', 'N', N, NRHS, A, N, X, N, info)
    call assert(info == 0, "trtrs failed (lower)")
    X = X + 0.01_wp * B
    X_rf = X
    call ztrrfs('L', 'N', 'N', N, NRHS, A, N, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 ztrrfs failed (lower)")
    A0 = A
    B0 = B
    X0 = X
    call mfi_trrfs(A, B, X, FERR, BERR, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_trrfs (lower)")
    call assert(all(A == A0) .and. all(B == B0) .and. all(X == X0), &
        "a, b or x modified by mfi_trrfs")

    ! n = 0
    call mfi_trrfs(A(1:0,1:0), B(1:0,1:0), X(1:0,1:0), FERR(1:0), BERR(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_trrfs")

    ! Error paths
    call mfi_trrfs(A, B, X(1:N-1,:), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_trrfs")
    call mfi_trrfs(A, B(1:N-1,:), X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short b not rejected by mfi_trrfs")
    call mfi_trrfs(A, B, X, FERR(1:1), BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_trrfs")
    call mfi_trrfs(A, B, X, FERR, BERR, diag='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid diag not rejected by mfi_trrfs")
    call mfi_trrfs(A, B, X, FERR, BERR, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_trrfs")
    call mfi_trrfs(A, B, X, FERR, BERR, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_trrfs")
    call mfi_trrfs(A, B, X, FERR, BERR(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short berr not rejected by mfi_trrfs")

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


