  program test_tbrfs_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: stbrfs, dtbrfs, ctbrfs, ztbrfs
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
 call test_stbrfs_gpu 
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
        "testing [31ms[0m mfi_tbrfs ([32mGPU[0m) against [31mstbrfs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dtbrfs_gpu 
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
        "testing [32md[0m mfi_tbrfs ([32mGPU[0m) against [32mdtbrfs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ctbrfs_gpu 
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
        "testing [34mc[0m mfi_tbrfs ([32mGPU[0m) against [34mctbrfs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ztbrfs_gpu 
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
        "testing [33mz[0m mfi_tbrfs ([32mGPU[0m) against [33mztbrfs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_stbrfs_gpu
    use f77_lapack, only: stbrfs, strtrs
    use mfi_blas
    use mfi_lapack, only: mfi_tbrfs

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2, KD = 1, LDAB = KD+1
    real(REAL32) :: AB(LDAB,N), T(N,N), B(N,NRHS), X(N,NRHS), X_rf(N,NRHS)
    real(REAL32) :: AB0(LDAB,N), B0(N,NRHS), X0(N,NRHS)
    real(REAL32) :: FERR_rf(NRHS), BERR_rf(NRHS), FERR(NRHS), BERR(NRHS)
    real(REAL32) :: work_rf(3*N)
    integer :: iwork_rf(N)
    real(REAL32) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Upper triangular band matrix (kd = 1)
    AB = 0.0_wp
    do j = 1, N
        AB(KD+1, j) = real(j + 2, wp)
        if (j > 1) AB(KD, j) = 0.5_wp * real(j, wp)
    end do
    ! Dense triangular copy for a good initial solution (?tbtrs is not wrapped)
    T = 0.0_wp
    do j = 1, N
        T(j,j) = AB(KD+1, j)
        if (j > 1) T(j-1,j) = AB(KD, j)
    end do
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i + j, wp) - 1.0_wp
        end do
    end do
    X = B
    call strtrs('U', 'N', 'N', N, NRHS, T, N, X, N, info)
    call assert(info == 0, "trtrs failed")
    X = X + 0.01_wp * B

    ! Reference
    X_rf = X
    call stbrfs('U', 'N', 'N', N, KD, NRHS, AB, LDAB, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, &
                 iwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 stbrfs failed")

    ! mfi
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_tbrfs(AB, B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_tbrfs")

    ! Transposed system
    X = B
    call strtrs('U', 'T', 'N', N, NRHS, T, N, X, N, info)
    call assert(info == 0, "trtrs failed (trans)")
    X = X + 0.01_wp * B
    X_rf = X
    call stbrfs('U', 'T', 'N', N, KD, NRHS, AB, LDAB, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, &
                 iwork_rf, info)
    call assert(info == 0, "f77 stbrfs failed (trans)")
    call mfi_tbrfs(AB, B, X, FERR, BERR, trans='T', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_tbrfs (trans)")

    ! Unit diagonal
    X = B
    call strtrs('U', 'N', 'U', N, NRHS, T, N, X, N, info)
    call assert(info == 0, "trtrs failed (unit diagonal)")
    X = X + 0.01_wp * B
    X_rf = X
    call stbrfs('U', 'N', 'U', N, KD, NRHS, AB, LDAB, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, &
                 iwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 stbrfs failed (unit diagonal)")
    call mfi_tbrfs(AB, B, X, FERR, BERR, diag='U', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_tbrfs (unit diagonal)")

    ! Lower triangle band storage
    AB = 0.0_wp
    do j = 1, N
        AB(1, j) = real(j + 2, wp)
        if (j < N) AB(2, j) = 0.5_wp * real(j, wp)
    end do
    T = 0.0_wp
    do j = 1, N
        T(j,j) = AB(1, j)
        if (j < N) T(j+1,j) = AB(2, j)
    end do
    X = B
    call strtrs('L', 'N', 'N', N, NRHS, T, N, X, N, info)
    call assert(info == 0, "trtrs failed (lower)")
    X = X + 0.01_wp * B
    X_rf = X
    call stbrfs('L', 'N', 'N', N, KD, NRHS, AB, LDAB, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, &
                 iwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 stbrfs failed (lower)")
    AB0 = AB
    B0 = B
    X0 = X
    call mfi_tbrfs(AB, B, X, FERR, BERR, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_tbrfs (lower)")
    call assert(all(AB == AB0) .and. all(B == B0) .and. all(X == X0), &
        "ab, b or x modified by mfi_tbrfs")

    ! n = 0
    call mfi_tbrfs(AB(1:2,1:0), B(1:0,1:0), X(1:0,1:0), FERR(1:0), BERR(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_tbrfs")

    ! Error paths
    call mfi_tbrfs(AB, B, X(1:N-1,:), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_tbrfs")
    call mfi_tbrfs(AB, B(1:N-1,:), X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short b not rejected by mfi_tbrfs")
    call mfi_tbrfs(AB, B, X, FERR(1:1), BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_tbrfs")
    call mfi_tbrfs(AB, B, X, FERR, BERR(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short berr not rejected by mfi_tbrfs")
    call mfi_tbrfs(AB, B, X, FERR, BERR, diag='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid diag not rejected by mfi_tbrfs")
    call mfi_tbrfs(AB, B, X, FERR, BERR, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_tbrfs")
    call mfi_tbrfs(AB, B, X, FERR, BERR, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_tbrfs")

    call mfi_force_cpu()
end subroutine
subroutine test_dtbrfs_gpu
    use f77_lapack, only: dtbrfs, dtrtrs
    use mfi_blas
    use mfi_lapack, only: mfi_tbrfs

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2, KD = 1, LDAB = KD+1
    real(REAL64) :: AB(LDAB,N), T(N,N), B(N,NRHS), X(N,NRHS), X_rf(N,NRHS)
    real(REAL64) :: AB0(LDAB,N), B0(N,NRHS), X0(N,NRHS)
    real(REAL64) :: FERR_rf(NRHS), BERR_rf(NRHS), FERR(NRHS), BERR(NRHS)
    real(REAL64) :: work_rf(3*N)
    integer :: iwork_rf(N)
    real(REAL64) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Upper triangular band matrix (kd = 1)
    AB = 0.0_wp
    do j = 1, N
        AB(KD+1, j) = real(j + 2, wp)
        if (j > 1) AB(KD, j) = 0.5_wp * real(j, wp)
    end do
    ! Dense triangular copy for a good initial solution (?tbtrs is not wrapped)
    T = 0.0_wp
    do j = 1, N
        T(j,j) = AB(KD+1, j)
        if (j > 1) T(j-1,j) = AB(KD, j)
    end do
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i + j, wp) - 1.0_wp
        end do
    end do
    X = B
    call dtrtrs('U', 'N', 'N', N, NRHS, T, N, X, N, info)
    call assert(info == 0, "trtrs failed")
    X = X + 0.01_wp * B

    ! Reference
    X_rf = X
    call dtbrfs('U', 'N', 'N', N, KD, NRHS, AB, LDAB, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, &
                 iwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 dtbrfs failed")

    ! mfi
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_tbrfs(AB, B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_tbrfs")

    ! Transposed system
    X = B
    call dtrtrs('U', 'T', 'N', N, NRHS, T, N, X, N, info)
    call assert(info == 0, "trtrs failed (trans)")
    X = X + 0.01_wp * B
    X_rf = X
    call dtbrfs('U', 'T', 'N', N, KD, NRHS, AB, LDAB, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, &
                 iwork_rf, info)
    call assert(info == 0, "f77 dtbrfs failed (trans)")
    call mfi_tbrfs(AB, B, X, FERR, BERR, trans='T', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_tbrfs (trans)")

    ! Unit diagonal
    X = B
    call dtrtrs('U', 'N', 'U', N, NRHS, T, N, X, N, info)
    call assert(info == 0, "trtrs failed (unit diagonal)")
    X = X + 0.01_wp * B
    X_rf = X
    call dtbrfs('U', 'N', 'U', N, KD, NRHS, AB, LDAB, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, &
                 iwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 dtbrfs failed (unit diagonal)")
    call mfi_tbrfs(AB, B, X, FERR, BERR, diag='U', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_tbrfs (unit diagonal)")

    ! Lower triangle band storage
    AB = 0.0_wp
    do j = 1, N
        AB(1, j) = real(j + 2, wp)
        if (j < N) AB(2, j) = 0.5_wp * real(j, wp)
    end do
    T = 0.0_wp
    do j = 1, N
        T(j,j) = AB(1, j)
        if (j < N) T(j+1,j) = AB(2, j)
    end do
    X = B
    call dtrtrs('L', 'N', 'N', N, NRHS, T, N, X, N, info)
    call assert(info == 0, "trtrs failed (lower)")
    X = X + 0.01_wp * B
    X_rf = X
    call dtbrfs('L', 'N', 'N', N, KD, NRHS, AB, LDAB, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, &
                 iwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 dtbrfs failed (lower)")
    AB0 = AB
    B0 = B
    X0 = X
    call mfi_tbrfs(AB, B, X, FERR, BERR, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_tbrfs (lower)")
    call assert(all(AB == AB0) .and. all(B == B0) .and. all(X == X0), &
        "ab, b or x modified by mfi_tbrfs")

    ! n = 0
    call mfi_tbrfs(AB(1:2,1:0), B(1:0,1:0), X(1:0,1:0), FERR(1:0), BERR(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_tbrfs")

    ! Error paths
    call mfi_tbrfs(AB, B, X(1:N-1,:), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_tbrfs")
    call mfi_tbrfs(AB, B(1:N-1,:), X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short b not rejected by mfi_tbrfs")
    call mfi_tbrfs(AB, B, X, FERR(1:1), BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_tbrfs")
    call mfi_tbrfs(AB, B, X, FERR, BERR(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short berr not rejected by mfi_tbrfs")
    call mfi_tbrfs(AB, B, X, FERR, BERR, diag='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid diag not rejected by mfi_tbrfs")
    call mfi_tbrfs(AB, B, X, FERR, BERR, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_tbrfs")
    call mfi_tbrfs(AB, B, X, FERR, BERR, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_tbrfs")

    call mfi_force_cpu()
end subroutine
subroutine test_ctbrfs_gpu
    use f77_lapack, only: ctbrfs, ctrtrs
    use mfi_blas
    use mfi_lapack, only: mfi_tbrfs

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2, KD = 1, LDAB = KD+1
    complex(REAL32) :: AB(LDAB,N), T(N,N), B(N,NRHS), X(N,NRHS), X_rf(N,NRHS)
    complex(REAL32) :: AB0(LDAB,N), B0(N,NRHS), X0(N,NRHS)
    real(REAL32) :: FERR_rf(NRHS), BERR_rf(NRHS), FERR(NRHS), BERR(NRHS)
    complex(REAL32) :: work_rf(3*N)
    real(REAL32) :: rwork_rf(N)
    real(REAL32) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Upper triangular band matrix (kd = 1)
    AB = 0.0_wp
    do j = 1, N
        AB(KD+1, j) = real(j + 2, wp)
        if (j > 1) AB(KD, j) = 0.5_wp * real(j, wp)
    end do
    AB(KD, 3) = cmplx(0.5_wp, 0.25_wp, wp)
    ! Dense triangular copy for a good initial solution (?tbtrs is not wrapped)
    T = 0.0_wp
    do j = 1, N
        T(j,j) = AB(KD+1, j)
        if (j > 1) T(j-1,j) = AB(KD, j)
    end do
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i + j, wp) - 1.0_wp
        end do
    end do
    X = B
    call ctrtrs('U', 'N', 'N', N, NRHS, T, N, X, N, info)
    call assert(info == 0, "trtrs failed")
    X = X + 0.01_wp * B

    ! Reference
    X_rf = X
    call ctbrfs('U', 'N', 'N', N, KD, NRHS, AB, LDAB, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, &
                 rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 ctbrfs failed")

    ! mfi
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_tbrfs(AB, B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_tbrfs")

    ! Transposed system
    X = B
    call ctrtrs('U', 'C', 'N', N, NRHS, T, N, X, N, info)
    call assert(info == 0, "trtrs failed (trans)")
    X = X + 0.01_wp * B
    X_rf = X
    call ctbrfs('U', 'C', 'N', N, KD, NRHS, AB, LDAB, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, &
                 rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 ctbrfs failed (trans)")
    call mfi_tbrfs(AB, B, X, FERR, BERR, trans='C', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_tbrfs (trans)")

    ! Unit diagonal
    X = B
    call ctrtrs('U', 'N', 'U', N, NRHS, T, N, X, N, info)
    call assert(info == 0, "trtrs failed (unit diagonal)")
    X = X + 0.01_wp * B
    X_rf = X
    call ctbrfs('U', 'N', 'U', N, KD, NRHS, AB, LDAB, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, &
                 rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 ctbrfs failed (unit diagonal)")
    call mfi_tbrfs(AB, B, X, FERR, BERR, diag='U', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_tbrfs (unit diagonal)")

    ! Lower triangle band storage
    AB = 0.0_wp
    do j = 1, N
        AB(1, j) = real(j + 2, wp)
        if (j < N) AB(2, j) = 0.5_wp * real(j, wp)
    end do
    T = 0.0_wp
    do j = 1, N
        T(j,j) = AB(1, j)
        if (j < N) T(j+1,j) = AB(2, j)
    end do
    X = B
    call ctrtrs('L', 'N', 'N', N, NRHS, T, N, X, N, info)
    call assert(info == 0, "trtrs failed (lower)")
    X = X + 0.01_wp * B
    X_rf = X
    call ctbrfs('L', 'N', 'N', N, KD, NRHS, AB, LDAB, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, &
                 rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 ctbrfs failed (lower)")
    AB0 = AB
    B0 = B
    X0 = X
    call mfi_tbrfs(AB, B, X, FERR, BERR, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_tbrfs (lower)")
    call assert(all(AB == AB0) .and. all(B == B0) .and. all(X == X0), &
        "ab, b or x modified by mfi_tbrfs")

    ! n = 0
    call mfi_tbrfs(AB(1:2,1:0), B(1:0,1:0), X(1:0,1:0), FERR(1:0), BERR(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_tbrfs")

    ! Error paths
    call mfi_tbrfs(AB, B, X(1:N-1,:), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_tbrfs")
    call mfi_tbrfs(AB, B(1:N-1,:), X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short b not rejected by mfi_tbrfs")
    call mfi_tbrfs(AB, B, X, FERR(1:1), BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_tbrfs")
    call mfi_tbrfs(AB, B, X, FERR, BERR(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short berr not rejected by mfi_tbrfs")
    call mfi_tbrfs(AB, B, X, FERR, BERR, diag='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid diag not rejected by mfi_tbrfs")
    call mfi_tbrfs(AB, B, X, FERR, BERR, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_tbrfs")
    call mfi_tbrfs(AB, B, X, FERR, BERR, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_tbrfs")

    call mfi_force_cpu()
end subroutine
subroutine test_ztbrfs_gpu
    use f77_lapack, only: ztbrfs, ztrtrs
    use mfi_blas
    use mfi_lapack, only: mfi_tbrfs

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2, KD = 1, LDAB = KD+1
    complex(REAL64) :: AB(LDAB,N), T(N,N), B(N,NRHS), X(N,NRHS), X_rf(N,NRHS)
    complex(REAL64) :: AB0(LDAB,N), B0(N,NRHS), X0(N,NRHS)
    real(REAL64) :: FERR_rf(NRHS), BERR_rf(NRHS), FERR(NRHS), BERR(NRHS)
    complex(REAL64) :: work_rf(3*N)
    real(REAL64) :: rwork_rf(N)
    real(REAL64) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Upper triangular band matrix (kd = 1)
    AB = 0.0_wp
    do j = 1, N
        AB(KD+1, j) = real(j + 2, wp)
        if (j > 1) AB(KD, j) = 0.5_wp * real(j, wp)
    end do
    AB(KD, 3) = cmplx(0.5_wp, 0.25_wp, wp)
    ! Dense triangular copy for a good initial solution (?tbtrs is not wrapped)
    T = 0.0_wp
    do j = 1, N
        T(j,j) = AB(KD+1, j)
        if (j > 1) T(j-1,j) = AB(KD, j)
    end do
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i + j, wp) - 1.0_wp
        end do
    end do
    X = B
    call ztrtrs('U', 'N', 'N', N, NRHS, T, N, X, N, info)
    call assert(info == 0, "trtrs failed")
    X = X + 0.01_wp * B

    ! Reference
    X_rf = X
    call ztbrfs('U', 'N', 'N', N, KD, NRHS, AB, LDAB, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, &
                 rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 ztbrfs failed")

    ! mfi
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_tbrfs(AB, B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_tbrfs")

    ! Transposed system
    X = B
    call ztrtrs('U', 'C', 'N', N, NRHS, T, N, X, N, info)
    call assert(info == 0, "trtrs failed (trans)")
    X = X + 0.01_wp * B
    X_rf = X
    call ztbrfs('U', 'C', 'N', N, KD, NRHS, AB, LDAB, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, &
                 rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 ztbrfs failed (trans)")
    call mfi_tbrfs(AB, B, X, FERR, BERR, trans='C', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_tbrfs (trans)")

    ! Unit diagonal
    X = B
    call ztrtrs('U', 'N', 'U', N, NRHS, T, N, X, N, info)
    call assert(info == 0, "trtrs failed (unit diagonal)")
    X = X + 0.01_wp * B
    X_rf = X
    call ztbrfs('U', 'N', 'U', N, KD, NRHS, AB, LDAB, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, &
                 rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 ztbrfs failed (unit diagonal)")
    call mfi_tbrfs(AB, B, X, FERR, BERR, diag='U', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_tbrfs (unit diagonal)")

    ! Lower triangle band storage
    AB = 0.0_wp
    do j = 1, N
        AB(1, j) = real(j + 2, wp)
        if (j < N) AB(2, j) = 0.5_wp * real(j, wp)
    end do
    T = 0.0_wp
    do j = 1, N
        T(j,j) = AB(1, j)
        if (j < N) T(j+1,j) = AB(2, j)
    end do
    X = B
    call ztrtrs('L', 'N', 'N', N, NRHS, T, N, X, N, info)
    call assert(info == 0, "trtrs failed (lower)")
    X = X + 0.01_wp * B
    X_rf = X
    call ztbrfs('L', 'N', 'N', N, KD, NRHS, AB, LDAB, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, &
                 rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 ztbrfs failed (lower)")
    AB0 = AB
    B0 = B
    X0 = X
    call mfi_tbrfs(AB, B, X, FERR, BERR, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_tbrfs (lower)")
    call assert(all(AB == AB0) .and. all(B == B0) .and. all(X == X0), &
        "ab, b or x modified by mfi_tbrfs")

    ! n = 0
    call mfi_tbrfs(AB(1:2,1:0), B(1:0,1:0), X(1:0,1:0), FERR(1:0), BERR(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_tbrfs")

    ! Error paths
    call mfi_tbrfs(AB, B, X(1:N-1,:), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_tbrfs")
    call mfi_tbrfs(AB, B(1:N-1,:), X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short b not rejected by mfi_tbrfs")
    call mfi_tbrfs(AB, B, X, FERR(1:1), BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_tbrfs")
    call mfi_tbrfs(AB, B, X, FERR, BERR(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short berr not rejected by mfi_tbrfs")
    call mfi_tbrfs(AB, B, X, FERR, BERR, diag='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid diag not rejected by mfi_tbrfs")
    call mfi_tbrfs(AB, B, X, FERR, BERR, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_tbrfs")
    call mfi_tbrfs(AB, B, X, FERR, BERR, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_tbrfs")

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


