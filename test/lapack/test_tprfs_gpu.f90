  program test_tprfs_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: stprfs, dtprfs, ctprfs, ztprfs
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
 call test_stprfs_gpu 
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
        "testing [31ms[0m mfi_tprfs ([32mGPU[0m) against [31mstprfs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dtprfs_gpu 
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
        "testing [32md[0m mfi_tprfs ([32mGPU[0m) against [32mdtprfs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ctprfs_gpu 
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
        "testing [34mc[0m mfi_tprfs ([32mGPU[0m) against [34mctprfs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ztprfs_gpu 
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
        "testing [33mz[0m mfi_tprfs ([32mGPU[0m) against [33mztprfs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_stprfs_gpu
    use f77_lapack, only: stprfs, strttp, stptrs
    use mfi_blas
    use mfi_lapack, only: mfi_tprfs

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2, NP = N*(N+1)/2
    real(REAL32) :: A(N,N), AP(NP), B(N,NRHS), X(N,NRHS), X_rf(N,NRHS)
    real(REAL32) :: AP0(NP), B0(N,NRHS), X0(N,NRHS)
    real(REAL32) :: FERR_rf(NRHS), BERR_rf(NRHS), FERR(NRHS), BERR(NRHS)
    real(REAL32) :: work_rf(3*N)
    integer :: iwork_rf(N)
    real(REAL32) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Upper triangular matrix, packed
    A = 0.0_wp
    do j = 1, N
        A(j,j) = real(j + 2, wp)
        do i = 1, j-1
            A(i,j) = 0.5_wp * real(i - j, wp)
        end do
    end do
    call strttp('U', N, A, N, AP, info)
    call assert(info == 0, "trttp failed")
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i + j, wp) - 1.0_wp
        end do
    end do

    ! Perturbed initial solution (f77 ?tptrs is covered elsewhere)
    X = B
    call stptrs('U', 'N', 'N', N, NRHS, AP, X, N, info)
    call assert(info == 0, "tptrs failed")
    X = X + 0.01_wp * B

    ! Reference
    X_rf = X
    call stprfs('U', 'N', 'N', N, NRHS, AP, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, iwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 stprfs failed")

    ! mfi
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_tprfs(AP, B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_tprfs")

    ! Transposed system
    X = B
    call stptrs('U', 'T', 'N', N, NRHS, AP, X, N, info)
    call assert(info == 0, "tptrs failed (trans)")
    X = X + 0.01_wp * B
    X_rf = X
    call stprfs('U', 'T', 'N', N, NRHS, AP, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, iwork_rf, info)
    call assert(info == 0, "f77 stprfs failed (trans)")
    call mfi_tprfs(AP, B, X, FERR, BERR, trans='T', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_tprfs (trans)")

    ! Unit diagonal
    X = B
    call stptrs('U', 'N', 'U', N, NRHS, AP, X, N, info)
    call assert(info == 0, "tptrs failed (unit diagonal)")
    X = X + 0.01_wp * B
    X_rf = X
    call stprfs('U', 'N', 'U', N, NRHS, AP, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, iwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 stprfs failed (unit diagonal)")
    call mfi_tprfs(AP, B, X, FERR, BERR, diag='U', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_tprfs (unit diagonal)")

    ! Lower triangle
    A = 0.0_wp
    do j = 1, N
        A(j,j) = real(j + 2, wp)
        do i = j+1, N
            A(i,j) = 0.5_wp * real(i - j, wp)
        end do
    end do
    call strttp('L', N, A, N, AP, info)
    call assert(info == 0, "trttp failed (lower)")
    X = B
    call stptrs('L', 'N', 'N', N, NRHS, AP, X, N, info)
    call assert(info == 0, "tptrs failed (lower)")
    X = X + 0.01_wp * B
    X_rf = X
    call stprfs('L', 'N', 'N', N, NRHS, AP, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, iwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 stprfs failed (lower)")
    AP0 = AP
    B0 = B
    X0 = X
    call mfi_tprfs(AP, B, X, FERR, BERR, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_tprfs (lower)")
    call assert(all(AP == AP0) .and. all(B == B0) .and. all(X == X0), &
        "ap, b or x modified by mfi_tprfs")

    ! n = 0
    call mfi_tprfs(AP(1:0), B(1:0,1:0), X(1:0,1:0), FERR(1:0), BERR(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_tprfs")

    ! Error paths
    call mfi_tprfs(AP(1:NP-1), B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ap not rejected by mfi_tprfs")
    call mfi_tprfs(AP, B, X(1:N-1,:), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_tprfs")
    call mfi_tprfs(AP, B, X, FERR(1:1), BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_tprfs")
    call mfi_tprfs(AP, B, X, FERR, BERR(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short berr not rejected by mfi_tprfs")
    call mfi_tprfs(AP, B, X, FERR, BERR, diag='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid diag not rejected by mfi_tprfs")
    call mfi_tprfs(AP, B, X, FERR, BERR, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_tprfs")
    call mfi_tprfs(AP, B, X, FERR, BERR, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_tprfs")

    call mfi_force_cpu()
end subroutine
subroutine test_dtprfs_gpu
    use f77_lapack, only: dtprfs, dtrttp, dtptrs
    use mfi_blas
    use mfi_lapack, only: mfi_tprfs

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2, NP = N*(N+1)/2
    real(REAL64) :: A(N,N), AP(NP), B(N,NRHS), X(N,NRHS), X_rf(N,NRHS)
    real(REAL64) :: AP0(NP), B0(N,NRHS), X0(N,NRHS)
    real(REAL64) :: FERR_rf(NRHS), BERR_rf(NRHS), FERR(NRHS), BERR(NRHS)
    real(REAL64) :: work_rf(3*N)
    integer :: iwork_rf(N)
    real(REAL64) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Upper triangular matrix, packed
    A = 0.0_wp
    do j = 1, N
        A(j,j) = real(j + 2, wp)
        do i = 1, j-1
            A(i,j) = 0.5_wp * real(i - j, wp)
        end do
    end do
    call dtrttp('U', N, A, N, AP, info)
    call assert(info == 0, "trttp failed")
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i + j, wp) - 1.0_wp
        end do
    end do

    ! Perturbed initial solution (f77 ?tptrs is covered elsewhere)
    X = B
    call dtptrs('U', 'N', 'N', N, NRHS, AP, X, N, info)
    call assert(info == 0, "tptrs failed")
    X = X + 0.01_wp * B

    ! Reference
    X_rf = X
    call dtprfs('U', 'N', 'N', N, NRHS, AP, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, iwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 dtprfs failed")

    ! mfi
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_tprfs(AP, B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_tprfs")

    ! Transposed system
    X = B
    call dtptrs('U', 'T', 'N', N, NRHS, AP, X, N, info)
    call assert(info == 0, "tptrs failed (trans)")
    X = X + 0.01_wp * B
    X_rf = X
    call dtprfs('U', 'T', 'N', N, NRHS, AP, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, iwork_rf, info)
    call assert(info == 0, "f77 dtprfs failed (trans)")
    call mfi_tprfs(AP, B, X, FERR, BERR, trans='T', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_tprfs (trans)")

    ! Unit diagonal
    X = B
    call dtptrs('U', 'N', 'U', N, NRHS, AP, X, N, info)
    call assert(info == 0, "tptrs failed (unit diagonal)")
    X = X + 0.01_wp * B
    X_rf = X
    call dtprfs('U', 'N', 'U', N, NRHS, AP, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, iwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 dtprfs failed (unit diagonal)")
    call mfi_tprfs(AP, B, X, FERR, BERR, diag='U', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_tprfs (unit diagonal)")

    ! Lower triangle
    A = 0.0_wp
    do j = 1, N
        A(j,j) = real(j + 2, wp)
        do i = j+1, N
            A(i,j) = 0.5_wp * real(i - j, wp)
        end do
    end do
    call dtrttp('L', N, A, N, AP, info)
    call assert(info == 0, "trttp failed (lower)")
    X = B
    call dtptrs('L', 'N', 'N', N, NRHS, AP, X, N, info)
    call assert(info == 0, "tptrs failed (lower)")
    X = X + 0.01_wp * B
    X_rf = X
    call dtprfs('L', 'N', 'N', N, NRHS, AP, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, iwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 dtprfs failed (lower)")
    AP0 = AP
    B0 = B
    X0 = X
    call mfi_tprfs(AP, B, X, FERR, BERR, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_tprfs (lower)")
    call assert(all(AP == AP0) .and. all(B == B0) .and. all(X == X0), &
        "ap, b or x modified by mfi_tprfs")

    ! n = 0
    call mfi_tprfs(AP(1:0), B(1:0,1:0), X(1:0,1:0), FERR(1:0), BERR(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_tprfs")

    ! Error paths
    call mfi_tprfs(AP(1:NP-1), B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ap not rejected by mfi_tprfs")
    call mfi_tprfs(AP, B, X(1:N-1,:), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_tprfs")
    call mfi_tprfs(AP, B, X, FERR(1:1), BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_tprfs")
    call mfi_tprfs(AP, B, X, FERR, BERR(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short berr not rejected by mfi_tprfs")
    call mfi_tprfs(AP, B, X, FERR, BERR, diag='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid diag not rejected by mfi_tprfs")
    call mfi_tprfs(AP, B, X, FERR, BERR, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_tprfs")
    call mfi_tprfs(AP, B, X, FERR, BERR, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_tprfs")

    call mfi_force_cpu()
end subroutine
subroutine test_ctprfs_gpu
    use f77_lapack, only: ctprfs, ctrttp, ctptrs
    use mfi_blas
    use mfi_lapack, only: mfi_tprfs

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2, NP = N*(N+1)/2
    complex(REAL32) :: A(N,N), AP(NP), B(N,NRHS), X(N,NRHS), X_rf(N,NRHS)
    complex(REAL32) :: AP0(NP), B0(N,NRHS), X0(N,NRHS)
    real(REAL32) :: FERR_rf(NRHS), BERR_rf(NRHS), FERR(NRHS), BERR(NRHS)
    complex(REAL32) :: work_rf(3*N)
    real(REAL32) :: rwork_rf(N)
    real(REAL32) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Upper triangular matrix, packed
    A = 0.0_wp
    do j = 1, N
        A(j,j) = real(j + 2, wp)
        do i = 1, j-1
            A(i,j) = 0.5_wp * real(i - j, wp)
        end do
    end do
    A(1,3) = cmplx(0.5_wp, 0.25_wp, wp)
    call ctrttp('U', N, A, N, AP, info)
    call assert(info == 0, "trttp failed")
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i + j, wp) - 1.0_wp
        end do
    end do

    ! Perturbed initial solution (f77 ?tptrs is covered elsewhere)
    X = B
    call ctptrs('U', 'N', 'N', N, NRHS, AP, X, N, info)
    call assert(info == 0, "tptrs failed")
    X = X + 0.01_wp * B

    ! Reference
    X_rf = X
    call ctprfs('U', 'N', 'N', N, NRHS, AP, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 ctprfs failed")

    ! mfi
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_tprfs(AP, B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_tprfs")

    ! Transposed system
    X = B
    call ctptrs('U', 'C', 'N', N, NRHS, AP, X, N, info)
    call assert(info == 0, "tptrs failed (trans)")
    X = X + 0.01_wp * B
    X_rf = X
    call ctprfs('U', 'C', 'N', N, NRHS, AP, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 ctprfs failed (trans)")
    call mfi_tprfs(AP, B, X, FERR, BERR, trans='C', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_tprfs (trans)")

    ! Unit diagonal
    X = B
    call ctptrs('U', 'N', 'U', N, NRHS, AP, X, N, info)
    call assert(info == 0, "tptrs failed (unit diagonal)")
    X = X + 0.01_wp * B
    X_rf = X
    call ctprfs('U', 'N', 'U', N, NRHS, AP, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 ctprfs failed (unit diagonal)")
    call mfi_tprfs(AP, B, X, FERR, BERR, diag='U', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_tprfs (unit diagonal)")

    ! Lower triangle
    A = 0.0_wp
    do j = 1, N
        A(j,j) = real(j + 2, wp)
        do i = j+1, N
            A(i,j) = 0.5_wp * real(i - j, wp)
        end do
    end do
    call ctrttp('L', N, A, N, AP, info)
    call assert(info == 0, "trttp failed (lower)")
    X = B
    call ctptrs('L', 'N', 'N', N, NRHS, AP, X, N, info)
    call assert(info == 0, "tptrs failed (lower)")
    X = X + 0.01_wp * B
    X_rf = X
    call ctprfs('L', 'N', 'N', N, NRHS, AP, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 ctprfs failed (lower)")
    AP0 = AP
    B0 = B
    X0 = X
    call mfi_tprfs(AP, B, X, FERR, BERR, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_tprfs (lower)")
    call assert(all(AP == AP0) .and. all(B == B0) .and. all(X == X0), &
        "ap, b or x modified by mfi_tprfs")

    ! n = 0
    call mfi_tprfs(AP(1:0), B(1:0,1:0), X(1:0,1:0), FERR(1:0), BERR(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_tprfs")

    ! Error paths
    call mfi_tprfs(AP(1:NP-1), B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ap not rejected by mfi_tprfs")
    call mfi_tprfs(AP, B, X(1:N-1,:), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_tprfs")
    call mfi_tprfs(AP, B, X, FERR(1:1), BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_tprfs")
    call mfi_tprfs(AP, B, X, FERR, BERR(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short berr not rejected by mfi_tprfs")
    call mfi_tprfs(AP, B, X, FERR, BERR, diag='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid diag not rejected by mfi_tprfs")
    call mfi_tprfs(AP, B, X, FERR, BERR, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_tprfs")
    call mfi_tprfs(AP, B, X, FERR, BERR, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_tprfs")

    call mfi_force_cpu()
end subroutine
subroutine test_ztprfs_gpu
    use f77_lapack, only: ztprfs, ztrttp, ztptrs
    use mfi_blas
    use mfi_lapack, only: mfi_tprfs

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2, NP = N*(N+1)/2
    complex(REAL64) :: A(N,N), AP(NP), B(N,NRHS), X(N,NRHS), X_rf(N,NRHS)
    complex(REAL64) :: AP0(NP), B0(N,NRHS), X0(N,NRHS)
    real(REAL64) :: FERR_rf(NRHS), BERR_rf(NRHS), FERR(NRHS), BERR(NRHS)
    complex(REAL64) :: work_rf(3*N)
    real(REAL64) :: rwork_rf(N)
    real(REAL64) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Upper triangular matrix, packed
    A = 0.0_wp
    do j = 1, N
        A(j,j) = real(j + 2, wp)
        do i = 1, j-1
            A(i,j) = 0.5_wp * real(i - j, wp)
        end do
    end do
    A(1,3) = cmplx(0.5_wp, 0.25_wp, wp)
    call ztrttp('U', N, A, N, AP, info)
    call assert(info == 0, "trttp failed")
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i + j, wp) - 1.0_wp
        end do
    end do

    ! Perturbed initial solution (f77 ?tptrs is covered elsewhere)
    X = B
    call ztptrs('U', 'N', 'N', N, NRHS, AP, X, N, info)
    call assert(info == 0, "tptrs failed")
    X = X + 0.01_wp * B

    ! Reference
    X_rf = X
    call ztprfs('U', 'N', 'N', N, NRHS, AP, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 ztprfs failed")

    ! mfi
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_tprfs(AP, B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_tprfs")

    ! Transposed system
    X = B
    call ztptrs('U', 'C', 'N', N, NRHS, AP, X, N, info)
    call assert(info == 0, "tptrs failed (trans)")
    X = X + 0.01_wp * B
    X_rf = X
    call ztprfs('U', 'C', 'N', N, NRHS, AP, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 ztprfs failed (trans)")
    call mfi_tprfs(AP, B, X, FERR, BERR, trans='C', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_tprfs (trans)")

    ! Unit diagonal
    X = B
    call ztptrs('U', 'N', 'U', N, NRHS, AP, X, N, info)
    call assert(info == 0, "tptrs failed (unit diagonal)")
    X = X + 0.01_wp * B
    X_rf = X
    call ztprfs('U', 'N', 'U', N, NRHS, AP, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 ztprfs failed (unit diagonal)")
    call mfi_tprfs(AP, B, X, FERR, BERR, diag='U', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_tprfs (unit diagonal)")

    ! Lower triangle
    A = 0.0_wp
    do j = 1, N
        A(j,j) = real(j + 2, wp)
        do i = j+1, N
            A(i,j) = 0.5_wp * real(i - j, wp)
        end do
    end do
    call ztrttp('L', N, A, N, AP, info)
    call assert(info == 0, "trttp failed (lower)")
    X = B
    call ztptrs('L', 'N', 'N', N, NRHS, AP, X, N, info)
    call assert(info == 0, "tptrs failed (lower)")
    X = X + 0.01_wp * B
    X_rf = X
    call ztprfs('L', 'N', 'N', N, NRHS, AP, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 ztprfs failed (lower)")
    AP0 = AP
    B0 = B
    X0 = X
    call mfi_tprfs(AP, B, X, FERR, BERR, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_tprfs (lower)")
    call assert(all(AP == AP0) .and. all(B == B0) .and. all(X == X0), &
        "ap, b or x modified by mfi_tprfs")

    ! n = 0
    call mfi_tprfs(AP(1:0), B(1:0,1:0), X(1:0,1:0), FERR(1:0), BERR(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_tprfs")

    ! Error paths
    call mfi_tprfs(AP(1:NP-1), B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ap not rejected by mfi_tprfs")
    call mfi_tprfs(AP, B, X(1:N-1,:), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_tprfs")
    call mfi_tprfs(AP, B, X, FERR(1:1), BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_tprfs")
    call mfi_tprfs(AP, B, X, FERR, BERR(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short berr not rejected by mfi_tprfs")
    call mfi_tprfs(AP, B, X, FERR, BERR, diag='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid diag not rejected by mfi_tprfs")
    call mfi_tprfs(AP, B, X, FERR, BERR, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_tprfs")
    call mfi_tprfs(AP, B, X, FERR, BERR, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_tprfs")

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


