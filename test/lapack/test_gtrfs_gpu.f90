  program test_gtrfs_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sgtrfs, dgtrfs, cgtrfs, zgtrfs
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
 call test_sgtrfs_gpu 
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
        "testing [31ms[0m mfi_gtrfs ([32mGPU[0m) against [31msgtrfs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dgtrfs_gpu 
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
        "testing [32md[0m mfi_gtrfs ([32mGPU[0m) against [32mdgtrfs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cgtrfs_gpu 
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
        "testing [34mc[0m mfi_gtrfs ([32mGPU[0m) against [34mcgtrfs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zgtrfs_gpu 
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
        "testing [33mz[0m mfi_gtrfs ([32mGPU[0m) against [33mzgtrfs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sgtrfs_gpu
    use f77_lapack, only: sgtrfs, sgttrf, sgttrs
    use mfi_blas
    use mfi_lapack, only: mfi_gtrfs

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 5, NRHS = 2
    real(REAL32) :: DL(N-1), D(N), DU(N-1), DL0(N-1), D0(N), DU0(N-1)
    real(REAL32) :: DU2(N-2)
    real(REAL32) :: B(N,NRHS), X(N,NRHS), X_rf(N,NRHS)
    real(REAL32) :: FERR_rf(NRHS), BERR_rf(NRHS), FERR(NRHS), BERR(NRHS)
    real(REAL32) :: work_rf(3*N)
    integer :: iwork_rf(N)
    integer :: IPIV(N)
    real(REAL32) :: B0(N,NRHS)
    real(REAL32) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Tridiagonal matrix with large subdiagonals (forces pivoting)
    do i = 1, N
        D(i) = 3.0_wp
    end do
    do i = 1, N-1
        DL(i) = 4.0_wp
        DU(i) = 1.0_wp
    end do
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i + j, wp) - 1.0_wp
        end do
    end do
    DL0 = DL
    D0 = D
    DU0 = DU

    ! Factor and initial solution (f77, covered elsewhere)
    call sgttrf(N, DL, D, DU, DU2, IPIV, info)
    call assert(info == 0, "gttrf failed")
    call assert(any(IPIV /= [(i, i=1,N)]), "the test matrix did not pivot")
    B0 = B
    X = B
    call sgttrs('N', N, NRHS, DL, D, DU, DU2, IPIV, X, N, info)
    call assert(info == 0, "gttrs failed")
    X = X + 0.01_wp * B

    ! Reference
    X_rf = X
    call sgtrfs('N', N, NRHS, DL0, D0, DU0, DL, D, DU, DU2, IPIV, B, N, X_rf, N, &
                 FERR_rf, BERR_rf, work_rf, iwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 sgtrfs failed")

    ! mfi
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_gtrfs(DL0, D0, DU0, DL, D, DU, DU2, IPIV, B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))) .and. &
        all(B == B0), "different results for mfi_gtrfs")

    ! Transposed system
    X = B
    call sgttrs('T', N, NRHS, DL, D, DU, DU2, IPIV, X, N, info)
    call assert(info == 0, "gttrs failed (trans)")
    X = X + 0.01_wp * B
    X_rf = X
    call sgtrfs('T', N, NRHS, DL0, D0, DU0, DL, D, DU, DU2, IPIV, B, N, X_rf, N, &
                 FERR_rf, BERR_rf, work_rf, iwork_rf, info)
    call assert(info == 0, "f77 sgtrfs failed (trans)")
    call mfi_gtrfs(DL0, D0, DU0, DL, D, DU, DU2, IPIV, B, X, FERR, BERR, trans='T', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))) .and. &
        all(B == B0), "different results for mfi_gtrfs (trans)")

    ! n = 0
    call mfi_gtrfs(DL0(1:0), D0(1:0), DU0(1:0), DL(1:0), D(1:0), DU(1:0), DU2(1:0), IPIV(1:0), &
        B(1:0,1:0), X(1:0,1:0), FERR(1:0), BERR(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_gtrfs")

    ! Error paths
    call mfi_gtrfs(DL0, D0, DU0, DL, D, DU, DU2, IPIV(1:N-1), B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_gtrfs")
    call mfi_gtrfs(DL0(1:N-2), D0, DU0, DL, D, DU, DU2, IPIV, B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short dl not rejected by mfi_gtrfs")
    call mfi_gtrfs(DL0, D0, DU0, DL, D, DU, DU2, IPIV, B, X(1:N-1,:), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_gtrfs")
    call mfi_gtrfs(DL0, D0, DU0, DL, D, DU, DU2, IPIV, B, X, FERR(1:1), BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_gtrfs")
    call mfi_gtrfs(DL0, D0, DU0, DL, D, DU, DU2, IPIV, B, X, FERR, BERR, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_gtrfs")

    call mfi_force_cpu()
end subroutine
subroutine test_dgtrfs_gpu
    use f77_lapack, only: dgtrfs, dgttrf, dgttrs
    use mfi_blas
    use mfi_lapack, only: mfi_gtrfs

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 5, NRHS = 2
    real(REAL64) :: DL(N-1), D(N), DU(N-1), DL0(N-1), D0(N), DU0(N-1)
    real(REAL64) :: DU2(N-2)
    real(REAL64) :: B(N,NRHS), X(N,NRHS), X_rf(N,NRHS)
    real(REAL64) :: FERR_rf(NRHS), BERR_rf(NRHS), FERR(NRHS), BERR(NRHS)
    real(REAL64) :: work_rf(3*N)
    integer :: iwork_rf(N)
    integer :: IPIV(N)
    real(REAL64) :: B0(N,NRHS)
    real(REAL64) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Tridiagonal matrix with large subdiagonals (forces pivoting)
    do i = 1, N
        D(i) = 3.0_wp
    end do
    do i = 1, N-1
        DL(i) = 4.0_wp
        DU(i) = 1.0_wp
    end do
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i + j, wp) - 1.0_wp
        end do
    end do
    DL0 = DL
    D0 = D
    DU0 = DU

    ! Factor and initial solution (f77, covered elsewhere)
    call dgttrf(N, DL, D, DU, DU2, IPIV, info)
    call assert(info == 0, "gttrf failed")
    call assert(any(IPIV /= [(i, i=1,N)]), "the test matrix did not pivot")
    B0 = B
    X = B
    call dgttrs('N', N, NRHS, DL, D, DU, DU2, IPIV, X, N, info)
    call assert(info == 0, "gttrs failed")
    X = X + 0.01_wp * B

    ! Reference
    X_rf = X
    call dgtrfs('N', N, NRHS, DL0, D0, DU0, DL, D, DU, DU2, IPIV, B, N, X_rf, N, &
                 FERR_rf, BERR_rf, work_rf, iwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 dgtrfs failed")

    ! mfi
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_gtrfs(DL0, D0, DU0, DL, D, DU, DU2, IPIV, B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))) .and. &
        all(B == B0), "different results for mfi_gtrfs")

    ! Transposed system
    X = B
    call dgttrs('T', N, NRHS, DL, D, DU, DU2, IPIV, X, N, info)
    call assert(info == 0, "gttrs failed (trans)")
    X = X + 0.01_wp * B
    X_rf = X
    call dgtrfs('T', N, NRHS, DL0, D0, DU0, DL, D, DU, DU2, IPIV, B, N, X_rf, N, &
                 FERR_rf, BERR_rf, work_rf, iwork_rf, info)
    call assert(info == 0, "f77 dgtrfs failed (trans)")
    call mfi_gtrfs(DL0, D0, DU0, DL, D, DU, DU2, IPIV, B, X, FERR, BERR, trans='T', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))) .and. &
        all(B == B0), "different results for mfi_gtrfs (trans)")

    ! n = 0
    call mfi_gtrfs(DL0(1:0), D0(1:0), DU0(1:0), DL(1:0), D(1:0), DU(1:0), DU2(1:0), IPIV(1:0), &
        B(1:0,1:0), X(1:0,1:0), FERR(1:0), BERR(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_gtrfs")

    ! Error paths
    call mfi_gtrfs(DL0, D0, DU0, DL, D, DU, DU2, IPIV(1:N-1), B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_gtrfs")
    call mfi_gtrfs(DL0(1:N-2), D0, DU0, DL, D, DU, DU2, IPIV, B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short dl not rejected by mfi_gtrfs")
    call mfi_gtrfs(DL0, D0, DU0, DL, D, DU, DU2, IPIV, B, X(1:N-1,:), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_gtrfs")
    call mfi_gtrfs(DL0, D0, DU0, DL, D, DU, DU2, IPIV, B, X, FERR(1:1), BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_gtrfs")
    call mfi_gtrfs(DL0, D0, DU0, DL, D, DU, DU2, IPIV, B, X, FERR, BERR, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_gtrfs")

    call mfi_force_cpu()
end subroutine
subroutine test_cgtrfs_gpu
    use f77_lapack, only: cgtrfs, cgttrf, cgttrs
    use mfi_blas
    use mfi_lapack, only: mfi_gtrfs

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 5, NRHS = 2
    complex(REAL32) :: DL(N-1), D(N), DU(N-1), DL0(N-1), D0(N), DU0(N-1)
    complex(REAL32) :: DU2(N-2)
    complex(REAL32) :: B(N,NRHS), X(N,NRHS), X_rf(N,NRHS)
    real(REAL32) :: FERR_rf(NRHS), BERR_rf(NRHS), FERR(NRHS), BERR(NRHS)
    complex(REAL32) :: work_rf(3*N)
    real(REAL32) :: rwork_rf(N)
    integer :: IPIV(N)
    complex(REAL32) :: B0(N,NRHS)
    real(REAL32) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Tridiagonal matrix with large subdiagonals (forces pivoting)
    do i = 1, N
        D(i) = 3.0_wp
    end do
    do i = 1, N-1
        DL(i) = 4.0_wp
        DU(i) = 1.0_wp
    end do
    DL(2) = cmplx(4.0_wp, 1.0_wp, wp)
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i + j, wp) - 1.0_wp
        end do
    end do
    DL0 = DL
    D0 = D
    DU0 = DU

    ! Factor and initial solution (f77, covered elsewhere)
    call cgttrf(N, DL, D, DU, DU2, IPIV, info)
    call assert(info == 0, "gttrf failed")
    call assert(any(IPIV /= [(i, i=1,N)]), "the test matrix did not pivot")
    B0 = B
    X = B
    call cgttrs('N', N, NRHS, DL, D, DU, DU2, IPIV, X, N, info)
    call assert(info == 0, "gttrs failed")
    X = X + 0.01_wp * B

    ! Reference
    X_rf = X
    call cgtrfs('N', N, NRHS, DL0, D0, DU0, DL, D, DU, DU2, IPIV, B, N, X_rf, N, &
                 FERR_rf, BERR_rf, work_rf, rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 cgtrfs failed")

    ! mfi
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_gtrfs(DL0, D0, DU0, DL, D, DU, DU2, IPIV, B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))) .and. &
        all(B == B0), "different results for mfi_gtrfs")

    ! Transposed system
    X = B
    call cgttrs('C', N, NRHS, DL, D, DU, DU2, IPIV, X, N, info)
    call assert(info == 0, "gttrs failed (trans)")
    X = X + 0.01_wp * B
    X_rf = X
    call cgtrfs('C', N, NRHS, DL0, D0, DU0, DL, D, DU, DU2, IPIV, B, N, X_rf, N, &
                 FERR_rf, BERR_rf, work_rf, rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 cgtrfs failed (trans)")
    call mfi_gtrfs(DL0, D0, DU0, DL, D, DU, DU2, IPIV, B, X, FERR, BERR, trans='C', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))) .and. &
        all(B == B0), "different results for mfi_gtrfs (trans)")

    ! n = 0
    call mfi_gtrfs(DL0(1:0), D0(1:0), DU0(1:0), DL(1:0), D(1:0), DU(1:0), DU2(1:0), IPIV(1:0), &
        B(1:0,1:0), X(1:0,1:0), FERR(1:0), BERR(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_gtrfs")

    ! Error paths
    call mfi_gtrfs(DL0, D0, DU0, DL, D, DU, DU2, IPIV(1:N-1), B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_gtrfs")
    call mfi_gtrfs(DL0(1:N-2), D0, DU0, DL, D, DU, DU2, IPIV, B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short dl not rejected by mfi_gtrfs")
    call mfi_gtrfs(DL0, D0, DU0, DL, D, DU, DU2, IPIV, B, X(1:N-1,:), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_gtrfs")
    call mfi_gtrfs(DL0, D0, DU0, DL, D, DU, DU2, IPIV, B, X, FERR(1:1), BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_gtrfs")
    call mfi_gtrfs(DL0, D0, DU0, DL, D, DU, DU2, IPIV, B, X, FERR, BERR, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_gtrfs")

    call mfi_force_cpu()
end subroutine
subroutine test_zgtrfs_gpu
    use f77_lapack, only: zgtrfs, zgttrf, zgttrs
    use mfi_blas
    use mfi_lapack, only: mfi_gtrfs

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 5, NRHS = 2
    complex(REAL64) :: DL(N-1), D(N), DU(N-1), DL0(N-1), D0(N), DU0(N-1)
    complex(REAL64) :: DU2(N-2)
    complex(REAL64) :: B(N,NRHS), X(N,NRHS), X_rf(N,NRHS)
    real(REAL64) :: FERR_rf(NRHS), BERR_rf(NRHS), FERR(NRHS), BERR(NRHS)
    complex(REAL64) :: work_rf(3*N)
    real(REAL64) :: rwork_rf(N)
    integer :: IPIV(N)
    complex(REAL64) :: B0(N,NRHS)
    real(REAL64) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Tridiagonal matrix with large subdiagonals (forces pivoting)
    do i = 1, N
        D(i) = 3.0_wp
    end do
    do i = 1, N-1
        DL(i) = 4.0_wp
        DU(i) = 1.0_wp
    end do
    DL(2) = cmplx(4.0_wp, 1.0_wp, wp)
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i + j, wp) - 1.0_wp
        end do
    end do
    DL0 = DL
    D0 = D
    DU0 = DU

    ! Factor and initial solution (f77, covered elsewhere)
    call zgttrf(N, DL, D, DU, DU2, IPIV, info)
    call assert(info == 0, "gttrf failed")
    call assert(any(IPIV /= [(i, i=1,N)]), "the test matrix did not pivot")
    B0 = B
    X = B
    call zgttrs('N', N, NRHS, DL, D, DU, DU2, IPIV, X, N, info)
    call assert(info == 0, "gttrs failed")
    X = X + 0.01_wp * B

    ! Reference
    X_rf = X
    call zgtrfs('N', N, NRHS, DL0, D0, DU0, DL, D, DU, DU2, IPIV, B, N, X_rf, N, &
                 FERR_rf, BERR_rf, work_rf, rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 zgtrfs failed")

    ! mfi
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_gtrfs(DL0, D0, DU0, DL, D, DU, DU2, IPIV, B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))) .and. &
        all(B == B0), "different results for mfi_gtrfs")

    ! Transposed system
    X = B
    call zgttrs('C', N, NRHS, DL, D, DU, DU2, IPIV, X, N, info)
    call assert(info == 0, "gttrs failed (trans)")
    X = X + 0.01_wp * B
    X_rf = X
    call zgtrfs('C', N, NRHS, DL0, D0, DU0, DL, D, DU, DU2, IPIV, B, N, X_rf, N, &
                 FERR_rf, BERR_rf, work_rf, rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 zgtrfs failed (trans)")
    call mfi_gtrfs(DL0, D0, DU0, DL, D, DU, DU2, IPIV, B, X, FERR, BERR, trans='C', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))) .and. &
        all(B == B0), "different results for mfi_gtrfs (trans)")

    ! n = 0
    call mfi_gtrfs(DL0(1:0), D0(1:0), DU0(1:0), DL(1:0), D(1:0), DU(1:0), DU2(1:0), IPIV(1:0), &
        B(1:0,1:0), X(1:0,1:0), FERR(1:0), BERR(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_gtrfs")

    ! Error paths
    call mfi_gtrfs(DL0, D0, DU0, DL, D, DU, DU2, IPIV(1:N-1), B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_gtrfs")
    call mfi_gtrfs(DL0(1:N-2), D0, DU0, DL, D, DU, DU2, IPIV, B, X, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short dl not rejected by mfi_gtrfs")
    call mfi_gtrfs(DL0, D0, DU0, DL, D, DU, DU2, IPIV, B, X(1:N-1,:), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_gtrfs")
    call mfi_gtrfs(DL0, D0, DU0, DL, D, DU, DU2, IPIV, B, X, FERR(1:1), BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_gtrfs")
    call mfi_gtrfs(DL0, D0, DU0, DL, D, DU, DU2, IPIV, B, X, FERR, BERR, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_gtrfs")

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


