  program test_pbrfs_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: spbrfs, dpbrfs, cpbrfs, zpbrfs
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
 call test_spbrfs_gpu 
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
        "testing [31ms[0m mfi_pbrfs ([32mGPU[0m) against [31mspbrfs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dpbrfs_gpu 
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
        "testing [32md[0m mfi_pbrfs ([32mGPU[0m) against [32mdpbrfs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cpbrfs_gpu 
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
        "testing [34mc[0m mfi_pbrfs ([32mGPU[0m) against [34mcpbrfs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zpbrfs_gpu 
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
        "testing [33mz[0m mfi_pbrfs ([32mGPU[0m) against [33mzpbrfs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_spbrfs_gpu
    use f77_lapack, only: spbrfs, spbtrf, spbtrs
    use mfi_blas
    use mfi_lapack, only: mfi_pbrfs

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, KD = 1, NRHS = 2
    real(REAL32) :: AB(KD+1,N), AFB(KD+1,N)
    real(REAL32) :: B(N,NRHS), X(N,NRHS), X_rf(N,NRHS), X_mfi(N,NRHS)
    real(REAL32) :: FERR_rf(NRHS), BERR_rf(NRHS), FERR(NRHS), BERR(NRHS)
    real(REAL32) :: work_rf(3*N)
    integer :: iwork_rf(N)
    real(REAL32) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Upper banded SPD: diagonal 4, superdiagonal 1
    AB = 0.0_wp
    AB(KD+1,:) = 4.0_wp
    AB(KD,2:N) = 1.0_wp
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i - j, wp) + 0.5_wp
        end do
    end do

    AFB = AB
    call spbtrf('U', N, KD, AFB, KD+1, info)
    call assert(info == 0, "pbtrf failed")
    X = B
    call spbtrs('U', N, KD, NRHS, AFB, KD+1, X, N, info)
    call assert(info == 0, "pbtrs failed")
    X = X + 0.01_wp * B

    X_rf = X
    call spbrfs('U', N, KD, NRHS, AB, KD+1, AFB, KD+1, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, iwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 spbrfs failed")

    X_mfi = X
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_pbrfs(AB, AFB, B, X_mfi, FERR, BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X_mfi - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_pbrfs")

    ! Lower triangle
    AB = 0.0_wp
    AB(1,:) = 4.0_wp
    AB(2,1:N-1) = 1.0_wp
    AFB = AB
    call spbtrf('L', N, KD, AFB, KD+1, info)
    call assert(info == 0, "pbtrf failed (lower)")
    X = B
    call spbtrs('L', N, KD, NRHS, AFB, KD+1, X, N, info)
    call assert(info == 0, "pbtrs failed (lower)")
    X = X + 0.01_wp * B
    X_rf = X
    call spbrfs('L', N, KD, NRHS, AB, KD+1, AFB, KD+1, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, iwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 spbrfs failed (lower)")
    X_mfi = X
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_pbrfs(AB, AFB, B, X_mfi, FERR, BERR, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X_mfi - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_pbrfs (lower)")

    ! Error paths
    X_mfi = X
    call mfi_pbrfs(AB, AFB, B, X_mfi, FERR, BERR, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_pbrfs")
    X_mfi = X
    call mfi_pbrfs(AB, AFB(1:0,:), B, X_mfi, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short afb not rejected by mfi_pbrfs")
    X_mfi = X
    call mfi_pbrfs(AB, AFB, B(1:N-1,:), X_mfi, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short b not rejected by mfi_pbrfs")
    X_mfi = X
    call mfi_pbrfs(AB, AFB, B, X_mfi(1:N-1,:), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_pbrfs")
    X_mfi = X
    call mfi_pbrfs(AB, AFB, B, X_mfi(:,1:NRHS-1), FERR(1:NRHS-1), BERR(1:NRHS-1), info=info_mfi)
    call assert(info_mfi == -1001, "short x cols not rejected by mfi_pbrfs")
    X_mfi = X
    call mfi_pbrfs(AB, AFB, B, X_mfi, FERR(1:NRHS-1), BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_pbrfs")
    X_mfi = X
    call mfi_pbrfs(AB, AFB, B, X_mfi, FERR, BERR(1:NRHS-1), info=info_mfi)
    call assert(info_mfi == -1001, "short berr not rejected by mfi_pbrfs")

    call mfi_force_cpu()
end subroutine
subroutine test_dpbrfs_gpu
    use f77_lapack, only: dpbrfs, dpbtrf, dpbtrs
    use mfi_blas
    use mfi_lapack, only: mfi_pbrfs

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, KD = 1, NRHS = 2
    real(REAL64) :: AB(KD+1,N), AFB(KD+1,N)
    real(REAL64) :: B(N,NRHS), X(N,NRHS), X_rf(N,NRHS), X_mfi(N,NRHS)
    real(REAL64) :: FERR_rf(NRHS), BERR_rf(NRHS), FERR(NRHS), BERR(NRHS)
    real(REAL64) :: work_rf(3*N)
    integer :: iwork_rf(N)
    real(REAL64) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Upper banded SPD: diagonal 4, superdiagonal 1
    AB = 0.0_wp
    AB(KD+1,:) = 4.0_wp
    AB(KD,2:N) = 1.0_wp
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i - j, wp) + 0.5_wp
        end do
    end do

    AFB = AB
    call dpbtrf('U', N, KD, AFB, KD+1, info)
    call assert(info == 0, "pbtrf failed")
    X = B
    call dpbtrs('U', N, KD, NRHS, AFB, KD+1, X, N, info)
    call assert(info == 0, "pbtrs failed")
    X = X + 0.01_wp * B

    X_rf = X
    call dpbrfs('U', N, KD, NRHS, AB, KD+1, AFB, KD+1, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, iwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 dpbrfs failed")

    X_mfi = X
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_pbrfs(AB, AFB, B, X_mfi, FERR, BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X_mfi - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_pbrfs")

    ! Lower triangle
    AB = 0.0_wp
    AB(1,:) = 4.0_wp
    AB(2,1:N-1) = 1.0_wp
    AFB = AB
    call dpbtrf('L', N, KD, AFB, KD+1, info)
    call assert(info == 0, "pbtrf failed (lower)")
    X = B
    call dpbtrs('L', N, KD, NRHS, AFB, KD+1, X, N, info)
    call assert(info == 0, "pbtrs failed (lower)")
    X = X + 0.01_wp * B
    X_rf = X
    call dpbrfs('L', N, KD, NRHS, AB, KD+1, AFB, KD+1, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, iwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 dpbrfs failed (lower)")
    X_mfi = X
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_pbrfs(AB, AFB, B, X_mfi, FERR, BERR, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X_mfi - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_pbrfs (lower)")

    ! Error paths
    X_mfi = X
    call mfi_pbrfs(AB, AFB, B, X_mfi, FERR, BERR, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_pbrfs")
    X_mfi = X
    call mfi_pbrfs(AB, AFB(1:0,:), B, X_mfi, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short afb not rejected by mfi_pbrfs")
    X_mfi = X
    call mfi_pbrfs(AB, AFB, B(1:N-1,:), X_mfi, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short b not rejected by mfi_pbrfs")
    X_mfi = X
    call mfi_pbrfs(AB, AFB, B, X_mfi(1:N-1,:), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_pbrfs")
    X_mfi = X
    call mfi_pbrfs(AB, AFB, B, X_mfi(:,1:NRHS-1), FERR(1:NRHS-1), BERR(1:NRHS-1), info=info_mfi)
    call assert(info_mfi == -1001, "short x cols not rejected by mfi_pbrfs")
    X_mfi = X
    call mfi_pbrfs(AB, AFB, B, X_mfi, FERR(1:NRHS-1), BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_pbrfs")
    X_mfi = X
    call mfi_pbrfs(AB, AFB, B, X_mfi, FERR, BERR(1:NRHS-1), info=info_mfi)
    call assert(info_mfi == -1001, "short berr not rejected by mfi_pbrfs")

    call mfi_force_cpu()
end subroutine
subroutine test_cpbrfs_gpu
    use f77_lapack, only: cpbrfs, cpbtrf, cpbtrs
    use mfi_blas
    use mfi_lapack, only: mfi_pbrfs

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, KD = 1, NRHS = 2
    complex(REAL32) :: AB(KD+1,N), AFB(KD+1,N)
    complex(REAL32) :: B(N,NRHS), X(N,NRHS), X_rf(N,NRHS), X_mfi(N,NRHS)
    real(REAL32) :: FERR_rf(NRHS), BERR_rf(NRHS), FERR(NRHS), BERR(NRHS)
    complex(REAL32) :: work_rf(3*N)
    real(REAL32) :: rwork_rf(N)
    real(REAL32) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Upper banded SPD: diagonal 4, superdiagonal 1
    AB = 0.0_wp
    AB(KD+1,:) = 4.0_wp
    AB(KD,2:N) = 1.0_wp
    AB(KD,2:N) = cmplx(1.0_wp, 0.25_wp, wp)
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i - j, wp) + 0.5_wp
        end do
    end do

    AFB = AB
    call cpbtrf('U', N, KD, AFB, KD+1, info)
    call assert(info == 0, "pbtrf failed")
    X = B
    call cpbtrs('U', N, KD, NRHS, AFB, KD+1, X, N, info)
    call assert(info == 0, "pbtrs failed")
    X = X + 0.01_wp * B

    X_rf = X
    call cpbrfs('U', N, KD, NRHS, AB, KD+1, AFB, KD+1, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 cpbrfs failed")

    X_mfi = X
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_pbrfs(AB, AFB, B, X_mfi, FERR, BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X_mfi - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_pbrfs")

    ! Lower triangle
    AB = 0.0_wp
    AB(1,:) = 4.0_wp
    AB(2,1:N-1) = 1.0_wp
    AB(2,1:N-1) = cmplx(1.0_wp, -0.25_wp, wp)
    AFB = AB
    call cpbtrf('L', N, KD, AFB, KD+1, info)
    call assert(info == 0, "pbtrf failed (lower)")
    X = B
    call cpbtrs('L', N, KD, NRHS, AFB, KD+1, X, N, info)
    call assert(info == 0, "pbtrs failed (lower)")
    X = X + 0.01_wp * B
    X_rf = X
    call cpbrfs('L', N, KD, NRHS, AB, KD+1, AFB, KD+1, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 cpbrfs failed (lower)")
    X_mfi = X
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_pbrfs(AB, AFB, B, X_mfi, FERR, BERR, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X_mfi - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_pbrfs (lower)")

    ! Error paths
    X_mfi = X
    call mfi_pbrfs(AB, AFB, B, X_mfi, FERR, BERR, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_pbrfs")
    X_mfi = X
    call mfi_pbrfs(AB, AFB(1:0,:), B, X_mfi, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short afb not rejected by mfi_pbrfs")
    X_mfi = X
    call mfi_pbrfs(AB, AFB, B(1:N-1,:), X_mfi, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short b not rejected by mfi_pbrfs")
    X_mfi = X
    call mfi_pbrfs(AB, AFB, B, X_mfi(1:N-1,:), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_pbrfs")
    X_mfi = X
    call mfi_pbrfs(AB, AFB, B, X_mfi(:,1:NRHS-1), FERR(1:NRHS-1), BERR(1:NRHS-1), info=info_mfi)
    call assert(info_mfi == -1001, "short x cols not rejected by mfi_pbrfs")
    X_mfi = X
    call mfi_pbrfs(AB, AFB, B, X_mfi, FERR(1:NRHS-1), BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_pbrfs")
    X_mfi = X
    call mfi_pbrfs(AB, AFB, B, X_mfi, FERR, BERR(1:NRHS-1), info=info_mfi)
    call assert(info_mfi == -1001, "short berr not rejected by mfi_pbrfs")

    call mfi_force_cpu()
end subroutine
subroutine test_zpbrfs_gpu
    use f77_lapack, only: zpbrfs, zpbtrf, zpbtrs
    use mfi_blas
    use mfi_lapack, only: mfi_pbrfs

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, KD = 1, NRHS = 2
    complex(REAL64) :: AB(KD+1,N), AFB(KD+1,N)
    complex(REAL64) :: B(N,NRHS), X(N,NRHS), X_rf(N,NRHS), X_mfi(N,NRHS)
    real(REAL64) :: FERR_rf(NRHS), BERR_rf(NRHS), FERR(NRHS), BERR(NRHS)
    complex(REAL64) :: work_rf(3*N)
    real(REAL64) :: rwork_rf(N)
    real(REAL64) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Upper banded SPD: diagonal 4, superdiagonal 1
    AB = 0.0_wp
    AB(KD+1,:) = 4.0_wp
    AB(KD,2:N) = 1.0_wp
    AB(KD,2:N) = cmplx(1.0_wp, 0.25_wp, wp)
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i - j, wp) + 0.5_wp
        end do
    end do

    AFB = AB
    call zpbtrf('U', N, KD, AFB, KD+1, info)
    call assert(info == 0, "pbtrf failed")
    X = B
    call zpbtrs('U', N, KD, NRHS, AFB, KD+1, X, N, info)
    call assert(info == 0, "pbtrs failed")
    X = X + 0.01_wp * B

    X_rf = X
    call zpbrfs('U', N, KD, NRHS, AB, KD+1, AFB, KD+1, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 zpbrfs failed")

    X_mfi = X
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_pbrfs(AB, AFB, B, X_mfi, FERR, BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X_mfi - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_pbrfs")

    ! Lower triangle
    AB = 0.0_wp
    AB(1,:) = 4.0_wp
    AB(2,1:N-1) = 1.0_wp
    AB(2,1:N-1) = cmplx(1.0_wp, -0.25_wp, wp)
    AFB = AB
    call zpbtrf('L', N, KD, AFB, KD+1, info)
    call assert(info == 0, "pbtrf failed (lower)")
    X = B
    call zpbtrs('L', N, KD, NRHS, AFB, KD+1, X, N, info)
    call assert(info == 0, "pbtrs failed (lower)")
    X = X + 0.01_wp * B
    X_rf = X
    call zpbrfs('L', N, KD, NRHS, AB, KD+1, AFB, KD+1, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 zpbrfs failed (lower)")
    X_mfi = X
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_pbrfs(AB, AFB, B, X_mfi, FERR, BERR, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X_mfi - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_pbrfs (lower)")

    ! Error paths
    X_mfi = X
    call mfi_pbrfs(AB, AFB, B, X_mfi, FERR, BERR, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_pbrfs")
    X_mfi = X
    call mfi_pbrfs(AB, AFB(1:0,:), B, X_mfi, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short afb not rejected by mfi_pbrfs")
    X_mfi = X
    call mfi_pbrfs(AB, AFB, B(1:N-1,:), X_mfi, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short b not rejected by mfi_pbrfs")
    X_mfi = X
    call mfi_pbrfs(AB, AFB, B, X_mfi(1:N-1,:), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_pbrfs")
    X_mfi = X
    call mfi_pbrfs(AB, AFB, B, X_mfi(:,1:NRHS-1), FERR(1:NRHS-1), BERR(1:NRHS-1), info=info_mfi)
    call assert(info_mfi == -1001, "short x cols not rejected by mfi_pbrfs")
    X_mfi = X
    call mfi_pbrfs(AB, AFB, B, X_mfi, FERR(1:NRHS-1), BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_pbrfs")
    X_mfi = X
    call mfi_pbrfs(AB, AFB, B, X_mfi, FERR, BERR(1:NRHS-1), info=info_mfi)
    call assert(info_mfi == -1001, "short berr not rejected by mfi_pbrfs")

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


