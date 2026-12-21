  program test_gbrfs_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sgbrfs, dgbrfs, cgbrfs, zgbrfs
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
 call test_sgbrfs_gpu 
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
        "testing [31ms[0m mfi_gbrfs ([32mGPU[0m) against [31msgbrfs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dgbrfs_gpu 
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
        "testing [32md[0m mfi_gbrfs ([32mGPU[0m) against [32mdgbrfs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cgbrfs_gpu 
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
        "testing [34mc[0m mfi_gbrfs ([32mGPU[0m) against [34mcgbrfs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zgbrfs_gpu 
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
        "testing [33mz[0m mfi_gbrfs ([32mGPU[0m) against [33mzgbrfs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sgbrfs_gpu
    use f77_lapack, only: sgbrfs, sgbtrf, sgbtrs
    use mfi_blas
    use mfi_lapack, only: mfi_gbrfs

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 5, NRHS = 2, KL = 1, KU = 1
    integer, parameter :: LDAB = KL+KU+1, LDAFB = 2*KL+KU+1
    real(REAL32) :: AB(LDAB,N), AFB(LDAFB,N), B(N,NRHS)
    real(REAL32) :: AB0(LDAB,N), AFB0(LDAFB,N), B0(N,NRHS)
    real(REAL32) :: X(N,NRHS), X_rf(N,NRHS), X_mfi(N,NRHS)
    real(REAL32) :: FERR_rf(NRHS), BERR_rf(NRHS), FERR(NRHS), BERR(NRHS)
    real(REAL32) :: work_rf(3*N)
    integer :: iwork_rf(N)
    integer :: IPIV(N), IPIV0(N)
    real(REAL32) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Tridiagonal band matrix with large subdiagonal entries (forces pivoting)
    AB = 0.0_wp
    do j = 1, N
        AB(KU+1, j) = 3.0_wp
        if (j < N) AB(KU, j+1) = 1.0_wp
        if (j < N) AB(KU+2, j) = 4.0_wp
    end do
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i - 2*j, wp) + 0.5_wp
        end do
    end do

    ! LU factorization and a perturbed initial solution (f77, covered elsewhere)
    AFB = 0.0_wp
    AFB(KL+1:KL+LDAB,:) = AB
    call sgbtrf(N, N, KL, KU, AFB, LDAFB, IPIV, info)
    call assert(info == 0, "gbtrf failed")
    X = B
    call sgbtrs('N', N, KL, KU, NRHS, AFB, LDAFB, IPIV, X, N, info)
    call assert(info == 0, "gbtrs failed")
    X = X + 0.01_wp * B

    ! Reference
    X_rf = X
    call sgbrfs('N', N, KL, KU, NRHS, AB, LDAB, AFB, LDAFB, IPIV, B, N, X_rf, N, &
                 FERR_rf, BERR_rf, work_rf, iwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 sgbrfs failed")

    ! mfi
    X_mfi = X
    AB0 = AB
    AFB0 = AFB
    B0 = B
    IPIV0 = IPIV
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_gbrfs(AB, AFB, B, X_mfi, IPIV, FERR, BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X_mfi - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_gbrfs")
    call assert(all(AB == AB0) .and. all(AFB == AFB0) .and. all(B == B0) .and. &
        all(IPIV == IPIV0), "ab, afb, b or ipiv modified by mfi_gbrfs")

    ! Explicit kl/ku
    X_mfi = X
    call mfi_gbrfs(AB, AFB, B, X_mfi, IPIV, FERR, BERR, kl=KL, ku=KU, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(X_mfi - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_gbrfs (explicit kl/ku)")

    ! Transposed system
    X = B
    call sgbtrs('T', N, KL, KU, NRHS, AFB, LDAFB, IPIV, X, N, info)
    call assert(info == 0, "gbtrs failed (trans)")
    X = X + 0.01_wp * B
    X_rf = X
    call sgbrfs('T', N, KL, KU, NRHS, AB, LDAB, AFB, LDAFB, IPIV, B, N, X_rf, N, &
                 FERR_rf, BERR_rf, work_rf, iwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 sgbrfs failed (trans)")
    X_mfi = X
    call mfi_gbrfs(AB, AFB, B, X_mfi, IPIV, FERR, BERR, trans='T', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X_mfi - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_gbrfs (trans)")

    ! n = 0
    call mfi_gbrfs(AB(1:LDAB,1:0), AFB(1:LDAFB,1:0), B(1:0,1:0), X_mfi(1:0,1:0), &
        IPIV(1:0), FERR(1:0), BERR(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_gbrfs")

    ! Error paths
    X_mfi = X
    call mfi_gbrfs(AB, AFB(1:LDAFB-1,:), B, X_mfi, IPIV, FERR, BERR, kl=KL, ku=KU, info=info_mfi)
    call assert(info_mfi == -1001, "short afb not rejected by mfi_gbrfs")
    call mfi_gbrfs(AB, AFB, B, X_mfi, IPIV(1:N-1), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_gbrfs")
    call mfi_gbrfs(AB, AFB, B, X_mfi, IPIV, FERR(1:1), BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_gbrfs")
    call mfi_gbrfs(AB, AFB, B, X_mfi, IPIV, FERR, BERR, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_gbrfs")
    call mfi_gbrfs(AB(1:LDAB-1,:), AFB, B, X_mfi, IPIV, FERR, BERR, kl=KL, ku=KU, info=info_mfi)
    call assert(info_mfi == -1001, "short ab not rejected by mfi_gbrfs")
    call mfi_gbrfs(AB, AFB, B, X_mfi, IPIV, FERR, BERR(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short berr not rejected by mfi_gbrfs")

    call mfi_force_cpu()
end subroutine
subroutine test_dgbrfs_gpu
    use f77_lapack, only: dgbrfs, dgbtrf, dgbtrs
    use mfi_blas
    use mfi_lapack, only: mfi_gbrfs

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 5, NRHS = 2, KL = 1, KU = 1
    integer, parameter :: LDAB = KL+KU+1, LDAFB = 2*KL+KU+1
    real(REAL64) :: AB(LDAB,N), AFB(LDAFB,N), B(N,NRHS)
    real(REAL64) :: AB0(LDAB,N), AFB0(LDAFB,N), B0(N,NRHS)
    real(REAL64) :: X(N,NRHS), X_rf(N,NRHS), X_mfi(N,NRHS)
    real(REAL64) :: FERR_rf(NRHS), BERR_rf(NRHS), FERR(NRHS), BERR(NRHS)
    real(REAL64) :: work_rf(3*N)
    integer :: iwork_rf(N)
    integer :: IPIV(N), IPIV0(N)
    real(REAL64) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Tridiagonal band matrix with large subdiagonal entries (forces pivoting)
    AB = 0.0_wp
    do j = 1, N
        AB(KU+1, j) = 3.0_wp
        if (j < N) AB(KU, j+1) = 1.0_wp
        if (j < N) AB(KU+2, j) = 4.0_wp
    end do
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i - 2*j, wp) + 0.5_wp
        end do
    end do

    ! LU factorization and a perturbed initial solution (f77, covered elsewhere)
    AFB = 0.0_wp
    AFB(KL+1:KL+LDAB,:) = AB
    call dgbtrf(N, N, KL, KU, AFB, LDAFB, IPIV, info)
    call assert(info == 0, "gbtrf failed")
    X = B
    call dgbtrs('N', N, KL, KU, NRHS, AFB, LDAFB, IPIV, X, N, info)
    call assert(info == 0, "gbtrs failed")
    X = X + 0.01_wp * B

    ! Reference
    X_rf = X
    call dgbrfs('N', N, KL, KU, NRHS, AB, LDAB, AFB, LDAFB, IPIV, B, N, X_rf, N, &
                 FERR_rf, BERR_rf, work_rf, iwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 dgbrfs failed")

    ! mfi
    X_mfi = X
    AB0 = AB
    AFB0 = AFB
    B0 = B
    IPIV0 = IPIV
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_gbrfs(AB, AFB, B, X_mfi, IPIV, FERR, BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X_mfi - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_gbrfs")
    call assert(all(AB == AB0) .and. all(AFB == AFB0) .and. all(B == B0) .and. &
        all(IPIV == IPIV0), "ab, afb, b or ipiv modified by mfi_gbrfs")

    ! Explicit kl/ku
    X_mfi = X
    call mfi_gbrfs(AB, AFB, B, X_mfi, IPIV, FERR, BERR, kl=KL, ku=KU, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(X_mfi - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_gbrfs (explicit kl/ku)")

    ! Transposed system
    X = B
    call dgbtrs('T', N, KL, KU, NRHS, AFB, LDAFB, IPIV, X, N, info)
    call assert(info == 0, "gbtrs failed (trans)")
    X = X + 0.01_wp * B
    X_rf = X
    call dgbrfs('T', N, KL, KU, NRHS, AB, LDAB, AFB, LDAFB, IPIV, B, N, X_rf, N, &
                 FERR_rf, BERR_rf, work_rf, iwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 dgbrfs failed (trans)")
    X_mfi = X
    call mfi_gbrfs(AB, AFB, B, X_mfi, IPIV, FERR, BERR, trans='T', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X_mfi - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_gbrfs (trans)")

    ! n = 0
    call mfi_gbrfs(AB(1:LDAB,1:0), AFB(1:LDAFB,1:0), B(1:0,1:0), X_mfi(1:0,1:0), &
        IPIV(1:0), FERR(1:0), BERR(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_gbrfs")

    ! Error paths
    X_mfi = X
    call mfi_gbrfs(AB, AFB(1:LDAFB-1,:), B, X_mfi, IPIV, FERR, BERR, kl=KL, ku=KU, info=info_mfi)
    call assert(info_mfi == -1001, "short afb not rejected by mfi_gbrfs")
    call mfi_gbrfs(AB, AFB, B, X_mfi, IPIV(1:N-1), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_gbrfs")
    call mfi_gbrfs(AB, AFB, B, X_mfi, IPIV, FERR(1:1), BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_gbrfs")
    call mfi_gbrfs(AB, AFB, B, X_mfi, IPIV, FERR, BERR, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_gbrfs")
    call mfi_gbrfs(AB(1:LDAB-1,:), AFB, B, X_mfi, IPIV, FERR, BERR, kl=KL, ku=KU, info=info_mfi)
    call assert(info_mfi == -1001, "short ab not rejected by mfi_gbrfs")
    call mfi_gbrfs(AB, AFB, B, X_mfi, IPIV, FERR, BERR(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short berr not rejected by mfi_gbrfs")

    call mfi_force_cpu()
end subroutine
subroutine test_cgbrfs_gpu
    use f77_lapack, only: cgbrfs, cgbtrf, cgbtrs
    use mfi_blas
    use mfi_lapack, only: mfi_gbrfs

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 5, NRHS = 2, KL = 1, KU = 1
    integer, parameter :: LDAB = KL+KU+1, LDAFB = 2*KL+KU+1
    complex(REAL32) :: AB(LDAB,N), AFB(LDAFB,N), B(N,NRHS)
    complex(REAL32) :: AB0(LDAB,N), AFB0(LDAFB,N), B0(N,NRHS)
    complex(REAL32) :: X(N,NRHS), X_rf(N,NRHS), X_mfi(N,NRHS)
    real(REAL32) :: FERR_rf(NRHS), BERR_rf(NRHS), FERR(NRHS), BERR(NRHS)
    complex(REAL32) :: work_rf(3*N)
    real(REAL32) :: rwork_rf(N)
    integer :: IPIV(N), IPIV0(N)
    real(REAL32) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Tridiagonal band matrix with large subdiagonal entries (forces pivoting)
    AB = 0.0_wp
    do j = 1, N
        AB(KU+1, j) = 3.0_wp
        if (j < N) AB(KU, j+1) = 1.0_wp
        if (j < N) AB(KU+2, j) = 4.0_wp
    end do
    do j = 1, N-1
        AB(KU, j+1) = cmplx(1.0_wp, 0.5_wp, wp)
        AB(KU+2, j) = cmplx(-0.5_wp, 0.25_wp, wp)
    end do
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i - 2*j, wp) + 0.5_wp
        end do
    end do

    ! LU factorization and a perturbed initial solution (f77, covered elsewhere)
    AFB = 0.0_wp
    AFB(KL+1:KL+LDAB,:) = AB
    call cgbtrf(N, N, KL, KU, AFB, LDAFB, IPIV, info)
    call assert(info == 0, "gbtrf failed")
    X = B
    call cgbtrs('N', N, KL, KU, NRHS, AFB, LDAFB, IPIV, X, N, info)
    call assert(info == 0, "gbtrs failed")
    X = X + 0.01_wp * B

    ! Reference
    X_rf = X
    call cgbrfs('N', N, KL, KU, NRHS, AB, LDAB, AFB, LDAFB, IPIV, B, N, X_rf, N, &
                 FERR_rf, BERR_rf, work_rf, rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 cgbrfs failed")

    ! mfi
    X_mfi = X
    AB0 = AB
    AFB0 = AFB
    B0 = B
    IPIV0 = IPIV
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_gbrfs(AB, AFB, B, X_mfi, IPIV, FERR, BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X_mfi - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_gbrfs")
    call assert(all(AB == AB0) .and. all(AFB == AFB0) .and. all(B == B0) .and. &
        all(IPIV == IPIV0), "ab, afb, b or ipiv modified by mfi_gbrfs")

    ! Explicit kl/ku
    X_mfi = X
    call mfi_gbrfs(AB, AFB, B, X_mfi, IPIV, FERR, BERR, kl=KL, ku=KU, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(X_mfi - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_gbrfs (explicit kl/ku)")

    ! Transposed system
    X = B
    call cgbtrs('C', N, KL, KU, NRHS, AFB, LDAFB, IPIV, X, N, info)
    call assert(info == 0, "gbtrs failed (trans)")
    X = X + 0.01_wp * B
    X_rf = X
    call cgbrfs('C', N, KL, KU, NRHS, AB, LDAB, AFB, LDAFB, IPIV, B, N, X_rf, N, &
                 FERR_rf, BERR_rf, work_rf, rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 cgbrfs failed (trans)")
    X_mfi = X
    call mfi_gbrfs(AB, AFB, B, X_mfi, IPIV, FERR, BERR, trans='C', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X_mfi - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_gbrfs (trans)")

    ! n = 0
    call mfi_gbrfs(AB(1:LDAB,1:0), AFB(1:LDAFB,1:0), B(1:0,1:0), X_mfi(1:0,1:0), &
        IPIV(1:0), FERR(1:0), BERR(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_gbrfs")

    ! Error paths
    X_mfi = X
    call mfi_gbrfs(AB, AFB(1:LDAFB-1,:), B, X_mfi, IPIV, FERR, BERR, kl=KL, ku=KU, info=info_mfi)
    call assert(info_mfi == -1001, "short afb not rejected by mfi_gbrfs")
    call mfi_gbrfs(AB, AFB, B, X_mfi, IPIV(1:N-1), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_gbrfs")
    call mfi_gbrfs(AB, AFB, B, X_mfi, IPIV, FERR(1:1), BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_gbrfs")
    call mfi_gbrfs(AB, AFB, B, X_mfi, IPIV, FERR, BERR, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_gbrfs")
    call mfi_gbrfs(AB(1:LDAB-1,:), AFB, B, X_mfi, IPIV, FERR, BERR, kl=KL, ku=KU, info=info_mfi)
    call assert(info_mfi == -1001, "short ab not rejected by mfi_gbrfs")
    call mfi_gbrfs(AB, AFB, B, X_mfi, IPIV, FERR, BERR(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short berr not rejected by mfi_gbrfs")

    call mfi_force_cpu()
end subroutine
subroutine test_zgbrfs_gpu
    use f77_lapack, only: zgbrfs, zgbtrf, zgbtrs
    use mfi_blas
    use mfi_lapack, only: mfi_gbrfs

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 5, NRHS = 2, KL = 1, KU = 1
    integer, parameter :: LDAB = KL+KU+1, LDAFB = 2*KL+KU+1
    complex(REAL64) :: AB(LDAB,N), AFB(LDAFB,N), B(N,NRHS)
    complex(REAL64) :: AB0(LDAB,N), AFB0(LDAFB,N), B0(N,NRHS)
    complex(REAL64) :: X(N,NRHS), X_rf(N,NRHS), X_mfi(N,NRHS)
    real(REAL64) :: FERR_rf(NRHS), BERR_rf(NRHS), FERR(NRHS), BERR(NRHS)
    complex(REAL64) :: work_rf(3*N)
    real(REAL64) :: rwork_rf(N)
    integer :: IPIV(N), IPIV0(N)
    real(REAL64) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Tridiagonal band matrix with large subdiagonal entries (forces pivoting)
    AB = 0.0_wp
    do j = 1, N
        AB(KU+1, j) = 3.0_wp
        if (j < N) AB(KU, j+1) = 1.0_wp
        if (j < N) AB(KU+2, j) = 4.0_wp
    end do
    do j = 1, N-1
        AB(KU, j+1) = cmplx(1.0_wp, 0.5_wp, wp)
        AB(KU+2, j) = cmplx(-0.5_wp, 0.25_wp, wp)
    end do
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i - 2*j, wp) + 0.5_wp
        end do
    end do

    ! LU factorization and a perturbed initial solution (f77, covered elsewhere)
    AFB = 0.0_wp
    AFB(KL+1:KL+LDAB,:) = AB
    call zgbtrf(N, N, KL, KU, AFB, LDAFB, IPIV, info)
    call assert(info == 0, "gbtrf failed")
    X = B
    call zgbtrs('N', N, KL, KU, NRHS, AFB, LDAFB, IPIV, X, N, info)
    call assert(info == 0, "gbtrs failed")
    X = X + 0.01_wp * B

    ! Reference
    X_rf = X
    call zgbrfs('N', N, KL, KU, NRHS, AB, LDAB, AFB, LDAFB, IPIV, B, N, X_rf, N, &
                 FERR_rf, BERR_rf, work_rf, rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 zgbrfs failed")

    ! mfi
    X_mfi = X
    AB0 = AB
    AFB0 = AFB
    B0 = B
    IPIV0 = IPIV
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_gbrfs(AB, AFB, B, X_mfi, IPIV, FERR, BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X_mfi - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_gbrfs")
    call assert(all(AB == AB0) .and. all(AFB == AFB0) .and. all(B == B0) .and. &
        all(IPIV == IPIV0), "ab, afb, b or ipiv modified by mfi_gbrfs")

    ! Explicit kl/ku
    X_mfi = X
    call mfi_gbrfs(AB, AFB, B, X_mfi, IPIV, FERR, BERR, kl=KL, ku=KU, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(X_mfi - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_gbrfs (explicit kl/ku)")

    ! Transposed system
    X = B
    call zgbtrs('C', N, KL, KU, NRHS, AFB, LDAFB, IPIV, X, N, info)
    call assert(info == 0, "gbtrs failed (trans)")
    X = X + 0.01_wp * B
    X_rf = X
    call zgbrfs('C', N, KL, KU, NRHS, AB, LDAB, AFB, LDAFB, IPIV, B, N, X_rf, N, &
                 FERR_rf, BERR_rf, work_rf, rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 zgbrfs failed (trans)")
    X_mfi = X
    call mfi_gbrfs(AB, AFB, B, X_mfi, IPIV, FERR, BERR, trans='C', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X_mfi - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_gbrfs (trans)")

    ! n = 0
    call mfi_gbrfs(AB(1:LDAB,1:0), AFB(1:LDAFB,1:0), B(1:0,1:0), X_mfi(1:0,1:0), &
        IPIV(1:0), FERR(1:0), BERR(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_gbrfs")

    ! Error paths
    X_mfi = X
    call mfi_gbrfs(AB, AFB(1:LDAFB-1,:), B, X_mfi, IPIV, FERR, BERR, kl=KL, ku=KU, info=info_mfi)
    call assert(info_mfi == -1001, "short afb not rejected by mfi_gbrfs")
    call mfi_gbrfs(AB, AFB, B, X_mfi, IPIV(1:N-1), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_gbrfs")
    call mfi_gbrfs(AB, AFB, B, X_mfi, IPIV, FERR(1:1), BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_gbrfs")
    call mfi_gbrfs(AB, AFB, B, X_mfi, IPIV, FERR, BERR, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_gbrfs")
    call mfi_gbrfs(AB(1:LDAB-1,:), AFB, B, X_mfi, IPIV, FERR, BERR, kl=KL, ku=KU, info=info_mfi)
    call assert(info_mfi == -1001, "short ab not rejected by mfi_gbrfs")
    call mfi_gbrfs(AB, AFB, B, X_mfi, IPIV, FERR, BERR(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short berr not rejected by mfi_gbrfs")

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


