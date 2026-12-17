  program test_ptsvx_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sptsvx, dptsvx, cptsvx, zptsvx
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
 call test_sptsvx_gpu 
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
        "testing [31ms[0m mfi_ptsvx ([32mGPU[0m) against [31msptsvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dptsvx_gpu 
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
        "testing [32md[0m mfi_ptsvx ([32mGPU[0m) against [32mdptsvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cptsvx_gpu 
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
        "testing [34mc[0m mfi_ptsvx ([32mGPU[0m) against [34mcptsvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zptsvx_gpu 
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
        "testing [33mz[0m mfi_ptsvx ([32mGPU[0m) against [33mzptsvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sptsvx_gpu
    use f77_lapack, only: sptsvx, f77_ptsvx
    use mfi_blas
    use mfi_lapack, only: mfi_ptsvx, mfi_sptsvx

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2
    real(REAL32) :: D(N), DF(N), DF_rf(N), DF_mfi(N)
    real(REAL32) :: E(N-1), EF(N-1), EF_rf(N-1), EF_mfi(N-1)
    real(REAL32) :: B(N,NRHS), X(N,NRHS), X_rf(N,NRHS)
    real(REAL32) :: FERR(NRHS), BERR(NRHS), FERR_rf(NRHS), BERR_rf(NRHS)
    real(REAL32) :: RCOND_rf, RCOND_mfi, tol
    real(REAL32) :: work(2*N)
    integer :: i, j, info_rf, info_mfi

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Positive definite tridiagonal matrix and two right-hand sides
    D = 4.0_wp
    E = -1.0_wp
    B = 0.0_wp
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i + j, wp)
        end do
    end do

    ! Reference: f77 driver, fact = 'N'
    call sptsvx('N', N, NRHS, D, E, DF, EF, B, N, X, N, RCOND_rf, &
                 FERR_rf, BERR_rf, work, info_rf)
    call assert(info_rf == 0, "f77 sptsvx failed")
    X_rf = X
    DF_rf = DF
    EF_rf = EF

    ! mfi short form
    X = 0.0_wp
    call mfi_sptsvx(D, E, B, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_sptsvx")

    ! mfi full form, fact = 'N'
    X = 0.0_wp
    DF_mfi = 0.0_wp
    EF_mfi = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    call mfi_ptsvx(D, E, B, X, RCOND_mfi, fact='N', df=DF_mfi, ef=EF_mfi, &
                 ferr=FERR, berr=BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(DF_mfi - DF_rf) <= tol * max(1.0_wp, maxval(abs(DF_rf)))) .and. &
        all(abs(EF_mfi - EF_rf) <= tol * max(1.0_wp, maxval(abs(EF_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_ptsvx")

    ! Reuse the factorization, fact = 'F'
    call sptsvx('F', N, NRHS, D, E, DF_rf, EF_rf, B, N, X, N, RCOND_rf, &
                 FERR_rf, BERR_rf, work, info_rf)
    call assert(info_rf == 0, "f77 sptsvx failed (fact = 'F')")
    X_rf = X

    X = 0.0_wp
    call mfi_ptsvx(D, E, B, X, RCOND_mfi, fact='F', df=DF_rf, ef=EF_rf, &
                 info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_ptsvx (fact = 'F')")

    ! Error paths
    X = 0.0_wp
    call mfi_sptsvx(-D, E, B, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi > 0 .and. RCOND_mfi == 0.0_wp, &
        "non positive definite matrix not reported by mfi_sptsvx")

    call mfi_ptsvx(D, E, B, X, RCOND_mfi, fact='F', info=info_mfi)
    call assert(info_mfi == -1001, "missing df/ef not rejected by mfi_ptsvx")

    call mfi_ptsvx(D, E, B, X(1:1,1:1), RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_ptsvx")

    call mfi_ptsvx(D, E(1:1), B, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short e not rejected by mfi_ptsvx")

    call mfi_ptsvx(D, E, B, X, RCOND_mfi, fact='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid fact not rejected by mfi_ptsvx")

    call mfi_ptsvx(D, E, B(1:N-1,:), X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short b not rejected by mfi_ptsvx")

    call mfi_ptsvx(D, E, B, X, RCOND_mfi, df=DF_mfi(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short df not rejected by mfi_ptsvx")

    call mfi_ptsvx(D, E, B, X, RCOND_mfi, ef=EF_mfi(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ef not rejected by mfi_ptsvx")

    call mfi_ptsvx(D, E, B, X, RCOND_mfi, ferr=FERR(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_ptsvx")

    call mfi_force_cpu()
end subroutine
subroutine test_dptsvx_gpu
    use f77_lapack, only: dptsvx, f77_ptsvx
    use mfi_blas
    use mfi_lapack, only: mfi_ptsvx, mfi_dptsvx

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2
    real(REAL64) :: D(N), DF(N), DF_rf(N), DF_mfi(N)
    real(REAL64) :: E(N-1), EF(N-1), EF_rf(N-1), EF_mfi(N-1)
    real(REAL64) :: B(N,NRHS), X(N,NRHS), X_rf(N,NRHS)
    real(REAL64) :: FERR(NRHS), BERR(NRHS), FERR_rf(NRHS), BERR_rf(NRHS)
    real(REAL64) :: RCOND_rf, RCOND_mfi, tol
    real(REAL64) :: work(2*N)
    integer :: i, j, info_rf, info_mfi

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Positive definite tridiagonal matrix and two right-hand sides
    D = 4.0_wp
    E = -1.0_wp
    B = 0.0_wp
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i + j, wp)
        end do
    end do

    ! Reference: f77 driver, fact = 'N'
    call dptsvx('N', N, NRHS, D, E, DF, EF, B, N, X, N, RCOND_rf, &
                 FERR_rf, BERR_rf, work, info_rf)
    call assert(info_rf == 0, "f77 dptsvx failed")
    X_rf = X
    DF_rf = DF
    EF_rf = EF

    ! mfi short form
    X = 0.0_wp
    call mfi_dptsvx(D, E, B, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_dptsvx")

    ! mfi full form, fact = 'N'
    X = 0.0_wp
    DF_mfi = 0.0_wp
    EF_mfi = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    call mfi_ptsvx(D, E, B, X, RCOND_mfi, fact='N', df=DF_mfi, ef=EF_mfi, &
                 ferr=FERR, berr=BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(DF_mfi - DF_rf) <= tol * max(1.0_wp, maxval(abs(DF_rf)))) .and. &
        all(abs(EF_mfi - EF_rf) <= tol * max(1.0_wp, maxval(abs(EF_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_ptsvx")

    ! Reuse the factorization, fact = 'F'
    call dptsvx('F', N, NRHS, D, E, DF_rf, EF_rf, B, N, X, N, RCOND_rf, &
                 FERR_rf, BERR_rf, work, info_rf)
    call assert(info_rf == 0, "f77 dptsvx failed (fact = 'F')")
    X_rf = X

    X = 0.0_wp
    call mfi_ptsvx(D, E, B, X, RCOND_mfi, fact='F', df=DF_rf, ef=EF_rf, &
                 info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_ptsvx (fact = 'F')")

    ! Error paths
    X = 0.0_wp
    call mfi_dptsvx(-D, E, B, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi > 0 .and. RCOND_mfi == 0.0_wp, &
        "non positive definite matrix not reported by mfi_dptsvx")

    call mfi_ptsvx(D, E, B, X, RCOND_mfi, fact='F', info=info_mfi)
    call assert(info_mfi == -1001, "missing df/ef not rejected by mfi_ptsvx")

    call mfi_ptsvx(D, E, B, X(1:1,1:1), RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_ptsvx")

    call mfi_ptsvx(D, E(1:1), B, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short e not rejected by mfi_ptsvx")

    call mfi_ptsvx(D, E, B, X, RCOND_mfi, fact='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid fact not rejected by mfi_ptsvx")

    call mfi_ptsvx(D, E, B(1:N-1,:), X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short b not rejected by mfi_ptsvx")

    call mfi_ptsvx(D, E, B, X, RCOND_mfi, df=DF_mfi(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short df not rejected by mfi_ptsvx")

    call mfi_ptsvx(D, E, B, X, RCOND_mfi, ef=EF_mfi(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ef not rejected by mfi_ptsvx")

    call mfi_ptsvx(D, E, B, X, RCOND_mfi, ferr=FERR(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_ptsvx")

    call mfi_force_cpu()
end subroutine
subroutine test_cptsvx_gpu
    use f77_lapack, only: cptsvx, f77_ptsvx
    use mfi_blas
    use mfi_lapack, only: mfi_ptsvx, mfi_cptsvx

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2
    real(REAL32) :: D(N), DF(N), DF_rf(N), DF_mfi(N)
    complex(REAL32) :: E(N-1), EF(N-1), EF_rf(N-1), EF_mfi(N-1)
    complex(REAL32) :: B(N,NRHS), X(N,NRHS), X_rf(N,NRHS)
    real(REAL32) :: FERR(NRHS), BERR(NRHS), FERR_rf(NRHS), BERR_rf(NRHS)
    real(REAL32) :: RCOND_rf, RCOND_mfi, tol
    complex(REAL32) :: work(N)
    real(REAL32) :: rwork(N)
    integer :: i, j, info_rf, info_mfi

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Positive definite tridiagonal matrix and two right-hand sides
    D = 4.0_wp
    E = -1.0_wp
    E = cmplx(-1.0_wp, 0.5_wp, wp)
    B = 0.0_wp
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = cmplx(real(i + j, wp), real(i - j, wp), wp)
        end do
    end do

    ! Reference: f77 driver, fact = 'N'
    call cptsvx('N', N, NRHS, D, E, DF, EF, B, N, X, N, RCOND_rf, &
                 FERR_rf, BERR_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 cptsvx failed")
    X_rf = X
    DF_rf = DF
    EF_rf = EF

    ! mfi short form
    X = 0.0_wp
    call mfi_cptsvx(D, E, B, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_cptsvx")

    ! mfi full form, fact = 'N'
    X = 0.0_wp
    DF_mfi = 0.0_wp
    EF_mfi = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    call mfi_ptsvx(D, E, B, X, RCOND_mfi, fact='N', df=DF_mfi, ef=EF_mfi, &
                 ferr=FERR, berr=BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(DF_mfi - DF_rf) <= tol * max(1.0_wp, maxval(abs(DF_rf)))) .and. &
        all(abs(EF_mfi - EF_rf) <= tol * max(1.0_wp, maxval(abs(EF_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_ptsvx")

    ! Reuse the factorization, fact = 'F'
    call cptsvx('F', N, NRHS, D, E, DF_rf, EF_rf, B, N, X, N, RCOND_rf, &
                 FERR_rf, BERR_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 cptsvx failed (fact = 'F')")
    X_rf = X

    X = 0.0_wp
    call mfi_ptsvx(D, E, B, X, RCOND_mfi, fact='F', df=DF_rf, ef=EF_rf, &
                 info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_ptsvx (fact = 'F')")

    ! Error paths
    X = 0.0_wp
    call mfi_cptsvx(-D, E, B, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi > 0 .and. RCOND_mfi == 0.0_wp, &
        "non positive definite matrix not reported by mfi_cptsvx")

    call mfi_ptsvx(D, E, B, X, RCOND_mfi, fact='F', info=info_mfi)
    call assert(info_mfi == -1001, "missing df/ef not rejected by mfi_ptsvx")

    call mfi_ptsvx(D, E, B, X(1:1,1:1), RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_ptsvx")

    call mfi_ptsvx(D, E(1:1), B, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short e not rejected by mfi_ptsvx")

    call mfi_ptsvx(D, E, B, X, RCOND_mfi, fact='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid fact not rejected by mfi_ptsvx")

    call mfi_ptsvx(D, E, B(1:N-1,:), X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short b not rejected by mfi_ptsvx")

    call mfi_ptsvx(D, E, B, X, RCOND_mfi, df=DF_mfi(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short df not rejected by mfi_ptsvx")

    call mfi_ptsvx(D, E, B, X, RCOND_mfi, ef=EF_mfi(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ef not rejected by mfi_ptsvx")

    call mfi_ptsvx(D, E, B, X, RCOND_mfi, ferr=FERR(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_ptsvx")

    call mfi_force_cpu()
end subroutine
subroutine test_zptsvx_gpu
    use f77_lapack, only: zptsvx, f77_ptsvx
    use mfi_blas
    use mfi_lapack, only: mfi_ptsvx, mfi_zptsvx

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2
    real(REAL64) :: D(N), DF(N), DF_rf(N), DF_mfi(N)
    complex(REAL64) :: E(N-1), EF(N-1), EF_rf(N-1), EF_mfi(N-1)
    complex(REAL64) :: B(N,NRHS), X(N,NRHS), X_rf(N,NRHS)
    real(REAL64) :: FERR(NRHS), BERR(NRHS), FERR_rf(NRHS), BERR_rf(NRHS)
    real(REAL64) :: RCOND_rf, RCOND_mfi, tol
    complex(REAL64) :: work(N)
    real(REAL64) :: rwork(N)
    integer :: i, j, info_rf, info_mfi

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Positive definite tridiagonal matrix and two right-hand sides
    D = 4.0_wp
    E = -1.0_wp
    E = cmplx(-1.0_wp, 0.5_wp, wp)
    B = 0.0_wp
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = cmplx(real(i + j, wp), real(i - j, wp), wp)
        end do
    end do

    ! Reference: f77 driver, fact = 'N'
    call zptsvx('N', N, NRHS, D, E, DF, EF, B, N, X, N, RCOND_rf, &
                 FERR_rf, BERR_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 zptsvx failed")
    X_rf = X
    DF_rf = DF
    EF_rf = EF

    ! mfi short form
    X = 0.0_wp
    call mfi_zptsvx(D, E, B, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_zptsvx")

    ! mfi full form, fact = 'N'
    X = 0.0_wp
    DF_mfi = 0.0_wp
    EF_mfi = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    call mfi_ptsvx(D, E, B, X, RCOND_mfi, fact='N', df=DF_mfi, ef=EF_mfi, &
                 ferr=FERR, berr=BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(DF_mfi - DF_rf) <= tol * max(1.0_wp, maxval(abs(DF_rf)))) .and. &
        all(abs(EF_mfi - EF_rf) <= tol * max(1.0_wp, maxval(abs(EF_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_ptsvx")

    ! Reuse the factorization, fact = 'F'
    call zptsvx('F', N, NRHS, D, E, DF_rf, EF_rf, B, N, X, N, RCOND_rf, &
                 FERR_rf, BERR_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 zptsvx failed (fact = 'F')")
    X_rf = X

    X = 0.0_wp
    call mfi_ptsvx(D, E, B, X, RCOND_mfi, fact='F', df=DF_rf, ef=EF_rf, &
                 info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_ptsvx (fact = 'F')")

    ! Error paths
    X = 0.0_wp
    call mfi_zptsvx(-D, E, B, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi > 0 .and. RCOND_mfi == 0.0_wp, &
        "non positive definite matrix not reported by mfi_zptsvx")

    call mfi_ptsvx(D, E, B, X, RCOND_mfi, fact='F', info=info_mfi)
    call assert(info_mfi == -1001, "missing df/ef not rejected by mfi_ptsvx")

    call mfi_ptsvx(D, E, B, X(1:1,1:1), RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_ptsvx")

    call mfi_ptsvx(D, E(1:1), B, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short e not rejected by mfi_ptsvx")

    call mfi_ptsvx(D, E, B, X, RCOND_mfi, fact='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid fact not rejected by mfi_ptsvx")

    call mfi_ptsvx(D, E, B(1:N-1,:), X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short b not rejected by mfi_ptsvx")

    call mfi_ptsvx(D, E, B, X, RCOND_mfi, df=DF_mfi(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short df not rejected by mfi_ptsvx")

    call mfi_ptsvx(D, E, B, X, RCOND_mfi, ef=EF_mfi(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ef not rejected by mfi_ptsvx")

    call mfi_ptsvx(D, E, B, X, RCOND_mfi, ferr=FERR(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_ptsvx")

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


