  program test_spsvx_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sspsvx, dspsvx, cspsvx, zspsvx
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
 call test_sspsvx_gpu 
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
        "testing [31ms[0m mfi_spsvx ([32mGPU[0m) against [31msspsvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dspsvx_gpu 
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
        "testing [32md[0m mfi_spsvx ([32mGPU[0m) against [32mdspsvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cspsvx_gpu 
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
        "testing [34mc[0m mfi_spsvx ([32mGPU[0m) against [34mcspsvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zspsvx_gpu 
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
        "testing [33mz[0m mfi_spsvx ([32mGPU[0m) against [33mzspsvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sspsvx_gpu
    use f77_lapack, only: sspsvx, f77_spsvx
    use mfi_blas
    use mfi_lapack, only: mfi_spsvx, mfi_sspsvx

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2, NP = N*(N+1)/2
    real(REAL32) :: A(N,N), AP(NP), AP_in(NP)
    real(REAL32) :: AFP(NP), AFP_rf(NP), AFP_mfi(NP)
    real(REAL32) :: B(N,NRHS), B_in(N,NRHS)
    real(REAL32) :: X(N,NRHS), X_rf(N,NRHS)
    real(REAL32) :: Bn(6,NRHS), Xn(6,NRHS)
    real(REAL32) :: FERR(NRHS), BERR(NRHS), FERR_rf(NRHS), BERR_rf(NRHS)
    real(REAL32) :: RCOND_rf, RCOND_mfi, tol
    integer :: ipiv_rf(N), ipiv_mfi(N), i, j, k, info_rf, info_mfi
    real(REAL32) :: work(3*N)
    integer :: iwork(N)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Indefinite symmetric matrix: the dominant off-diagonal entry forces a
    ! 2x2 pivot block (verified against the reference LAPACK)
    A = 0.0_wp
    A(1,1) = 0.0_wp
    A(2,2) = 0.0_wp
    A(3,3) = 1.0_wp
    A(4,4) = 1.0_wp
    A(1,2) = 10.0_wp
    A(2,1) = A(1,2)
    B = 0.0_wp
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i + j, wp)
        end do
    end do
    ! Pack the upper triangle
    k = 0
    do j = 1, N
        do i = 1, j
            k = k + 1
            AP(k) = A(i,j)
        end do
    end do

    ! Reference: f77 driver, fact = 'N', uplo = 'U'
    AP_in = AP
    B_in = B
    call sspsvx('N', 'U', N, NRHS, AP_in, AFP, ipiv_rf, B_in, N, X, N, &
                 RCOND_rf, FERR_rf, BERR_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 sspsvx failed")
    call assert(any(ipiv_rf < 0), "no 2x2 pivot exercised by sspsvx")
    X_rf = X
    AFP_rf = AFP

    ! mfi short form
    AP_in = AP
    B_in = B
    X = 0.0_wp
    call mfi_sspsvx(AP_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_sspsvx")

    ! mfi full form, fact = 'N'
    AP_in = AP
    B_in = B
    X = 0.0_wp
    AFP_mfi = 0.0_wp
    ipiv_mfi = 0
    FERR = 0.0_wp
    BERR = 0.0_wp
    call mfi_spsvx(AP_in, B_in, X, RCOND_mfi, uplo='U', fact='N', afp=AFP_mfi, &
                 ipiv=ipiv_mfi, ferr=FERR, berr=BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(ipiv_mfi == ipiv_rf) .and. &
        all(abs(AFP_mfi - AFP_rf) <= tol * max(1.0_wp, maxval(abs(AFP_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_spsvx")
    call assert(all(AP_in == AP) .and. all(B_in == B), &
        "ap/b modified by mfi_spsvx")

    ! Reuse the factorization, fact = 'F'
    AP_in = AP
    B_in = B
    call sspsvx('F', 'U', N, NRHS, AP_in, AFP_rf, ipiv_rf, B_in, N, X, N, &
                 RCOND_rf, FERR_rf, BERR_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 sspsvx failed (fact = 'F')")
    X_rf = X

    AP_in = AP
    B_in = B
    X = 0.0_wp
    call mfi_spsvx(AP_in, B_in, X, RCOND_mfi, uplo='U', fact='F', afp=AFP_rf, &
                 ipiv=ipiv_rf, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_spsvx (fact = 'F')")

    ! Lower triangle
    k = 0
    do j = 1, N
        do i = j, N
            k = k + 1
            AP(k) = A(i,j)
        end do
    end do
    AP_in = AP
    B_in = B
    call sspsvx('N', 'L', N, NRHS, AP_in, AFP, ipiv_rf, B_in, N, X, N, &
                 RCOND_rf, FERR_rf, BERR_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 sspsvx failed (uplo = 'L')")
    X_rf = X

    ! b may have more rows than n (n is derived from ap)
    Bn = 0.0_wp
    Bn(1:N,:) = B
    Xn = 0.0_wp
    AP_in = AP
    call mfi_sspsvx(AP_in, Bn, Xn, RCOND_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(Xn(1:N,:) - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_sspsvx with extra b rows")

    ! Error paths
    AP_in = 0.0_wp
    B_in = B
    X = 0.0_wp
    call mfi_sspsvx(AP_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi > 0 .and. RCOND_mfi == 0.0_wp, &
        "singular matrix not reported by mfi_sspsvx")

    AP_in = AP
    B_in = B
    call mfi_spsvx(AP_in, B_in, X, RCOND_mfi, fact='F', info=info_mfi)
    call assert(info_mfi == -1001, "missing afp/ipiv not rejected by mfi_spsvx")

    call mfi_spsvx(AP_in, B_in, X(1:1,1:1), RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_spsvx")

    call mfi_spsvx(AP_in, B_in, X, RCOND_mfi, afp=AFP_mfi(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short afp not rejected by mfi_spsvx")

    call mfi_spsvx(AP_in, B_in, X, RCOND_mfi, ipiv=ipiv_mfi(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_spsvx")

    call mfi_spsvx(AP_in, B_in, X, RCOND_mfi, ferr=FERR(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_spsvx")

    call mfi_spsvx(AP_in, B_in, X, RCOND_mfi, fact='F', afp=AFP_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "missing ipiv not rejected by mfi_spsvx")

    call mfi_spsvx(AP_in, B_in, X, RCOND_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_spsvx")

    call mfi_spsvx(AP_in, B_in, X, RCOND_mfi, fact='E', info=info_mfi)
    call assert(info_mfi == -1001, "invalid fact not rejected by mfi_spsvx")

    call mfi_force_cpu()
end subroutine
subroutine test_dspsvx_gpu
    use f77_lapack, only: dspsvx, f77_spsvx
    use mfi_blas
    use mfi_lapack, only: mfi_spsvx, mfi_dspsvx

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2, NP = N*(N+1)/2
    real(REAL64) :: A(N,N), AP(NP), AP_in(NP)
    real(REAL64) :: AFP(NP), AFP_rf(NP), AFP_mfi(NP)
    real(REAL64) :: B(N,NRHS), B_in(N,NRHS)
    real(REAL64) :: X(N,NRHS), X_rf(N,NRHS)
    real(REAL64) :: Bn(6,NRHS), Xn(6,NRHS)
    real(REAL64) :: FERR(NRHS), BERR(NRHS), FERR_rf(NRHS), BERR_rf(NRHS)
    real(REAL64) :: RCOND_rf, RCOND_mfi, tol
    integer :: ipiv_rf(N), ipiv_mfi(N), i, j, k, info_rf, info_mfi
    real(REAL64) :: work(3*N)
    integer :: iwork(N)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Indefinite symmetric matrix: the dominant off-diagonal entry forces a
    ! 2x2 pivot block (verified against the reference LAPACK)
    A = 0.0_wp
    A(1,1) = 0.0_wp
    A(2,2) = 0.0_wp
    A(3,3) = 1.0_wp
    A(4,4) = 1.0_wp
    A(1,2) = 10.0_wp
    A(2,1) = A(1,2)
    B = 0.0_wp
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i + j, wp)
        end do
    end do
    ! Pack the upper triangle
    k = 0
    do j = 1, N
        do i = 1, j
            k = k + 1
            AP(k) = A(i,j)
        end do
    end do

    ! Reference: f77 driver, fact = 'N', uplo = 'U'
    AP_in = AP
    B_in = B
    call dspsvx('N', 'U', N, NRHS, AP_in, AFP, ipiv_rf, B_in, N, X, N, &
                 RCOND_rf, FERR_rf, BERR_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 dspsvx failed")
    call assert(any(ipiv_rf < 0), "no 2x2 pivot exercised by dspsvx")
    X_rf = X
    AFP_rf = AFP

    ! mfi short form
    AP_in = AP
    B_in = B
    X = 0.0_wp
    call mfi_dspsvx(AP_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_dspsvx")

    ! mfi full form, fact = 'N'
    AP_in = AP
    B_in = B
    X = 0.0_wp
    AFP_mfi = 0.0_wp
    ipiv_mfi = 0
    FERR = 0.0_wp
    BERR = 0.0_wp
    call mfi_spsvx(AP_in, B_in, X, RCOND_mfi, uplo='U', fact='N', afp=AFP_mfi, &
                 ipiv=ipiv_mfi, ferr=FERR, berr=BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(ipiv_mfi == ipiv_rf) .and. &
        all(abs(AFP_mfi - AFP_rf) <= tol * max(1.0_wp, maxval(abs(AFP_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_spsvx")
    call assert(all(AP_in == AP) .and. all(B_in == B), &
        "ap/b modified by mfi_spsvx")

    ! Reuse the factorization, fact = 'F'
    AP_in = AP
    B_in = B
    call dspsvx('F', 'U', N, NRHS, AP_in, AFP_rf, ipiv_rf, B_in, N, X, N, &
                 RCOND_rf, FERR_rf, BERR_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 dspsvx failed (fact = 'F')")
    X_rf = X

    AP_in = AP
    B_in = B
    X = 0.0_wp
    call mfi_spsvx(AP_in, B_in, X, RCOND_mfi, uplo='U', fact='F', afp=AFP_rf, &
                 ipiv=ipiv_rf, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_spsvx (fact = 'F')")

    ! Lower triangle
    k = 0
    do j = 1, N
        do i = j, N
            k = k + 1
            AP(k) = A(i,j)
        end do
    end do
    AP_in = AP
    B_in = B
    call dspsvx('N', 'L', N, NRHS, AP_in, AFP, ipiv_rf, B_in, N, X, N, &
                 RCOND_rf, FERR_rf, BERR_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 dspsvx failed (uplo = 'L')")
    X_rf = X

    ! b may have more rows than n (n is derived from ap)
    Bn = 0.0_wp
    Bn(1:N,:) = B
    Xn = 0.0_wp
    AP_in = AP
    call mfi_dspsvx(AP_in, Bn, Xn, RCOND_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(Xn(1:N,:) - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_dspsvx with extra b rows")

    ! Error paths
    AP_in = 0.0_wp
    B_in = B
    X = 0.0_wp
    call mfi_dspsvx(AP_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi > 0 .and. RCOND_mfi == 0.0_wp, &
        "singular matrix not reported by mfi_dspsvx")

    AP_in = AP
    B_in = B
    call mfi_spsvx(AP_in, B_in, X, RCOND_mfi, fact='F', info=info_mfi)
    call assert(info_mfi == -1001, "missing afp/ipiv not rejected by mfi_spsvx")

    call mfi_spsvx(AP_in, B_in, X(1:1,1:1), RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_spsvx")

    call mfi_spsvx(AP_in, B_in, X, RCOND_mfi, afp=AFP_mfi(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short afp not rejected by mfi_spsvx")

    call mfi_spsvx(AP_in, B_in, X, RCOND_mfi, ipiv=ipiv_mfi(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_spsvx")

    call mfi_spsvx(AP_in, B_in, X, RCOND_mfi, ferr=FERR(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_spsvx")

    call mfi_spsvx(AP_in, B_in, X, RCOND_mfi, fact='F', afp=AFP_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "missing ipiv not rejected by mfi_spsvx")

    call mfi_spsvx(AP_in, B_in, X, RCOND_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_spsvx")

    call mfi_spsvx(AP_in, B_in, X, RCOND_mfi, fact='E', info=info_mfi)
    call assert(info_mfi == -1001, "invalid fact not rejected by mfi_spsvx")

    call mfi_force_cpu()
end subroutine
subroutine test_cspsvx_gpu
    use f77_lapack, only: cspsvx, f77_spsvx
    use mfi_blas
    use mfi_lapack, only: mfi_spsvx, mfi_cspsvx

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2, NP = N*(N+1)/2
    complex(REAL32) :: A(N,N), AP(NP), AP_in(NP)
    complex(REAL32) :: AFP(NP), AFP_rf(NP), AFP_mfi(NP)
    complex(REAL32) :: B(N,NRHS), B_in(N,NRHS)
    complex(REAL32) :: X(N,NRHS), X_rf(N,NRHS)
    complex(REAL32) :: Bn(6,NRHS), Xn(6,NRHS)
    real(REAL32) :: FERR(NRHS), BERR(NRHS), FERR_rf(NRHS), BERR_rf(NRHS)
    real(REAL32) :: RCOND_rf, RCOND_mfi, tol
    integer :: ipiv_rf(N), ipiv_mfi(N), i, j, k, info_rf, info_mfi
    complex(REAL32) :: work(2*N)
    real(REAL32) :: rwork(N)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Indefinite symmetric matrix: the dominant off-diagonal entry forces a
    ! 2x2 pivot block (verified against the reference LAPACK)
    A = 0.0_wp
    A(1,1) = 0.0_wp
    A(2,2) = 0.0_wp
    A(3,3) = 1.0_wp
    A(4,4) = 1.0_wp
    ! Nonzero imaginary parts: conjugation/Hermitian packing matters
    A(1,2) = cmplx(10.0_wp, 5.0_wp, wp)
    A(2,1) = conjg(A(1,2))
    B = 0.0_wp
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = cmplx(real(i + j, wp), real(i - j, wp), wp)
        end do
    end do
    ! Pack the upper triangle
    k = 0
    do j = 1, N
        do i = 1, j
            k = k + 1
            AP(k) = A(i,j)
        end do
    end do

    ! Reference: f77 driver, fact = 'N', uplo = 'U'
    AP_in = AP
    B_in = B
    call cspsvx('N', 'U', N, NRHS, AP_in, AFP, ipiv_rf, B_in, N, X, N, &
                 RCOND_rf, FERR_rf, BERR_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 cspsvx failed")
    call assert(any(ipiv_rf < 0), "no 2x2 pivot exercised by cspsvx")
    X_rf = X
    AFP_rf = AFP

    ! mfi short form
    AP_in = AP
    B_in = B
    X = 0.0_wp
    call mfi_cspsvx(AP_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_cspsvx")

    ! mfi full form, fact = 'N'
    AP_in = AP
    B_in = B
    X = 0.0_wp
    AFP_mfi = 0.0_wp
    ipiv_mfi = 0
    FERR = 0.0_wp
    BERR = 0.0_wp
    call mfi_spsvx(AP_in, B_in, X, RCOND_mfi, uplo='U', fact='N', afp=AFP_mfi, &
                 ipiv=ipiv_mfi, ferr=FERR, berr=BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(ipiv_mfi == ipiv_rf) .and. &
        all(abs(AFP_mfi - AFP_rf) <= tol * max(1.0_wp, maxval(abs(AFP_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_spsvx")
    call assert(all(AP_in == AP) .and. all(B_in == B), &
        "ap/b modified by mfi_spsvx")

    ! Reuse the factorization, fact = 'F'
    AP_in = AP
    B_in = B
    call cspsvx('F', 'U', N, NRHS, AP_in, AFP_rf, ipiv_rf, B_in, N, X, N, &
                 RCOND_rf, FERR_rf, BERR_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 cspsvx failed (fact = 'F')")
    X_rf = X

    AP_in = AP
    B_in = B
    X = 0.0_wp
    call mfi_spsvx(AP_in, B_in, X, RCOND_mfi, uplo='U', fact='F', afp=AFP_rf, &
                 ipiv=ipiv_rf, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_spsvx (fact = 'F')")

    ! Lower triangle
    k = 0
    do j = 1, N
        do i = j, N
            k = k + 1
            AP(k) = A(i,j)
        end do
    end do
    AP_in = AP
    B_in = B
    call cspsvx('N', 'L', N, NRHS, AP_in, AFP, ipiv_rf, B_in, N, X, N, &
                 RCOND_rf, FERR_rf, BERR_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 cspsvx failed (uplo = 'L')")
    X_rf = X

    ! b may have more rows than n (n is derived from ap)
    Bn = 0.0_wp
    Bn(1:N,:) = B
    Xn = 0.0_wp
    AP_in = AP
    call mfi_cspsvx(AP_in, Bn, Xn, RCOND_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(Xn(1:N,:) - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_cspsvx with extra b rows")

    ! Error paths
    AP_in = 0.0_wp
    B_in = B
    X = 0.0_wp
    call mfi_cspsvx(AP_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi > 0 .and. RCOND_mfi == 0.0_wp, &
        "singular matrix not reported by mfi_cspsvx")

    AP_in = AP
    B_in = B
    call mfi_spsvx(AP_in, B_in, X, RCOND_mfi, fact='F', info=info_mfi)
    call assert(info_mfi == -1001, "missing afp/ipiv not rejected by mfi_spsvx")

    call mfi_spsvx(AP_in, B_in, X(1:1,1:1), RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_spsvx")

    call mfi_spsvx(AP_in, B_in, X, RCOND_mfi, afp=AFP_mfi(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short afp not rejected by mfi_spsvx")

    call mfi_spsvx(AP_in, B_in, X, RCOND_mfi, ipiv=ipiv_mfi(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_spsvx")

    call mfi_spsvx(AP_in, B_in, X, RCOND_mfi, ferr=FERR(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_spsvx")

    call mfi_spsvx(AP_in, B_in, X, RCOND_mfi, fact='F', afp=AFP_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "missing ipiv not rejected by mfi_spsvx")

    call mfi_spsvx(AP_in, B_in, X, RCOND_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_spsvx")

    call mfi_spsvx(AP_in, B_in, X, RCOND_mfi, fact='E', info=info_mfi)
    call assert(info_mfi == -1001, "invalid fact not rejected by mfi_spsvx")

    call mfi_force_cpu()
end subroutine
subroutine test_zspsvx_gpu
    use f77_lapack, only: zspsvx, f77_spsvx
    use mfi_blas
    use mfi_lapack, only: mfi_spsvx, mfi_zspsvx

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2, NP = N*(N+1)/2
    complex(REAL64) :: A(N,N), AP(NP), AP_in(NP)
    complex(REAL64) :: AFP(NP), AFP_rf(NP), AFP_mfi(NP)
    complex(REAL64) :: B(N,NRHS), B_in(N,NRHS)
    complex(REAL64) :: X(N,NRHS), X_rf(N,NRHS)
    complex(REAL64) :: Bn(6,NRHS), Xn(6,NRHS)
    real(REAL64) :: FERR(NRHS), BERR(NRHS), FERR_rf(NRHS), BERR_rf(NRHS)
    real(REAL64) :: RCOND_rf, RCOND_mfi, tol
    integer :: ipiv_rf(N), ipiv_mfi(N), i, j, k, info_rf, info_mfi
    complex(REAL64) :: work(2*N)
    real(REAL64) :: rwork(N)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Indefinite symmetric matrix: the dominant off-diagonal entry forces a
    ! 2x2 pivot block (verified against the reference LAPACK)
    A = 0.0_wp
    A(1,1) = 0.0_wp
    A(2,2) = 0.0_wp
    A(3,3) = 1.0_wp
    A(4,4) = 1.0_wp
    ! Nonzero imaginary parts: conjugation/Hermitian packing matters
    A(1,2) = cmplx(10.0_wp, 5.0_wp, wp)
    A(2,1) = conjg(A(1,2))
    B = 0.0_wp
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = cmplx(real(i + j, wp), real(i - j, wp), wp)
        end do
    end do
    ! Pack the upper triangle
    k = 0
    do j = 1, N
        do i = 1, j
            k = k + 1
            AP(k) = A(i,j)
        end do
    end do

    ! Reference: f77 driver, fact = 'N', uplo = 'U'
    AP_in = AP
    B_in = B
    call zspsvx('N', 'U', N, NRHS, AP_in, AFP, ipiv_rf, B_in, N, X, N, &
                 RCOND_rf, FERR_rf, BERR_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 zspsvx failed")
    call assert(any(ipiv_rf < 0), "no 2x2 pivot exercised by zspsvx")
    X_rf = X
    AFP_rf = AFP

    ! mfi short form
    AP_in = AP
    B_in = B
    X = 0.0_wp
    call mfi_zspsvx(AP_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_zspsvx")

    ! mfi full form, fact = 'N'
    AP_in = AP
    B_in = B
    X = 0.0_wp
    AFP_mfi = 0.0_wp
    ipiv_mfi = 0
    FERR = 0.0_wp
    BERR = 0.0_wp
    call mfi_spsvx(AP_in, B_in, X, RCOND_mfi, uplo='U', fact='N', afp=AFP_mfi, &
                 ipiv=ipiv_mfi, ferr=FERR, berr=BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(ipiv_mfi == ipiv_rf) .and. &
        all(abs(AFP_mfi - AFP_rf) <= tol * max(1.0_wp, maxval(abs(AFP_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_spsvx")
    call assert(all(AP_in == AP) .and. all(B_in == B), &
        "ap/b modified by mfi_spsvx")

    ! Reuse the factorization, fact = 'F'
    AP_in = AP
    B_in = B
    call zspsvx('F', 'U', N, NRHS, AP_in, AFP_rf, ipiv_rf, B_in, N, X, N, &
                 RCOND_rf, FERR_rf, BERR_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 zspsvx failed (fact = 'F')")
    X_rf = X

    AP_in = AP
    B_in = B
    X = 0.0_wp
    call mfi_spsvx(AP_in, B_in, X, RCOND_mfi, uplo='U', fact='F', afp=AFP_rf, &
                 ipiv=ipiv_rf, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_spsvx (fact = 'F')")

    ! Lower triangle
    k = 0
    do j = 1, N
        do i = j, N
            k = k + 1
            AP(k) = A(i,j)
        end do
    end do
    AP_in = AP
    B_in = B
    call zspsvx('N', 'L', N, NRHS, AP_in, AFP, ipiv_rf, B_in, N, X, N, &
                 RCOND_rf, FERR_rf, BERR_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 zspsvx failed (uplo = 'L')")
    X_rf = X

    ! b may have more rows than n (n is derived from ap)
    Bn = 0.0_wp
    Bn(1:N,:) = B
    Xn = 0.0_wp
    AP_in = AP
    call mfi_zspsvx(AP_in, Bn, Xn, RCOND_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(Xn(1:N,:) - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_zspsvx with extra b rows")

    ! Error paths
    AP_in = 0.0_wp
    B_in = B
    X = 0.0_wp
    call mfi_zspsvx(AP_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi > 0 .and. RCOND_mfi == 0.0_wp, &
        "singular matrix not reported by mfi_zspsvx")

    AP_in = AP
    B_in = B
    call mfi_spsvx(AP_in, B_in, X, RCOND_mfi, fact='F', info=info_mfi)
    call assert(info_mfi == -1001, "missing afp/ipiv not rejected by mfi_spsvx")

    call mfi_spsvx(AP_in, B_in, X(1:1,1:1), RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_spsvx")

    call mfi_spsvx(AP_in, B_in, X, RCOND_mfi, afp=AFP_mfi(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short afp not rejected by mfi_spsvx")

    call mfi_spsvx(AP_in, B_in, X, RCOND_mfi, ipiv=ipiv_mfi(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_spsvx")

    call mfi_spsvx(AP_in, B_in, X, RCOND_mfi, ferr=FERR(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_spsvx")

    call mfi_spsvx(AP_in, B_in, X, RCOND_mfi, fact='F', afp=AFP_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "missing ipiv not rejected by mfi_spsvx")

    call mfi_spsvx(AP_in, B_in, X, RCOND_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_spsvx")

    call mfi_spsvx(AP_in, B_in, X, RCOND_mfi, fact='E', info=info_mfi)
    call assert(info_mfi == -1001, "invalid fact not rejected by mfi_spsvx")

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


