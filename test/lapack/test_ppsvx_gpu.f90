  program test_ppsvx_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sppsvx, dppsvx, cppsvx, zppsvx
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
 call test_sppsvx_gpu 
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
        "testing [31ms[0m mfi_ppsvx ([32mGPU[0m) against [31msppsvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dppsvx_gpu 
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
        "testing [32md[0m mfi_ppsvx ([32mGPU[0m) against [32mdppsvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cppsvx_gpu 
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
        "testing [34mc[0m mfi_ppsvx ([32mGPU[0m) against [34mcppsvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zppsvx_gpu 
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
        "testing [33mz[0m mfi_ppsvx ([32mGPU[0m) against [33mzppsvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sppsvx_gpu
    use f77_lapack, only: sppsvx, f77_ppsvx
    use mfi_blas
    use mfi_lapack, only: mfi_ppsvx, mfi_sppsvx

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2, NP = N*(N+1)/2
    real(REAL32) :: A(N,N), AP(NP), AP_in(NP), AP_rf(NP)
    real(REAL32) :: AFP(NP), AFP_rf(NP), AFP_mfi(NP)
    real(REAL32) :: B(N,NRHS), B_in(N,NRHS), B_rf(N,NRHS)
    real(REAL32) :: X(N,NRHS), X_rf(N,NRHS)
    real(REAL32) :: Bn(6,NRHS), Xn(6,NRHS)
    real(REAL32) :: S(N), S_rf(N), FERR(NRHS), BERR(NRHS)
    real(REAL32) :: FERR_rf(NRHS), BERR_rf(NRHS), RCOND_rf, RCOND_mfi, tol
    character :: equed, equed_rf
    real(REAL32) :: work(3*N)
    integer :: iwork(N)
    integer :: i, j, k, info_rf, info_mfi

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    S = 0.0_wp
    S_rf = 0.0_wp

    ! Symmetric positive definite matrix and two right-hand sides
    A = 0.0_wp
    do i = 1, N
        A(i,i) = 10.0_wp + i
        if (i < N) A(i,i+1) = 1.0_wp
        if (i < N) A(i+1,i) = 1.0_wp
    end do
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
    equed_rf = 'N'
    call sppsvx('N', 'U', N, NRHS, AP_in, AFP, equed_rf, S_rf, B_in, N, &
                 X, N, RCOND_rf, FERR_rf, BERR_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 sppsvx failed")
    X_rf = X
    AFP_rf = AFP

    ! mfi short form
    AP_in = AP
    B_in = B
    X = 0.0_wp
    call mfi_sppsvx(AP_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_sppsvx")

    ! mfi full form, fact = 'N'
    AP_in = AP
    B_in = B
    X = 0.0_wp
    AFP_mfi = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    call mfi_ppsvx(AP_in, B_in, X, RCOND_mfi, uplo='U', fact='N', afp=AFP_mfi, &
                 ferr=FERR, berr=BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(AFP_mfi - AFP_rf) <= tol * max(1.0_wp, maxval(abs(AFP_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_ppsvx")

    ! Badly scaled matrix to exercise the equilibration path, fact = 'E'
    A(1,:) = A(1,:) * 1.0e4_wp
    A(:,1) = A(:,1) * 1.0e4_wp
    k = 0
    do j = 1, N
        do i = 1, j
            k = k + 1
            AP(k) = A(i,j)
        end do
    end do
    AP_in = AP
    B_in = B
    equed_rf = 'N'
    S_rf = 0.0_wp
    call sppsvx('E', 'U', N, NRHS, AP_in, AFP, equed_rf, S_rf, B_in, N, &
                 X, N, RCOND_rf, FERR_rf, BERR_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 sppsvx failed (fact = 'E')")
    call assert(equed_rf == 'Y', "equilibration did not trigger for sppsvx")
    X_rf = X
    AFP_rf = AFP
    B_rf = B_in
    AP_rf = AP_in

    AP_in = AP
    B_in = B
    X = 0.0_wp
    AFP_mfi = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    S = 0.0_wp
    equed = 'N'
    call mfi_ppsvx(AP_in, B_in, X, RCOND_mfi, uplo='U', fact='E', equed=equed, &
                 s=S, afp=AFP_mfi, ferr=FERR, berr=BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol * max(1.0_wp, maxval(abs(B_rf)))) .and. &
        all(abs(AP_in - AP_rf) <= tol * max(1.0_wp, maxval(abs(AP_rf)))) .and. &
        equed == equed_rf .and. &
        all(abs(S - S_rf) <= tol * max(1.0_wp, maxval(abs(S_rf)))) .and. &
        all(abs(AFP_mfi - AFP_rf) <= tol * max(1.0_wp, maxval(abs(AFP_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_ppsvx (fact = 'E')")

    ! Reuse the factorization, fact = 'F'
    AP_in = AP_rf
    B_in = B
    call sppsvx('F', 'U', N, NRHS, AP_in, AFP_rf, equed_rf, S_rf, B_in, N, &
                 X, N, RCOND_rf, FERR_rf, BERR_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 sppsvx failed (fact = 'F')")
    X_rf = X
    B_rf = B_in

    AP_in = AP_rf
    B_in = B
    X = 0.0_wp
    equed = equed_rf
    call mfi_ppsvx(AP_in, B_in, X, RCOND_mfi, uplo='U', fact='F', equed=equed, &
                 s=S_rf, afp=AFP_rf, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol * max(1.0_wp, maxval(abs(B_rf)))) .and. &
        equed == equed_rf, "different results for mfi_ppsvx (fact = 'F')")

    ! Lower triangle
    A = 0.0_wp
    do i = 1, N
        A(i,i) = 10.0_wp + i
        if (i < N) A(i,i+1) = 1.0_wp
        if (i < N) A(i+1,i) = 1.0_wp
    end do
    k = 0
    do j = 1, N
        do i = j, N
            k = k + 1
            AP(k) = A(i,j)
        end do
    end do
    AP_in = AP
    B_in = B
    call sppsvx('N', 'L', N, NRHS, AP_in, AFP, equed_rf, S_rf, B_in, N, &
                 X, N, RCOND_rf, FERR_rf, BERR_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 sppsvx failed (uplo = 'L')")
    X_rf = X

    AP_in = AP
    B_in = B
    X = 0.0_wp
    call mfi_sppsvx(AP_in, B_in, X, RCOND_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_sppsvx (uplo = 'L')")

    ! b may have more rows than n (n is derived from ap)
    Bn = 0.0_wp
    Bn(1:N,:) = B
    Xn = 0.0_wp
    AP_in = AP
    call mfi_sppsvx(AP_in, Bn, Xn, RCOND_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(Xn(1:N,:) - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_sppsvx with extra b rows")

    ! fact='F' with equed='N' does not require s
    AP_in = AP_rf
    B_in = B
    X = 0.0_wp
    equed = 'N'
    call mfi_ppsvx(AP_in, B_in, X, RCOND_mfi, fact='F', equed=equed, afp=AFP_rf, &
                 info=info_mfi)
    call assert(info_mfi == 0, "mfi_ppsvx failed for fact='F', equed='N'")

    ! Short arrays are rejected by the wrapper
    AP_in = AP
    B_in = B
    call mfi_ppsvx(AP_in, B_in, X(1:1,1:1), RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_ppsvx")

    ! Error paths
    AP_in = 0.0_wp
    B_in = B
    X = 0.0_wp
    call mfi_sppsvx(AP_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi > 0 .and. RCOND_mfi == 0.0_wp, &
        "non positive definite matrix not reported by mfi_sppsvx")

    AP_in = AP
    B_in = B
    call mfi_ppsvx(AP_in, B_in, X, RCOND_mfi, fact='F', info=info_mfi)
    call assert(info_mfi == -1001, "missing afp not rejected by mfi_ppsvx")

    equed = 'Y'
    call mfi_ppsvx(AP_in, B_in, X, RCOND_mfi, fact='F', equed=equed, afp=AFP_rf, &
                 info=info_mfi)
    call assert(info_mfi == -1001, "missing s with equed='Y' not rejected by mfi_ppsvx")

    call mfi_ppsvx(AP_in, B_in, X, RCOND_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_ppsvx")

    call mfi_force_cpu()
end subroutine
subroutine test_dppsvx_gpu
    use f77_lapack, only: dppsvx, f77_ppsvx
    use mfi_blas
    use mfi_lapack, only: mfi_ppsvx, mfi_dppsvx

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2, NP = N*(N+1)/2
    real(REAL64) :: A(N,N), AP(NP), AP_in(NP), AP_rf(NP)
    real(REAL64) :: AFP(NP), AFP_rf(NP), AFP_mfi(NP)
    real(REAL64) :: B(N,NRHS), B_in(N,NRHS), B_rf(N,NRHS)
    real(REAL64) :: X(N,NRHS), X_rf(N,NRHS)
    real(REAL64) :: Bn(6,NRHS), Xn(6,NRHS)
    real(REAL64) :: S(N), S_rf(N), FERR(NRHS), BERR(NRHS)
    real(REAL64) :: FERR_rf(NRHS), BERR_rf(NRHS), RCOND_rf, RCOND_mfi, tol
    character :: equed, equed_rf
    real(REAL64) :: work(3*N)
    integer :: iwork(N)
    integer :: i, j, k, info_rf, info_mfi

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    S = 0.0_wp
    S_rf = 0.0_wp

    ! Symmetric positive definite matrix and two right-hand sides
    A = 0.0_wp
    do i = 1, N
        A(i,i) = 10.0_wp + i
        if (i < N) A(i,i+1) = 1.0_wp
        if (i < N) A(i+1,i) = 1.0_wp
    end do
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
    equed_rf = 'N'
    call dppsvx('N', 'U', N, NRHS, AP_in, AFP, equed_rf, S_rf, B_in, N, &
                 X, N, RCOND_rf, FERR_rf, BERR_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 dppsvx failed")
    X_rf = X
    AFP_rf = AFP

    ! mfi short form
    AP_in = AP
    B_in = B
    X = 0.0_wp
    call mfi_dppsvx(AP_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_dppsvx")

    ! mfi full form, fact = 'N'
    AP_in = AP
    B_in = B
    X = 0.0_wp
    AFP_mfi = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    call mfi_ppsvx(AP_in, B_in, X, RCOND_mfi, uplo='U', fact='N', afp=AFP_mfi, &
                 ferr=FERR, berr=BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(AFP_mfi - AFP_rf) <= tol * max(1.0_wp, maxval(abs(AFP_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_ppsvx")

    ! Badly scaled matrix to exercise the equilibration path, fact = 'E'
    A(1,:) = A(1,:) * 1.0e4_wp
    A(:,1) = A(:,1) * 1.0e4_wp
    k = 0
    do j = 1, N
        do i = 1, j
            k = k + 1
            AP(k) = A(i,j)
        end do
    end do
    AP_in = AP
    B_in = B
    equed_rf = 'N'
    S_rf = 0.0_wp
    call dppsvx('E', 'U', N, NRHS, AP_in, AFP, equed_rf, S_rf, B_in, N, &
                 X, N, RCOND_rf, FERR_rf, BERR_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 dppsvx failed (fact = 'E')")
    call assert(equed_rf == 'Y', "equilibration did not trigger for dppsvx")
    X_rf = X
    AFP_rf = AFP
    B_rf = B_in
    AP_rf = AP_in

    AP_in = AP
    B_in = B
    X = 0.0_wp
    AFP_mfi = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    S = 0.0_wp
    equed = 'N'
    call mfi_ppsvx(AP_in, B_in, X, RCOND_mfi, uplo='U', fact='E', equed=equed, &
                 s=S, afp=AFP_mfi, ferr=FERR, berr=BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol * max(1.0_wp, maxval(abs(B_rf)))) .and. &
        all(abs(AP_in - AP_rf) <= tol * max(1.0_wp, maxval(abs(AP_rf)))) .and. &
        equed == equed_rf .and. &
        all(abs(S - S_rf) <= tol * max(1.0_wp, maxval(abs(S_rf)))) .and. &
        all(abs(AFP_mfi - AFP_rf) <= tol * max(1.0_wp, maxval(abs(AFP_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_ppsvx (fact = 'E')")

    ! Reuse the factorization, fact = 'F'
    AP_in = AP_rf
    B_in = B
    call dppsvx('F', 'U', N, NRHS, AP_in, AFP_rf, equed_rf, S_rf, B_in, N, &
                 X, N, RCOND_rf, FERR_rf, BERR_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 dppsvx failed (fact = 'F')")
    X_rf = X
    B_rf = B_in

    AP_in = AP_rf
    B_in = B
    X = 0.0_wp
    equed = equed_rf
    call mfi_ppsvx(AP_in, B_in, X, RCOND_mfi, uplo='U', fact='F', equed=equed, &
                 s=S_rf, afp=AFP_rf, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol * max(1.0_wp, maxval(abs(B_rf)))) .and. &
        equed == equed_rf, "different results for mfi_ppsvx (fact = 'F')")

    ! Lower triangle
    A = 0.0_wp
    do i = 1, N
        A(i,i) = 10.0_wp + i
        if (i < N) A(i,i+1) = 1.0_wp
        if (i < N) A(i+1,i) = 1.0_wp
    end do
    k = 0
    do j = 1, N
        do i = j, N
            k = k + 1
            AP(k) = A(i,j)
        end do
    end do
    AP_in = AP
    B_in = B
    call dppsvx('N', 'L', N, NRHS, AP_in, AFP, equed_rf, S_rf, B_in, N, &
                 X, N, RCOND_rf, FERR_rf, BERR_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 dppsvx failed (uplo = 'L')")
    X_rf = X

    AP_in = AP
    B_in = B
    X = 0.0_wp
    call mfi_dppsvx(AP_in, B_in, X, RCOND_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_dppsvx (uplo = 'L')")

    ! b may have more rows than n (n is derived from ap)
    Bn = 0.0_wp
    Bn(1:N,:) = B
    Xn = 0.0_wp
    AP_in = AP
    call mfi_dppsvx(AP_in, Bn, Xn, RCOND_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(Xn(1:N,:) - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_dppsvx with extra b rows")

    ! fact='F' with equed='N' does not require s
    AP_in = AP_rf
    B_in = B
    X = 0.0_wp
    equed = 'N'
    call mfi_ppsvx(AP_in, B_in, X, RCOND_mfi, fact='F', equed=equed, afp=AFP_rf, &
                 info=info_mfi)
    call assert(info_mfi == 0, "mfi_ppsvx failed for fact='F', equed='N'")

    ! Short arrays are rejected by the wrapper
    AP_in = AP
    B_in = B
    call mfi_ppsvx(AP_in, B_in, X(1:1,1:1), RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_ppsvx")

    ! Error paths
    AP_in = 0.0_wp
    B_in = B
    X = 0.0_wp
    call mfi_dppsvx(AP_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi > 0 .and. RCOND_mfi == 0.0_wp, &
        "non positive definite matrix not reported by mfi_dppsvx")

    AP_in = AP
    B_in = B
    call mfi_ppsvx(AP_in, B_in, X, RCOND_mfi, fact='F', info=info_mfi)
    call assert(info_mfi == -1001, "missing afp not rejected by mfi_ppsvx")

    equed = 'Y'
    call mfi_ppsvx(AP_in, B_in, X, RCOND_mfi, fact='F', equed=equed, afp=AFP_rf, &
                 info=info_mfi)
    call assert(info_mfi == -1001, "missing s with equed='Y' not rejected by mfi_ppsvx")

    call mfi_ppsvx(AP_in, B_in, X, RCOND_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_ppsvx")

    call mfi_force_cpu()
end subroutine
subroutine test_cppsvx_gpu
    use f77_lapack, only: cppsvx, f77_ppsvx
    use mfi_blas
    use mfi_lapack, only: mfi_ppsvx, mfi_cppsvx

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2, NP = N*(N+1)/2
    complex(REAL32) :: A(N,N), AP(NP), AP_in(NP), AP_rf(NP)
    complex(REAL32) :: AFP(NP), AFP_rf(NP), AFP_mfi(NP)
    complex(REAL32) :: B(N,NRHS), B_in(N,NRHS), B_rf(N,NRHS)
    complex(REAL32) :: X(N,NRHS), X_rf(N,NRHS)
    complex(REAL32) :: Bn(6,NRHS), Xn(6,NRHS)
    real(REAL32) :: S(N), S_rf(N), FERR(NRHS), BERR(NRHS)
    real(REAL32) :: FERR_rf(NRHS), BERR_rf(NRHS), RCOND_rf, RCOND_mfi, tol
    character :: equed, equed_rf
    complex(REAL32) :: work(2*N)
    real(REAL32) :: rwork(N)
    integer :: i, j, k, info_rf, info_mfi

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    S = 0.0_wp
    S_rf = 0.0_wp

    ! Symmetric positive definite matrix and two right-hand sides
    A = 0.0_wp
    do i = 1, N
        A(i,i) = 10.0_wp + i
        if (i < N) A(i,i+1) = 1.0_wp
        if (i < N) A(i+1,i) = 1.0_wp
    end do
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
    equed_rf = 'N'
    call cppsvx('N', 'U', N, NRHS, AP_in, AFP, equed_rf, S_rf, B_in, N, &
                 X, N, RCOND_rf, FERR_rf, BERR_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 cppsvx failed")
    X_rf = X
    AFP_rf = AFP

    ! mfi short form
    AP_in = AP
    B_in = B
    X = 0.0_wp
    call mfi_cppsvx(AP_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_cppsvx")

    ! mfi full form, fact = 'N'
    AP_in = AP
    B_in = B
    X = 0.0_wp
    AFP_mfi = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    call mfi_ppsvx(AP_in, B_in, X, RCOND_mfi, uplo='U', fact='N', afp=AFP_mfi, &
                 ferr=FERR, berr=BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(AFP_mfi - AFP_rf) <= tol * max(1.0_wp, maxval(abs(AFP_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_ppsvx")

    ! Badly scaled matrix to exercise the equilibration path, fact = 'E'
    A(1,:) = A(1,:) * 1.0e4_wp
    A(:,1) = A(:,1) * 1.0e4_wp
    k = 0
    do j = 1, N
        do i = 1, j
            k = k + 1
            AP(k) = A(i,j)
        end do
    end do
    AP_in = AP
    B_in = B
    equed_rf = 'N'
    S_rf = 0.0_wp
    call cppsvx('E', 'U', N, NRHS, AP_in, AFP, equed_rf, S_rf, B_in, N, &
                 X, N, RCOND_rf, FERR_rf, BERR_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 cppsvx failed (fact = 'E')")
    call assert(equed_rf == 'Y', "equilibration did not trigger for cppsvx")
    X_rf = X
    AFP_rf = AFP
    B_rf = B_in
    AP_rf = AP_in

    AP_in = AP
    B_in = B
    X = 0.0_wp
    AFP_mfi = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    S = 0.0_wp
    equed = 'N'
    call mfi_ppsvx(AP_in, B_in, X, RCOND_mfi, uplo='U', fact='E', equed=equed, &
                 s=S, afp=AFP_mfi, ferr=FERR, berr=BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol * max(1.0_wp, maxval(abs(B_rf)))) .and. &
        all(abs(AP_in - AP_rf) <= tol * max(1.0_wp, maxval(abs(AP_rf)))) .and. &
        equed == equed_rf .and. &
        all(abs(S - S_rf) <= tol * max(1.0_wp, maxval(abs(S_rf)))) .and. &
        all(abs(AFP_mfi - AFP_rf) <= tol * max(1.0_wp, maxval(abs(AFP_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_ppsvx (fact = 'E')")

    ! Reuse the factorization, fact = 'F'
    AP_in = AP_rf
    B_in = B
    call cppsvx('F', 'U', N, NRHS, AP_in, AFP_rf, equed_rf, S_rf, B_in, N, &
                 X, N, RCOND_rf, FERR_rf, BERR_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 cppsvx failed (fact = 'F')")
    X_rf = X
    B_rf = B_in

    AP_in = AP_rf
    B_in = B
    X = 0.0_wp
    equed = equed_rf
    call mfi_ppsvx(AP_in, B_in, X, RCOND_mfi, uplo='U', fact='F', equed=equed, &
                 s=S_rf, afp=AFP_rf, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol * max(1.0_wp, maxval(abs(B_rf)))) .and. &
        equed == equed_rf, "different results for mfi_ppsvx (fact = 'F')")

    ! Lower triangle
    A = 0.0_wp
    do i = 1, N
        A(i,i) = 10.0_wp + i
        if (i < N) A(i,i+1) = 1.0_wp
        if (i < N) A(i+1,i) = 1.0_wp
    end do
    k = 0
    do j = 1, N
        do i = j, N
            k = k + 1
            AP(k) = A(i,j)
        end do
    end do
    AP_in = AP
    B_in = B
    call cppsvx('N', 'L', N, NRHS, AP_in, AFP, equed_rf, S_rf, B_in, N, &
                 X, N, RCOND_rf, FERR_rf, BERR_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 cppsvx failed (uplo = 'L')")
    X_rf = X

    AP_in = AP
    B_in = B
    X = 0.0_wp
    call mfi_cppsvx(AP_in, B_in, X, RCOND_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_cppsvx (uplo = 'L')")

    ! b may have more rows than n (n is derived from ap)
    Bn = 0.0_wp
    Bn(1:N,:) = B
    Xn = 0.0_wp
    AP_in = AP
    call mfi_cppsvx(AP_in, Bn, Xn, RCOND_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(Xn(1:N,:) - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_cppsvx with extra b rows")

    ! fact='F' with equed='N' does not require s
    AP_in = AP_rf
    B_in = B
    X = 0.0_wp
    equed = 'N'
    call mfi_ppsvx(AP_in, B_in, X, RCOND_mfi, fact='F', equed=equed, afp=AFP_rf, &
                 info=info_mfi)
    call assert(info_mfi == 0, "mfi_ppsvx failed for fact='F', equed='N'")

    ! Short arrays are rejected by the wrapper
    AP_in = AP
    B_in = B
    call mfi_ppsvx(AP_in, B_in, X(1:1,1:1), RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_ppsvx")

    ! Error paths
    AP_in = 0.0_wp
    B_in = B
    X = 0.0_wp
    call mfi_cppsvx(AP_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi > 0 .and. RCOND_mfi == 0.0_wp, &
        "non positive definite matrix not reported by mfi_cppsvx")

    AP_in = AP
    B_in = B
    call mfi_ppsvx(AP_in, B_in, X, RCOND_mfi, fact='F', info=info_mfi)
    call assert(info_mfi == -1001, "missing afp not rejected by mfi_ppsvx")

    equed = 'Y'
    call mfi_ppsvx(AP_in, B_in, X, RCOND_mfi, fact='F', equed=equed, afp=AFP_rf, &
                 info=info_mfi)
    call assert(info_mfi == -1001, "missing s with equed='Y' not rejected by mfi_ppsvx")

    call mfi_ppsvx(AP_in, B_in, X, RCOND_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_ppsvx")

    call mfi_force_cpu()
end subroutine
subroutine test_zppsvx_gpu
    use f77_lapack, only: zppsvx, f77_ppsvx
    use mfi_blas
    use mfi_lapack, only: mfi_ppsvx, mfi_zppsvx

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2, NP = N*(N+1)/2
    complex(REAL64) :: A(N,N), AP(NP), AP_in(NP), AP_rf(NP)
    complex(REAL64) :: AFP(NP), AFP_rf(NP), AFP_mfi(NP)
    complex(REAL64) :: B(N,NRHS), B_in(N,NRHS), B_rf(N,NRHS)
    complex(REAL64) :: X(N,NRHS), X_rf(N,NRHS)
    complex(REAL64) :: Bn(6,NRHS), Xn(6,NRHS)
    real(REAL64) :: S(N), S_rf(N), FERR(NRHS), BERR(NRHS)
    real(REAL64) :: FERR_rf(NRHS), BERR_rf(NRHS), RCOND_rf, RCOND_mfi, tol
    character :: equed, equed_rf
    complex(REAL64) :: work(2*N)
    real(REAL64) :: rwork(N)
    integer :: i, j, k, info_rf, info_mfi

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    S = 0.0_wp
    S_rf = 0.0_wp

    ! Symmetric positive definite matrix and two right-hand sides
    A = 0.0_wp
    do i = 1, N
        A(i,i) = 10.0_wp + i
        if (i < N) A(i,i+1) = 1.0_wp
        if (i < N) A(i+1,i) = 1.0_wp
    end do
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
    equed_rf = 'N'
    call zppsvx('N', 'U', N, NRHS, AP_in, AFP, equed_rf, S_rf, B_in, N, &
                 X, N, RCOND_rf, FERR_rf, BERR_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 zppsvx failed")
    X_rf = X
    AFP_rf = AFP

    ! mfi short form
    AP_in = AP
    B_in = B
    X = 0.0_wp
    call mfi_zppsvx(AP_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_zppsvx")

    ! mfi full form, fact = 'N'
    AP_in = AP
    B_in = B
    X = 0.0_wp
    AFP_mfi = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    call mfi_ppsvx(AP_in, B_in, X, RCOND_mfi, uplo='U', fact='N', afp=AFP_mfi, &
                 ferr=FERR, berr=BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(AFP_mfi - AFP_rf) <= tol * max(1.0_wp, maxval(abs(AFP_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_ppsvx")

    ! Badly scaled matrix to exercise the equilibration path, fact = 'E'
    A(1,:) = A(1,:) * 1.0e4_wp
    A(:,1) = A(:,1) * 1.0e4_wp
    k = 0
    do j = 1, N
        do i = 1, j
            k = k + 1
            AP(k) = A(i,j)
        end do
    end do
    AP_in = AP
    B_in = B
    equed_rf = 'N'
    S_rf = 0.0_wp
    call zppsvx('E', 'U', N, NRHS, AP_in, AFP, equed_rf, S_rf, B_in, N, &
                 X, N, RCOND_rf, FERR_rf, BERR_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 zppsvx failed (fact = 'E')")
    call assert(equed_rf == 'Y', "equilibration did not trigger for zppsvx")
    X_rf = X
    AFP_rf = AFP
    B_rf = B_in
    AP_rf = AP_in

    AP_in = AP
    B_in = B
    X = 0.0_wp
    AFP_mfi = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    S = 0.0_wp
    equed = 'N'
    call mfi_ppsvx(AP_in, B_in, X, RCOND_mfi, uplo='U', fact='E', equed=equed, &
                 s=S, afp=AFP_mfi, ferr=FERR, berr=BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol * max(1.0_wp, maxval(abs(B_rf)))) .and. &
        all(abs(AP_in - AP_rf) <= tol * max(1.0_wp, maxval(abs(AP_rf)))) .and. &
        equed == equed_rf .and. &
        all(abs(S - S_rf) <= tol * max(1.0_wp, maxval(abs(S_rf)))) .and. &
        all(abs(AFP_mfi - AFP_rf) <= tol * max(1.0_wp, maxval(abs(AFP_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_ppsvx (fact = 'E')")

    ! Reuse the factorization, fact = 'F'
    AP_in = AP_rf
    B_in = B
    call zppsvx('F', 'U', N, NRHS, AP_in, AFP_rf, equed_rf, S_rf, B_in, N, &
                 X, N, RCOND_rf, FERR_rf, BERR_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 zppsvx failed (fact = 'F')")
    X_rf = X
    B_rf = B_in

    AP_in = AP_rf
    B_in = B
    X = 0.0_wp
    equed = equed_rf
    call mfi_ppsvx(AP_in, B_in, X, RCOND_mfi, uplo='U', fact='F', equed=equed, &
                 s=S_rf, afp=AFP_rf, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol * max(1.0_wp, maxval(abs(B_rf)))) .and. &
        equed == equed_rf, "different results for mfi_ppsvx (fact = 'F')")

    ! Lower triangle
    A = 0.0_wp
    do i = 1, N
        A(i,i) = 10.0_wp + i
        if (i < N) A(i,i+1) = 1.0_wp
        if (i < N) A(i+1,i) = 1.0_wp
    end do
    k = 0
    do j = 1, N
        do i = j, N
            k = k + 1
            AP(k) = A(i,j)
        end do
    end do
    AP_in = AP
    B_in = B
    call zppsvx('N', 'L', N, NRHS, AP_in, AFP, equed_rf, S_rf, B_in, N, &
                 X, N, RCOND_rf, FERR_rf, BERR_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 zppsvx failed (uplo = 'L')")
    X_rf = X

    AP_in = AP
    B_in = B
    X = 0.0_wp
    call mfi_zppsvx(AP_in, B_in, X, RCOND_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_zppsvx (uplo = 'L')")

    ! b may have more rows than n (n is derived from ap)
    Bn = 0.0_wp
    Bn(1:N,:) = B
    Xn = 0.0_wp
    AP_in = AP
    call mfi_zppsvx(AP_in, Bn, Xn, RCOND_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(Xn(1:N,:) - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_zppsvx with extra b rows")

    ! fact='F' with equed='N' does not require s
    AP_in = AP_rf
    B_in = B
    X = 0.0_wp
    equed = 'N'
    call mfi_ppsvx(AP_in, B_in, X, RCOND_mfi, fact='F', equed=equed, afp=AFP_rf, &
                 info=info_mfi)
    call assert(info_mfi == 0, "mfi_ppsvx failed for fact='F', equed='N'")

    ! Short arrays are rejected by the wrapper
    AP_in = AP
    B_in = B
    call mfi_ppsvx(AP_in, B_in, X(1:1,1:1), RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_ppsvx")

    ! Error paths
    AP_in = 0.0_wp
    B_in = B
    X = 0.0_wp
    call mfi_zppsvx(AP_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi > 0 .and. RCOND_mfi == 0.0_wp, &
        "non positive definite matrix not reported by mfi_zppsvx")

    AP_in = AP
    B_in = B
    call mfi_ppsvx(AP_in, B_in, X, RCOND_mfi, fact='F', info=info_mfi)
    call assert(info_mfi == -1001, "missing afp not rejected by mfi_ppsvx")

    equed = 'Y'
    call mfi_ppsvx(AP_in, B_in, X, RCOND_mfi, fact='F', equed=equed, afp=AFP_rf, &
                 info=info_mfi)
    call assert(info_mfi == -1001, "missing s with equed='Y' not rejected by mfi_ppsvx")

    call mfi_ppsvx(AP_in, B_in, X, RCOND_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_ppsvx")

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


