  program test_posvx_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sposvx, dposvx, cposvx, zposvx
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
 call test_sposvx_gpu 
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
        "testing [31ms[0m mfi_posvx ([32mGPU[0m) against [31msposvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dposvx_gpu 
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
        "testing [32md[0m mfi_posvx ([32mGPU[0m) against [32mdposvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cposvx_gpu 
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
        "testing [34mc[0m mfi_posvx ([32mGPU[0m) against [34mcposvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zposvx_gpu 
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
        "testing [33mz[0m mfi_posvx ([32mGPU[0m) against [33mzposvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sposvx_gpu
    use f77_lapack, only: sposvx, f77_posvx
    use mfi_blas
    use mfi_lapack, only: mfi_posvx, mfi_sposvx

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2
    real(REAL32) :: A(N,N), A_bs(N,N), A_in(N,N), A_rf(N,N)
    real(REAL32) :: AF(N,N), AF_rf(N,N), AF_mfi(N,N)
    real(REAL32) :: B(N,NRHS), B_in(N,NRHS), B_rf(N,NRHS)
    real(REAL32) :: X(N,NRHS), X_rf(N,NRHS)
    real(REAL32) :: S(N), S_rf(N), FERR(NRHS), BERR(NRHS)
    real(REAL32) :: FERR_rf(NRHS), BERR_rf(NRHS), RCOND_rf, RCOND_mfi, tol
    character :: equed, equed_rf
    real(REAL32) :: work(3*N)
    integer :: iwork(N)
    integer :: i, j, info_rf, info_mfi
    logical :: af_ok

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

    ! Reference: f77 driver, fact = 'N', uplo = 'U'
    A_in = A
    B_in = B
    equed_rf = 'N'
    call sposvx('N', 'U', N, NRHS, A_in, N, AF, N, equed_rf, S_rf, B_in, N, &
                 X, N, RCOND_rf, FERR_rf, BERR_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 sposvx failed")
    X_rf = X
    AF_rf = AF

    ! mfi short form
    A_in = A
    B_in = B
    X = 0.0_wp
    call mfi_sposvx(A_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_sposvx")

    ! mfi full form, fact = 'N'
    A_in = A
    B_in = B
    X = 0.0_wp
    AF_mfi = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    S = 0.0_wp
    equed = 'N'
    call mfi_posvx(A_in, B_in, X, RCOND_mfi, uplo='U', fact='N', equed=equed, &
                 s=S, af=AF_mfi, ferr=FERR, berr=BERR, info=info_mfi)
    af_ok = .true.
    do j = 1, N
        do i = 1, j
            af_ok = af_ok .and. abs(AF_mfi(i,j) - AF_rf(i,j)) <= tol * max(1.0_wp, maxval(abs(A)))
        end do
    end do
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        af_ok .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_posvx")

    ! Mildly badly scaled matrix to exercise the equilibration path, fact = 'E'
    A_bs = A
    A_bs(1,:) = A_bs(1,:) * 1.0e4_wp
    A_bs(:,1) = A_bs(:,1) * 1.0e4_wp
    A_in = A_bs
    B_in = B
    equed_rf = 'N'
    S_rf = 0.0_wp
    call sposvx('E', 'U', N, NRHS, A_in, N, AF, N, equed_rf, S_rf, B_in, N, &
                 X, N, RCOND_rf, FERR_rf, BERR_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 sposvx failed (fact = 'E')")
    call assert(equed_rf == 'Y', "equilibration did not trigger for sposvx")
    X_rf = X
    AF_rf = AF
    B_rf = B_in
    A_rf = A_in

    A_in = A_bs
    B_in = B
    X = 0.0_wp
    AF_mfi = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    S = 0.0_wp
    equed = 'N'
    call mfi_posvx(A_in, B_in, X, RCOND_mfi, uplo='U', fact='E', equed=equed, &
                 s=S, af=AF_mfi, ferr=FERR, berr=BERR, info=info_mfi)
    af_ok = .true.
    do j = 1, N
        do i = 1, j
            af_ok = af_ok .and. abs(AF_mfi(i,j) - AF_rf(i,j)) <= tol * max(1.0_wp, maxval(abs(A_rf)))
        end do
    end do
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol * max(1.0_wp, maxval(abs(B_rf)))) .and. &
        all(abs(A_in - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))) .and. &
        af_ok .and. equed == equed_rf .and. &
        all(abs(S - S_rf) <= tol * max(1.0_wp, maxval(abs(S_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_posvx (fact = 'E')")

    ! Reuse the factorization, fact = 'F'
    A_in = A_rf
    B_in = B
    call sposvx('F', 'U', N, NRHS, A_in, N, AF_rf, N, equed_rf, S_rf, B_in, N, &
                 X, N, RCOND_rf, FERR_rf, BERR_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 sposvx failed (fact = 'F')")
    X_rf = X
    B_rf = B_in

    A_in = A_rf
    B_in = B
    X = 0.0_wp
    equed = equed_rf
    call mfi_posvx(A_in, B_in, X, RCOND_mfi, uplo='U', fact='F', equed=equed, &
                 s=S_rf, af=AF_rf, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol * max(1.0_wp, maxval(abs(B_rf)))) .and. &
        equed == equed_rf, "different results for mfi_posvx (fact = 'F')")

    ! Lower triangle
    A_in = A
    B_in = B
    call sposvx('N', 'L', N, NRHS, A_in, N, AF, N, equed_rf, S_rf, B_in, N, &
                 X, N, RCOND_rf, FERR_rf, BERR_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 sposvx failed (uplo = 'L')")
    X_rf = X

    A_in = A
    B_in = B
    X = 0.0_wp
    call mfi_sposvx(A_in, B_in, X, RCOND_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_sposvx (uplo = 'L')")

    ! Error paths
    A_in = 0.0_wp
    B_in = B
    X = 0.0_wp
    call mfi_sposvx(A_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi > 0 .and. RCOND_mfi == 0.0_wp, &
        "non positive definite matrix not reported by mfi_sposvx")

    A_in = A
    B_in = B
    call mfi_posvx(A_in, B_in, X, RCOND_mfi, fact='F', info=info_mfi)
    call assert(info_mfi == -1001, "missing af not rejected by mfi_posvx")

    A_in = A
    B_in = B
    equed = 'Y'
    call mfi_posvx(A_in, B_in, X, RCOND_mfi, fact='F', equed=equed, af=AF_rf, info=info_mfi)
    call assert(info_mfi == -1001, "missing s with equed='Y' not rejected by mfi_posvx")

    ! fact='F' with equed='N' does not require s
    A_in = A_rf
    B_in = B
    X = 0.0_wp
    equed = 'N'
    call mfi_posvx(A_in, B_in, X, RCOND_mfi, fact='F', equed=equed, af=AF_rf, info=info_mfi)
    call assert(info_mfi == 0, "mfi_posvx failed for fact='F', equed='N'")

    ! Invalid enum values and short arrays are rejected by the wrapper
    A_in = A
    B_in = B
    equed = 'K'
    call mfi_posvx(A_in, B_in, X, RCOND_mfi, uplo='X', equed=equed, info=info_mfi)
    call assert(info_mfi == -1001 .and. equed == 'K', &
        "invalid uplo not rejected by mfi_posvx (or equed clobbered)")

    A_in = A
    B_in = B
    call mfi_posvx(A_in, B_in, X, RCOND_mfi, fact='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid fact not rejected by mfi_posvx")

    A_in = A
    B_in = B
    call mfi_posvx(A_in(1:2,1:2), B_in, X(1:1,1:1), RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_posvx")

    call mfi_force_cpu()
end subroutine
subroutine test_dposvx_gpu
    use f77_lapack, only: dposvx, f77_posvx
    use mfi_blas
    use mfi_lapack, only: mfi_posvx, mfi_dposvx

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2
    real(REAL64) :: A(N,N), A_bs(N,N), A_in(N,N), A_rf(N,N)
    real(REAL64) :: AF(N,N), AF_rf(N,N), AF_mfi(N,N)
    real(REAL64) :: B(N,NRHS), B_in(N,NRHS), B_rf(N,NRHS)
    real(REAL64) :: X(N,NRHS), X_rf(N,NRHS)
    real(REAL64) :: S(N), S_rf(N), FERR(NRHS), BERR(NRHS)
    real(REAL64) :: FERR_rf(NRHS), BERR_rf(NRHS), RCOND_rf, RCOND_mfi, tol
    character :: equed, equed_rf
    real(REAL64) :: work(3*N)
    integer :: iwork(N)
    integer :: i, j, info_rf, info_mfi
    logical :: af_ok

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

    ! Reference: f77 driver, fact = 'N', uplo = 'U'
    A_in = A
    B_in = B
    equed_rf = 'N'
    call dposvx('N', 'U', N, NRHS, A_in, N, AF, N, equed_rf, S_rf, B_in, N, &
                 X, N, RCOND_rf, FERR_rf, BERR_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 dposvx failed")
    X_rf = X
    AF_rf = AF

    ! mfi short form
    A_in = A
    B_in = B
    X = 0.0_wp
    call mfi_dposvx(A_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_dposvx")

    ! mfi full form, fact = 'N'
    A_in = A
    B_in = B
    X = 0.0_wp
    AF_mfi = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    S = 0.0_wp
    equed = 'N'
    call mfi_posvx(A_in, B_in, X, RCOND_mfi, uplo='U', fact='N', equed=equed, &
                 s=S, af=AF_mfi, ferr=FERR, berr=BERR, info=info_mfi)
    af_ok = .true.
    do j = 1, N
        do i = 1, j
            af_ok = af_ok .and. abs(AF_mfi(i,j) - AF_rf(i,j)) <= tol * max(1.0_wp, maxval(abs(A)))
        end do
    end do
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        af_ok .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_posvx")

    ! Mildly badly scaled matrix to exercise the equilibration path, fact = 'E'
    A_bs = A
    A_bs(1,:) = A_bs(1,:) * 1.0e4_wp
    A_bs(:,1) = A_bs(:,1) * 1.0e4_wp
    A_in = A_bs
    B_in = B
    equed_rf = 'N'
    S_rf = 0.0_wp
    call dposvx('E', 'U', N, NRHS, A_in, N, AF, N, equed_rf, S_rf, B_in, N, &
                 X, N, RCOND_rf, FERR_rf, BERR_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 dposvx failed (fact = 'E')")
    call assert(equed_rf == 'Y', "equilibration did not trigger for dposvx")
    X_rf = X
    AF_rf = AF
    B_rf = B_in
    A_rf = A_in

    A_in = A_bs
    B_in = B
    X = 0.0_wp
    AF_mfi = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    S = 0.0_wp
    equed = 'N'
    call mfi_posvx(A_in, B_in, X, RCOND_mfi, uplo='U', fact='E', equed=equed, &
                 s=S, af=AF_mfi, ferr=FERR, berr=BERR, info=info_mfi)
    af_ok = .true.
    do j = 1, N
        do i = 1, j
            af_ok = af_ok .and. abs(AF_mfi(i,j) - AF_rf(i,j)) <= tol * max(1.0_wp, maxval(abs(A_rf)))
        end do
    end do
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol * max(1.0_wp, maxval(abs(B_rf)))) .and. &
        all(abs(A_in - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))) .and. &
        af_ok .and. equed == equed_rf .and. &
        all(abs(S - S_rf) <= tol * max(1.0_wp, maxval(abs(S_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_posvx (fact = 'E')")

    ! Reuse the factorization, fact = 'F'
    A_in = A_rf
    B_in = B
    call dposvx('F', 'U', N, NRHS, A_in, N, AF_rf, N, equed_rf, S_rf, B_in, N, &
                 X, N, RCOND_rf, FERR_rf, BERR_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 dposvx failed (fact = 'F')")
    X_rf = X
    B_rf = B_in

    A_in = A_rf
    B_in = B
    X = 0.0_wp
    equed = equed_rf
    call mfi_posvx(A_in, B_in, X, RCOND_mfi, uplo='U', fact='F', equed=equed, &
                 s=S_rf, af=AF_rf, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol * max(1.0_wp, maxval(abs(B_rf)))) .and. &
        equed == equed_rf, "different results for mfi_posvx (fact = 'F')")

    ! Lower triangle
    A_in = A
    B_in = B
    call dposvx('N', 'L', N, NRHS, A_in, N, AF, N, equed_rf, S_rf, B_in, N, &
                 X, N, RCOND_rf, FERR_rf, BERR_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 dposvx failed (uplo = 'L')")
    X_rf = X

    A_in = A
    B_in = B
    X = 0.0_wp
    call mfi_dposvx(A_in, B_in, X, RCOND_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_dposvx (uplo = 'L')")

    ! Error paths
    A_in = 0.0_wp
    B_in = B
    X = 0.0_wp
    call mfi_dposvx(A_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi > 0 .and. RCOND_mfi == 0.0_wp, &
        "non positive definite matrix not reported by mfi_dposvx")

    A_in = A
    B_in = B
    call mfi_posvx(A_in, B_in, X, RCOND_mfi, fact='F', info=info_mfi)
    call assert(info_mfi == -1001, "missing af not rejected by mfi_posvx")

    A_in = A
    B_in = B
    equed = 'Y'
    call mfi_posvx(A_in, B_in, X, RCOND_mfi, fact='F', equed=equed, af=AF_rf, info=info_mfi)
    call assert(info_mfi == -1001, "missing s with equed='Y' not rejected by mfi_posvx")

    ! fact='F' with equed='N' does not require s
    A_in = A_rf
    B_in = B
    X = 0.0_wp
    equed = 'N'
    call mfi_posvx(A_in, B_in, X, RCOND_mfi, fact='F', equed=equed, af=AF_rf, info=info_mfi)
    call assert(info_mfi == 0, "mfi_posvx failed for fact='F', equed='N'")

    ! Invalid enum values and short arrays are rejected by the wrapper
    A_in = A
    B_in = B
    equed = 'K'
    call mfi_posvx(A_in, B_in, X, RCOND_mfi, uplo='X', equed=equed, info=info_mfi)
    call assert(info_mfi == -1001 .and. equed == 'K', &
        "invalid uplo not rejected by mfi_posvx (or equed clobbered)")

    A_in = A
    B_in = B
    call mfi_posvx(A_in, B_in, X, RCOND_mfi, fact='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid fact not rejected by mfi_posvx")

    A_in = A
    B_in = B
    call mfi_posvx(A_in(1:2,1:2), B_in, X(1:1,1:1), RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_posvx")

    call mfi_force_cpu()
end subroutine
subroutine test_cposvx_gpu
    use f77_lapack, only: cposvx, f77_posvx
    use mfi_blas
    use mfi_lapack, only: mfi_posvx, mfi_cposvx

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2
    complex(REAL32) :: A(N,N), A_bs(N,N), A_in(N,N), A_rf(N,N)
    complex(REAL32) :: AF(N,N), AF_rf(N,N), AF_mfi(N,N)
    complex(REAL32) :: B(N,NRHS), B_in(N,NRHS), B_rf(N,NRHS)
    complex(REAL32) :: X(N,NRHS), X_rf(N,NRHS)
    real(REAL32) :: S(N), S_rf(N), FERR(NRHS), BERR(NRHS)
    real(REAL32) :: FERR_rf(NRHS), BERR_rf(NRHS), RCOND_rf, RCOND_mfi, tol
    character :: equed, equed_rf
    complex(REAL32) :: work(2*N)
    real(REAL32) :: rwork(N)
    integer :: i, j, info_rf, info_mfi
    logical :: af_ok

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

    ! Reference: f77 driver, fact = 'N', uplo = 'U'
    A_in = A
    B_in = B
    equed_rf = 'N'
    call cposvx('N', 'U', N, NRHS, A_in, N, AF, N, equed_rf, S_rf, B_in, N, &
                 X, N, RCOND_rf, FERR_rf, BERR_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 cposvx failed")
    X_rf = X
    AF_rf = AF

    ! mfi short form
    A_in = A
    B_in = B
    X = 0.0_wp
    call mfi_cposvx(A_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_cposvx")

    ! mfi full form, fact = 'N'
    A_in = A
    B_in = B
    X = 0.0_wp
    AF_mfi = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    S = 0.0_wp
    equed = 'N'
    call mfi_posvx(A_in, B_in, X, RCOND_mfi, uplo='U', fact='N', equed=equed, &
                 s=S, af=AF_mfi, ferr=FERR, berr=BERR, info=info_mfi)
    af_ok = .true.
    do j = 1, N
        do i = 1, j
            af_ok = af_ok .and. abs(AF_mfi(i,j) - AF_rf(i,j)) <= tol * max(1.0_wp, maxval(abs(A)))
        end do
    end do
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        af_ok .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_posvx")

    ! Mildly badly scaled matrix to exercise the equilibration path, fact = 'E'
    A_bs = A
    A_bs(1,:) = A_bs(1,:) * 1.0e4_wp
    A_bs(:,1) = A_bs(:,1) * 1.0e4_wp
    A_in = A_bs
    B_in = B
    equed_rf = 'N'
    S_rf = 0.0_wp
    call cposvx('E', 'U', N, NRHS, A_in, N, AF, N, equed_rf, S_rf, B_in, N, &
                 X, N, RCOND_rf, FERR_rf, BERR_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 cposvx failed (fact = 'E')")
    call assert(equed_rf == 'Y', "equilibration did not trigger for cposvx")
    X_rf = X
    AF_rf = AF
    B_rf = B_in
    A_rf = A_in

    A_in = A_bs
    B_in = B
    X = 0.0_wp
    AF_mfi = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    S = 0.0_wp
    equed = 'N'
    call mfi_posvx(A_in, B_in, X, RCOND_mfi, uplo='U', fact='E', equed=equed, &
                 s=S, af=AF_mfi, ferr=FERR, berr=BERR, info=info_mfi)
    af_ok = .true.
    do j = 1, N
        do i = 1, j
            af_ok = af_ok .and. abs(AF_mfi(i,j) - AF_rf(i,j)) <= tol * max(1.0_wp, maxval(abs(A_rf)))
        end do
    end do
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol * max(1.0_wp, maxval(abs(B_rf)))) .and. &
        all(abs(A_in - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))) .and. &
        af_ok .and. equed == equed_rf .and. &
        all(abs(S - S_rf) <= tol * max(1.0_wp, maxval(abs(S_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_posvx (fact = 'E')")

    ! Reuse the factorization, fact = 'F'
    A_in = A_rf
    B_in = B
    call cposvx('F', 'U', N, NRHS, A_in, N, AF_rf, N, equed_rf, S_rf, B_in, N, &
                 X, N, RCOND_rf, FERR_rf, BERR_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 cposvx failed (fact = 'F')")
    X_rf = X
    B_rf = B_in

    A_in = A_rf
    B_in = B
    X = 0.0_wp
    equed = equed_rf
    call mfi_posvx(A_in, B_in, X, RCOND_mfi, uplo='U', fact='F', equed=equed, &
                 s=S_rf, af=AF_rf, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol * max(1.0_wp, maxval(abs(B_rf)))) .and. &
        equed == equed_rf, "different results for mfi_posvx (fact = 'F')")

    ! Lower triangle
    A_in = A
    B_in = B
    call cposvx('N', 'L', N, NRHS, A_in, N, AF, N, equed_rf, S_rf, B_in, N, &
                 X, N, RCOND_rf, FERR_rf, BERR_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 cposvx failed (uplo = 'L')")
    X_rf = X

    A_in = A
    B_in = B
    X = 0.0_wp
    call mfi_cposvx(A_in, B_in, X, RCOND_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_cposvx (uplo = 'L')")

    ! Error paths
    A_in = 0.0_wp
    B_in = B
    X = 0.0_wp
    call mfi_cposvx(A_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi > 0 .and. RCOND_mfi == 0.0_wp, &
        "non positive definite matrix not reported by mfi_cposvx")

    A_in = A
    B_in = B
    call mfi_posvx(A_in, B_in, X, RCOND_mfi, fact='F', info=info_mfi)
    call assert(info_mfi == -1001, "missing af not rejected by mfi_posvx")

    A_in = A
    B_in = B
    equed = 'Y'
    call mfi_posvx(A_in, B_in, X, RCOND_mfi, fact='F', equed=equed, af=AF_rf, info=info_mfi)
    call assert(info_mfi == -1001, "missing s with equed='Y' not rejected by mfi_posvx")

    ! fact='F' with equed='N' does not require s
    A_in = A_rf
    B_in = B
    X = 0.0_wp
    equed = 'N'
    call mfi_posvx(A_in, B_in, X, RCOND_mfi, fact='F', equed=equed, af=AF_rf, info=info_mfi)
    call assert(info_mfi == 0, "mfi_posvx failed for fact='F', equed='N'")

    ! Invalid enum values and short arrays are rejected by the wrapper
    A_in = A
    B_in = B
    equed = 'K'
    call mfi_posvx(A_in, B_in, X, RCOND_mfi, uplo='X', equed=equed, info=info_mfi)
    call assert(info_mfi == -1001 .and. equed == 'K', &
        "invalid uplo not rejected by mfi_posvx (or equed clobbered)")

    A_in = A
    B_in = B
    call mfi_posvx(A_in, B_in, X, RCOND_mfi, fact='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid fact not rejected by mfi_posvx")

    A_in = A
    B_in = B
    call mfi_posvx(A_in(1:2,1:2), B_in, X(1:1,1:1), RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_posvx")

    call mfi_force_cpu()
end subroutine
subroutine test_zposvx_gpu
    use f77_lapack, only: zposvx, f77_posvx
    use mfi_blas
    use mfi_lapack, only: mfi_posvx, mfi_zposvx

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2
    complex(REAL64) :: A(N,N), A_bs(N,N), A_in(N,N), A_rf(N,N)
    complex(REAL64) :: AF(N,N), AF_rf(N,N), AF_mfi(N,N)
    complex(REAL64) :: B(N,NRHS), B_in(N,NRHS), B_rf(N,NRHS)
    complex(REAL64) :: X(N,NRHS), X_rf(N,NRHS)
    real(REAL64) :: S(N), S_rf(N), FERR(NRHS), BERR(NRHS)
    real(REAL64) :: FERR_rf(NRHS), BERR_rf(NRHS), RCOND_rf, RCOND_mfi, tol
    character :: equed, equed_rf
    complex(REAL64) :: work(2*N)
    real(REAL64) :: rwork(N)
    integer :: i, j, info_rf, info_mfi
    logical :: af_ok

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

    ! Reference: f77 driver, fact = 'N', uplo = 'U'
    A_in = A
    B_in = B
    equed_rf = 'N'
    call zposvx('N', 'U', N, NRHS, A_in, N, AF, N, equed_rf, S_rf, B_in, N, &
                 X, N, RCOND_rf, FERR_rf, BERR_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 zposvx failed")
    X_rf = X
    AF_rf = AF

    ! mfi short form
    A_in = A
    B_in = B
    X = 0.0_wp
    call mfi_zposvx(A_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_zposvx")

    ! mfi full form, fact = 'N'
    A_in = A
    B_in = B
    X = 0.0_wp
    AF_mfi = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    S = 0.0_wp
    equed = 'N'
    call mfi_posvx(A_in, B_in, X, RCOND_mfi, uplo='U', fact='N', equed=equed, &
                 s=S, af=AF_mfi, ferr=FERR, berr=BERR, info=info_mfi)
    af_ok = .true.
    do j = 1, N
        do i = 1, j
            af_ok = af_ok .and. abs(AF_mfi(i,j) - AF_rf(i,j)) <= tol * max(1.0_wp, maxval(abs(A)))
        end do
    end do
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        af_ok .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_posvx")

    ! Mildly badly scaled matrix to exercise the equilibration path, fact = 'E'
    A_bs = A
    A_bs(1,:) = A_bs(1,:) * 1.0e4_wp
    A_bs(:,1) = A_bs(:,1) * 1.0e4_wp
    A_in = A_bs
    B_in = B
    equed_rf = 'N'
    S_rf = 0.0_wp
    call zposvx('E', 'U', N, NRHS, A_in, N, AF, N, equed_rf, S_rf, B_in, N, &
                 X, N, RCOND_rf, FERR_rf, BERR_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 zposvx failed (fact = 'E')")
    call assert(equed_rf == 'Y', "equilibration did not trigger for zposvx")
    X_rf = X
    AF_rf = AF
    B_rf = B_in
    A_rf = A_in

    A_in = A_bs
    B_in = B
    X = 0.0_wp
    AF_mfi = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    S = 0.0_wp
    equed = 'N'
    call mfi_posvx(A_in, B_in, X, RCOND_mfi, uplo='U', fact='E', equed=equed, &
                 s=S, af=AF_mfi, ferr=FERR, berr=BERR, info=info_mfi)
    af_ok = .true.
    do j = 1, N
        do i = 1, j
            af_ok = af_ok .and. abs(AF_mfi(i,j) - AF_rf(i,j)) <= tol * max(1.0_wp, maxval(abs(A_rf)))
        end do
    end do
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol * max(1.0_wp, maxval(abs(B_rf)))) .and. &
        all(abs(A_in - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))) .and. &
        af_ok .and. equed == equed_rf .and. &
        all(abs(S - S_rf) <= tol * max(1.0_wp, maxval(abs(S_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_posvx (fact = 'E')")

    ! Reuse the factorization, fact = 'F'
    A_in = A_rf
    B_in = B
    call zposvx('F', 'U', N, NRHS, A_in, N, AF_rf, N, equed_rf, S_rf, B_in, N, &
                 X, N, RCOND_rf, FERR_rf, BERR_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 zposvx failed (fact = 'F')")
    X_rf = X
    B_rf = B_in

    A_in = A_rf
    B_in = B
    X = 0.0_wp
    equed = equed_rf
    call mfi_posvx(A_in, B_in, X, RCOND_mfi, uplo='U', fact='F', equed=equed, &
                 s=S_rf, af=AF_rf, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol * max(1.0_wp, maxval(abs(B_rf)))) .and. &
        equed == equed_rf, "different results for mfi_posvx (fact = 'F')")

    ! Lower triangle
    A_in = A
    B_in = B
    call zposvx('N', 'L', N, NRHS, A_in, N, AF, N, equed_rf, S_rf, B_in, N, &
                 X, N, RCOND_rf, FERR_rf, BERR_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 zposvx failed (uplo = 'L')")
    X_rf = X

    A_in = A
    B_in = B
    X = 0.0_wp
    call mfi_zposvx(A_in, B_in, X, RCOND_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_zposvx (uplo = 'L')")

    ! Error paths
    A_in = 0.0_wp
    B_in = B
    X = 0.0_wp
    call mfi_zposvx(A_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi > 0 .and. RCOND_mfi == 0.0_wp, &
        "non positive definite matrix not reported by mfi_zposvx")

    A_in = A
    B_in = B
    call mfi_posvx(A_in, B_in, X, RCOND_mfi, fact='F', info=info_mfi)
    call assert(info_mfi == -1001, "missing af not rejected by mfi_posvx")

    A_in = A
    B_in = B
    equed = 'Y'
    call mfi_posvx(A_in, B_in, X, RCOND_mfi, fact='F', equed=equed, af=AF_rf, info=info_mfi)
    call assert(info_mfi == -1001, "missing s with equed='Y' not rejected by mfi_posvx")

    ! fact='F' with equed='N' does not require s
    A_in = A_rf
    B_in = B
    X = 0.0_wp
    equed = 'N'
    call mfi_posvx(A_in, B_in, X, RCOND_mfi, fact='F', equed=equed, af=AF_rf, info=info_mfi)
    call assert(info_mfi == 0, "mfi_posvx failed for fact='F', equed='N'")

    ! Invalid enum values and short arrays are rejected by the wrapper
    A_in = A
    B_in = B
    equed = 'K'
    call mfi_posvx(A_in, B_in, X, RCOND_mfi, uplo='X', equed=equed, info=info_mfi)
    call assert(info_mfi == -1001 .and. equed == 'K', &
        "invalid uplo not rejected by mfi_posvx (or equed clobbered)")

    A_in = A
    B_in = B
    call mfi_posvx(A_in, B_in, X, RCOND_mfi, fact='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid fact not rejected by mfi_posvx")

    A_in = A
    B_in = B
    call mfi_posvx(A_in(1:2,1:2), B_in, X(1:1,1:1), RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_posvx")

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


