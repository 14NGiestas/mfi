  program test_pbsvx_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: spbsvx, dpbsvx, cpbsvx, zpbsvx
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
 call test_spbsvx_gpu 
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
        "testing [31ms[0m mfi_pbsvx ([32mGPU[0m) against [31mspbsvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dpbsvx_gpu 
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
        "testing [32md[0m mfi_pbsvx ([32mGPU[0m) against [32mdpbsvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cpbsvx_gpu 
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
        "testing [34mc[0m mfi_pbsvx ([32mGPU[0m) against [34mcpbsvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zpbsvx_gpu 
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
        "testing [33mz[0m mfi_pbsvx ([32mGPU[0m) against [33mzpbsvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_spbsvx_gpu
    use f77_lapack, only: spbsvx, f77_pbsvx
    use mfi_blas
    use mfi_lapack, only: mfi_pbsvx, mfi_spbsvx

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2, KD = 1, LDAB = KD + 1
    real(REAL32) :: A(N,N), AB(LDAB,N), AB_in(LDAB,N), AB_rf(LDAB,N)
    real(REAL32) :: AFB(LDAB,N), AFB_rf(LDAB,N), AFB_mfi(LDAB,N)
    real(REAL32) :: B(N,NRHS), B_in(N,NRHS), B_rf(N,NRHS)
    real(REAL32) :: X(N,NRHS), X_rf(N,NRHS)
    real(REAL32) :: S(N), S_rf(N), FERR(NRHS), BERR(NRHS)
    real(REAL32) :: FERR_rf(NRHS), BERR_rf(NRHS), RCOND_rf, RCOND_mfi, tol
    character :: equed, equed_rf
    real(REAL32) :: work(3*N)
    integer :: iwork(N)
    integer :: i, j, info_rf, info_mfi
    logical :: afb_ok

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    S = 0.0_wp
    S_rf = 0.0_wp

    ! Symmetric positive definite banded matrix and two right-hand sides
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
    ! Pack the upper band: AB(KD+1+i-j, j) = A(i,j)
    AB = 0.0_wp
    do j = 1, N
        do i = max(1, j-KD), j
            AB(KD+1+i-j, j) = A(i,j)
        end do
    end do

    ! Reference: f77 driver, fact = 'N', uplo = 'U'
    AB_in = AB
    B_in = B
    equed_rf = 'N'
    call spbsvx('N', 'U', N, KD, NRHS, AB_in, LDAB, AFB, LDAB, equed_rf, &
                 S_rf, B_in, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, &
                 iwork, info_rf)
    call assert(info_rf == 0, "f77 spbsvx failed")
    X_rf = X
    AFB_rf = AFB

    ! mfi short form
    AB_in = AB
    B_in = B
    X = 0.0_wp
    call mfi_spbsvx(AB_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_spbsvx")

    ! mfi full form, fact = 'N'
    AB_in = AB
    B_in = B
    X = 0.0_wp
    AFB_mfi = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, uplo='U', fact='N', afb=AFB_mfi, &
                 ferr=FERR, berr=BERR, info=info_mfi)
    ! Only the stored band positions of AFB are meaningful
    afb_ok = .true.
    do j = 1, N
        do i = max(1, j-KD), j
            afb_ok = afb_ok .and. &
                abs(AFB_mfi(KD+1+i-j,j) - AFB_rf(KD+1+i-j,j)) <= tol * max(1.0_wp, maxval(abs(A)))
        end do
    end do
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. afb_ok .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_pbsvx")

    ! Badly scaled matrix to exercise the equilibration path, fact = 'E'
    A(1,:) = A(1,:) * 1.0e4_wp
    A(:,1) = A(:,1) * 1.0e4_wp
    AB = 0.0_wp
    do j = 1, N
        do i = max(1, j-KD), j
            AB(KD+1+i-j, j) = A(i,j)
        end do
    end do
    AB_in = AB
    B_in = B
    equed_rf = 'N'
    S_rf = 0.0_wp
    call spbsvx('E', 'U', N, KD, NRHS, AB_in, LDAB, AFB, LDAB, equed_rf, &
                 S_rf, B_in, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, &
                 iwork, info_rf)
    call assert(info_rf == 0, "f77 spbsvx failed (fact = 'E')")
    call assert(equed_rf == 'Y', "equilibration did not trigger for spbsvx")
    X_rf = X
    AFB_rf = AFB
    B_rf = B_in
    AB_rf = AB_in

    AB_in = AB
    B_in = B
    X = 0.0_wp
    AFB_mfi = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    S = 0.0_wp
    equed = 'N'
    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, uplo='U', fact='E', equed=equed, &
                 s=S, afb=AFB_mfi, ferr=FERR, berr=BERR, info=info_mfi)
    afb_ok = .true.
    do j = 1, N
        do i = max(1, j-KD), j
            afb_ok = afb_ok .and. &
                abs(AFB_mfi(KD+1+i-j,j) - AFB_rf(KD+1+i-j,j)) <= tol * max(1.0_wp, maxval(abs(AB_rf)))
        end do
    end do
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol * max(1.0_wp, maxval(abs(B_rf)))) .and. &
        all(abs(AB_in - AB_rf) <= tol * max(1.0_wp, maxval(abs(AB_rf)))) .and. &
        afb_ok .and. equed == equed_rf .and. &
        all(abs(S - S_rf) <= tol * max(1.0_wp, maxval(abs(S_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_pbsvx (fact = 'E')")

    ! Reuse the factorization, fact = 'F'
    AB_in = AB_rf
    B_in = B
    call spbsvx('F', 'U', N, KD, NRHS, AB_in, LDAB, AFB_rf, LDAB, equed_rf, &
                 S_rf, B_in, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, &
                 iwork, info_rf)
    call assert(info_rf == 0, "f77 spbsvx failed (fact = 'F')")
    X_rf = X
    B_rf = B_in

    AB_in = AB_rf
    B_in = B
    X = 0.0_wp
    equed = equed_rf
    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, uplo='U', fact='F', equed=equed, &
                 s=S_rf, afb=AFB_rf, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol * max(1.0_wp, maxval(abs(B_rf)))) .and. &
        equed == equed_rf, "different results for mfi_pbsvx (fact = 'F')")

    ! fact='F' with equed='N' does not require s
    AB_in = AB_rf
    B_in = B
    X = 0.0_wp
    equed = 'N'
    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, fact='F', equed=equed, afb=AFB_rf, &
                 info=info_mfi)
    call assert(info_mfi == 0, "mfi_pbsvx failed for fact='F', equed='N'")

    ! Lower triangle
    A = 0.0_wp
    do i = 1, N
        A(i,i) = 10.0_wp + i
        if (i < N) A(i,i+1) = 1.0_wp
        if (i < N) A(i+1,i) = 1.0_wp
    end do
    ! Pack the lower band: AB(1+i-j, j) = A(i,j)
    AB = 0.0_wp
    do j = 1, N
        do i = j, min(N, j+KD)
            AB(1+i-j, j) = A(i,j)
        end do
    end do
    AB_in = AB
    B_in = B
    call spbsvx('N', 'L', N, KD, NRHS, AB_in, LDAB, AFB, LDAB, equed_rf, &
                 S_rf, B_in, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, &
                 iwork, info_rf)
    call assert(info_rf == 0, "f77 spbsvx failed (uplo = 'L')")
    X_rf = X

    AB_in = AB
    B_in = B
    X = 0.0_wp
    call mfi_spbsvx(AB_in, B_in, X, RCOND_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_spbsvx (uplo = 'L')")

    ! Error paths
    AB_in = 0.0_wp
    B_in = B
    X = 0.0_wp
    call mfi_spbsvx(AB_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi > 0 .and. RCOND_mfi == 0.0_wp, &
        "non positive definite matrix not reported by mfi_spbsvx")

    AB_in = AB
    B_in = B
    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, fact='F', info=info_mfi)
    call assert(info_mfi == -1001, "missing afb not rejected by mfi_pbsvx")

    equed = 'Y'
    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, fact='F', equed=equed, afb=AFB_rf, &
                 info=info_mfi)
    call assert(info_mfi == -1001, "missing s with equed='Y' not rejected by mfi_pbsvx")

    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_pbsvx")

    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, fact='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid fact not rejected by mfi_pbsvx")

    call mfi_pbsvx(AB_in, B_in, X(1:1,1:1), RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_pbsvx")

    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, afb=AFB_mfi(1:1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short afb not rejected by mfi_pbsvx")

    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, s=S(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short s not rejected by mfi_pbsvx")

    call mfi_force_cpu()
end subroutine
subroutine test_dpbsvx_gpu
    use f77_lapack, only: dpbsvx, f77_pbsvx
    use mfi_blas
    use mfi_lapack, only: mfi_pbsvx, mfi_dpbsvx

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2, KD = 1, LDAB = KD + 1
    real(REAL64) :: A(N,N), AB(LDAB,N), AB_in(LDAB,N), AB_rf(LDAB,N)
    real(REAL64) :: AFB(LDAB,N), AFB_rf(LDAB,N), AFB_mfi(LDAB,N)
    real(REAL64) :: B(N,NRHS), B_in(N,NRHS), B_rf(N,NRHS)
    real(REAL64) :: X(N,NRHS), X_rf(N,NRHS)
    real(REAL64) :: S(N), S_rf(N), FERR(NRHS), BERR(NRHS)
    real(REAL64) :: FERR_rf(NRHS), BERR_rf(NRHS), RCOND_rf, RCOND_mfi, tol
    character :: equed, equed_rf
    real(REAL64) :: work(3*N)
    integer :: iwork(N)
    integer :: i, j, info_rf, info_mfi
    logical :: afb_ok

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    S = 0.0_wp
    S_rf = 0.0_wp

    ! Symmetric positive definite banded matrix and two right-hand sides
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
    ! Pack the upper band: AB(KD+1+i-j, j) = A(i,j)
    AB = 0.0_wp
    do j = 1, N
        do i = max(1, j-KD), j
            AB(KD+1+i-j, j) = A(i,j)
        end do
    end do

    ! Reference: f77 driver, fact = 'N', uplo = 'U'
    AB_in = AB
    B_in = B
    equed_rf = 'N'
    call dpbsvx('N', 'U', N, KD, NRHS, AB_in, LDAB, AFB, LDAB, equed_rf, &
                 S_rf, B_in, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, &
                 iwork, info_rf)
    call assert(info_rf == 0, "f77 dpbsvx failed")
    X_rf = X
    AFB_rf = AFB

    ! mfi short form
    AB_in = AB
    B_in = B
    X = 0.0_wp
    call mfi_dpbsvx(AB_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_dpbsvx")

    ! mfi full form, fact = 'N'
    AB_in = AB
    B_in = B
    X = 0.0_wp
    AFB_mfi = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, uplo='U', fact='N', afb=AFB_mfi, &
                 ferr=FERR, berr=BERR, info=info_mfi)
    ! Only the stored band positions of AFB are meaningful
    afb_ok = .true.
    do j = 1, N
        do i = max(1, j-KD), j
            afb_ok = afb_ok .and. &
                abs(AFB_mfi(KD+1+i-j,j) - AFB_rf(KD+1+i-j,j)) <= tol * max(1.0_wp, maxval(abs(A)))
        end do
    end do
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. afb_ok .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_pbsvx")

    ! Badly scaled matrix to exercise the equilibration path, fact = 'E'
    A(1,:) = A(1,:) * 1.0e4_wp
    A(:,1) = A(:,1) * 1.0e4_wp
    AB = 0.0_wp
    do j = 1, N
        do i = max(1, j-KD), j
            AB(KD+1+i-j, j) = A(i,j)
        end do
    end do
    AB_in = AB
    B_in = B
    equed_rf = 'N'
    S_rf = 0.0_wp
    call dpbsvx('E', 'U', N, KD, NRHS, AB_in, LDAB, AFB, LDAB, equed_rf, &
                 S_rf, B_in, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, &
                 iwork, info_rf)
    call assert(info_rf == 0, "f77 dpbsvx failed (fact = 'E')")
    call assert(equed_rf == 'Y', "equilibration did not trigger for dpbsvx")
    X_rf = X
    AFB_rf = AFB
    B_rf = B_in
    AB_rf = AB_in

    AB_in = AB
    B_in = B
    X = 0.0_wp
    AFB_mfi = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    S = 0.0_wp
    equed = 'N'
    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, uplo='U', fact='E', equed=equed, &
                 s=S, afb=AFB_mfi, ferr=FERR, berr=BERR, info=info_mfi)
    afb_ok = .true.
    do j = 1, N
        do i = max(1, j-KD), j
            afb_ok = afb_ok .and. &
                abs(AFB_mfi(KD+1+i-j,j) - AFB_rf(KD+1+i-j,j)) <= tol * max(1.0_wp, maxval(abs(AB_rf)))
        end do
    end do
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol * max(1.0_wp, maxval(abs(B_rf)))) .and. &
        all(abs(AB_in - AB_rf) <= tol * max(1.0_wp, maxval(abs(AB_rf)))) .and. &
        afb_ok .and. equed == equed_rf .and. &
        all(abs(S - S_rf) <= tol * max(1.0_wp, maxval(abs(S_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_pbsvx (fact = 'E')")

    ! Reuse the factorization, fact = 'F'
    AB_in = AB_rf
    B_in = B
    call dpbsvx('F', 'U', N, KD, NRHS, AB_in, LDAB, AFB_rf, LDAB, equed_rf, &
                 S_rf, B_in, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, &
                 iwork, info_rf)
    call assert(info_rf == 0, "f77 dpbsvx failed (fact = 'F')")
    X_rf = X
    B_rf = B_in

    AB_in = AB_rf
    B_in = B
    X = 0.0_wp
    equed = equed_rf
    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, uplo='U', fact='F', equed=equed, &
                 s=S_rf, afb=AFB_rf, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol * max(1.0_wp, maxval(abs(B_rf)))) .and. &
        equed == equed_rf, "different results for mfi_pbsvx (fact = 'F')")

    ! fact='F' with equed='N' does not require s
    AB_in = AB_rf
    B_in = B
    X = 0.0_wp
    equed = 'N'
    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, fact='F', equed=equed, afb=AFB_rf, &
                 info=info_mfi)
    call assert(info_mfi == 0, "mfi_pbsvx failed for fact='F', equed='N'")

    ! Lower triangle
    A = 0.0_wp
    do i = 1, N
        A(i,i) = 10.0_wp + i
        if (i < N) A(i,i+1) = 1.0_wp
        if (i < N) A(i+1,i) = 1.0_wp
    end do
    ! Pack the lower band: AB(1+i-j, j) = A(i,j)
    AB = 0.0_wp
    do j = 1, N
        do i = j, min(N, j+KD)
            AB(1+i-j, j) = A(i,j)
        end do
    end do
    AB_in = AB
    B_in = B
    call dpbsvx('N', 'L', N, KD, NRHS, AB_in, LDAB, AFB, LDAB, equed_rf, &
                 S_rf, B_in, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, &
                 iwork, info_rf)
    call assert(info_rf == 0, "f77 dpbsvx failed (uplo = 'L')")
    X_rf = X

    AB_in = AB
    B_in = B
    X = 0.0_wp
    call mfi_dpbsvx(AB_in, B_in, X, RCOND_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_dpbsvx (uplo = 'L')")

    ! Error paths
    AB_in = 0.0_wp
    B_in = B
    X = 0.0_wp
    call mfi_dpbsvx(AB_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi > 0 .and. RCOND_mfi == 0.0_wp, &
        "non positive definite matrix not reported by mfi_dpbsvx")

    AB_in = AB
    B_in = B
    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, fact='F', info=info_mfi)
    call assert(info_mfi == -1001, "missing afb not rejected by mfi_pbsvx")

    equed = 'Y'
    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, fact='F', equed=equed, afb=AFB_rf, &
                 info=info_mfi)
    call assert(info_mfi == -1001, "missing s with equed='Y' not rejected by mfi_pbsvx")

    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_pbsvx")

    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, fact='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid fact not rejected by mfi_pbsvx")

    call mfi_pbsvx(AB_in, B_in, X(1:1,1:1), RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_pbsvx")

    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, afb=AFB_mfi(1:1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short afb not rejected by mfi_pbsvx")

    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, s=S(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short s not rejected by mfi_pbsvx")

    call mfi_force_cpu()
end subroutine
subroutine test_cpbsvx_gpu
    use f77_lapack, only: cpbsvx, f77_pbsvx
    use mfi_blas
    use mfi_lapack, only: mfi_pbsvx, mfi_cpbsvx

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2, KD = 1, LDAB = KD + 1
    complex(REAL32) :: A(N,N), AB(LDAB,N), AB_in(LDAB,N), AB_rf(LDAB,N)
    complex(REAL32) :: AFB(LDAB,N), AFB_rf(LDAB,N), AFB_mfi(LDAB,N)
    complex(REAL32) :: B(N,NRHS), B_in(N,NRHS), B_rf(N,NRHS)
    complex(REAL32) :: X(N,NRHS), X_rf(N,NRHS)
    real(REAL32) :: S(N), S_rf(N), FERR(NRHS), BERR(NRHS)
    real(REAL32) :: FERR_rf(NRHS), BERR_rf(NRHS), RCOND_rf, RCOND_mfi, tol
    character :: equed, equed_rf
    complex(REAL32) :: work(2*N)
    real(REAL32) :: rwork(N)
    integer :: i, j, info_rf, info_mfi
    logical :: afb_ok

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    S = 0.0_wp
    S_rf = 0.0_wp

    ! Symmetric positive definite banded matrix and two right-hand sides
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
    ! Pack the upper band: AB(KD+1+i-j, j) = A(i,j)
    AB = 0.0_wp
    do j = 1, N
        do i = max(1, j-KD), j
            AB(KD+1+i-j, j) = A(i,j)
        end do
    end do

    ! Reference: f77 driver, fact = 'N', uplo = 'U'
    AB_in = AB
    B_in = B
    equed_rf = 'N'
    call cpbsvx('N', 'U', N, KD, NRHS, AB_in, LDAB, AFB, LDAB, equed_rf, &
                 S_rf, B_in, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, &
                 rwork, info_rf)
    call assert(info_rf == 0, "f77 cpbsvx failed")
    X_rf = X
    AFB_rf = AFB

    ! mfi short form
    AB_in = AB
    B_in = B
    X = 0.0_wp
    call mfi_cpbsvx(AB_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_cpbsvx")

    ! mfi full form, fact = 'N'
    AB_in = AB
    B_in = B
    X = 0.0_wp
    AFB_mfi = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, uplo='U', fact='N', afb=AFB_mfi, &
                 ferr=FERR, berr=BERR, info=info_mfi)
    ! Only the stored band positions of AFB are meaningful
    afb_ok = .true.
    do j = 1, N
        do i = max(1, j-KD), j
            afb_ok = afb_ok .and. &
                abs(AFB_mfi(KD+1+i-j,j) - AFB_rf(KD+1+i-j,j)) <= tol * max(1.0_wp, maxval(abs(A)))
        end do
    end do
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. afb_ok .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_pbsvx")

    ! Badly scaled matrix to exercise the equilibration path, fact = 'E'
    A(1,:) = A(1,:) * 1.0e4_wp
    A(:,1) = A(:,1) * 1.0e4_wp
    AB = 0.0_wp
    do j = 1, N
        do i = max(1, j-KD), j
            AB(KD+1+i-j, j) = A(i,j)
        end do
    end do
    AB_in = AB
    B_in = B
    equed_rf = 'N'
    S_rf = 0.0_wp
    call cpbsvx('E', 'U', N, KD, NRHS, AB_in, LDAB, AFB, LDAB, equed_rf, &
                 S_rf, B_in, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, &
                 rwork, info_rf)
    call assert(info_rf == 0, "f77 cpbsvx failed (fact = 'E')")
    call assert(equed_rf == 'Y', "equilibration did not trigger for cpbsvx")
    X_rf = X
    AFB_rf = AFB
    B_rf = B_in
    AB_rf = AB_in

    AB_in = AB
    B_in = B
    X = 0.0_wp
    AFB_mfi = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    S = 0.0_wp
    equed = 'N'
    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, uplo='U', fact='E', equed=equed, &
                 s=S, afb=AFB_mfi, ferr=FERR, berr=BERR, info=info_mfi)
    afb_ok = .true.
    do j = 1, N
        do i = max(1, j-KD), j
            afb_ok = afb_ok .and. &
                abs(AFB_mfi(KD+1+i-j,j) - AFB_rf(KD+1+i-j,j)) <= tol * max(1.0_wp, maxval(abs(AB_rf)))
        end do
    end do
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol * max(1.0_wp, maxval(abs(B_rf)))) .and. &
        all(abs(AB_in - AB_rf) <= tol * max(1.0_wp, maxval(abs(AB_rf)))) .and. &
        afb_ok .and. equed == equed_rf .and. &
        all(abs(S - S_rf) <= tol * max(1.0_wp, maxval(abs(S_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_pbsvx (fact = 'E')")

    ! Reuse the factorization, fact = 'F'
    AB_in = AB_rf
    B_in = B
    call cpbsvx('F', 'U', N, KD, NRHS, AB_in, LDAB, AFB_rf, LDAB, equed_rf, &
                 S_rf, B_in, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, &
                 rwork, info_rf)
    call assert(info_rf == 0, "f77 cpbsvx failed (fact = 'F')")
    X_rf = X
    B_rf = B_in

    AB_in = AB_rf
    B_in = B
    X = 0.0_wp
    equed = equed_rf
    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, uplo='U', fact='F', equed=equed, &
                 s=S_rf, afb=AFB_rf, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol * max(1.0_wp, maxval(abs(B_rf)))) .and. &
        equed == equed_rf, "different results for mfi_pbsvx (fact = 'F')")

    ! fact='F' with equed='N' does not require s
    AB_in = AB_rf
    B_in = B
    X = 0.0_wp
    equed = 'N'
    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, fact='F', equed=equed, afb=AFB_rf, &
                 info=info_mfi)
    call assert(info_mfi == 0, "mfi_pbsvx failed for fact='F', equed='N'")

    ! Lower triangle
    A = 0.0_wp
    do i = 1, N
        A(i,i) = 10.0_wp + i
        if (i < N) A(i,i+1) = 1.0_wp
        if (i < N) A(i+1,i) = 1.0_wp
    end do
    ! Pack the lower band: AB(1+i-j, j) = A(i,j)
    AB = 0.0_wp
    do j = 1, N
        do i = j, min(N, j+KD)
            AB(1+i-j, j) = A(i,j)
        end do
    end do
    AB_in = AB
    B_in = B
    call cpbsvx('N', 'L', N, KD, NRHS, AB_in, LDAB, AFB, LDAB, equed_rf, &
                 S_rf, B_in, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, &
                 rwork, info_rf)
    call assert(info_rf == 0, "f77 cpbsvx failed (uplo = 'L')")
    X_rf = X

    AB_in = AB
    B_in = B
    X = 0.0_wp
    call mfi_cpbsvx(AB_in, B_in, X, RCOND_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_cpbsvx (uplo = 'L')")

    ! Error paths
    AB_in = 0.0_wp
    B_in = B
    X = 0.0_wp
    call mfi_cpbsvx(AB_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi > 0 .and. RCOND_mfi == 0.0_wp, &
        "non positive definite matrix not reported by mfi_cpbsvx")

    AB_in = AB
    B_in = B
    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, fact='F', info=info_mfi)
    call assert(info_mfi == -1001, "missing afb not rejected by mfi_pbsvx")

    equed = 'Y'
    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, fact='F', equed=equed, afb=AFB_rf, &
                 info=info_mfi)
    call assert(info_mfi == -1001, "missing s with equed='Y' not rejected by mfi_pbsvx")

    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_pbsvx")

    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, fact='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid fact not rejected by mfi_pbsvx")

    call mfi_pbsvx(AB_in, B_in, X(1:1,1:1), RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_pbsvx")

    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, afb=AFB_mfi(1:1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short afb not rejected by mfi_pbsvx")

    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, s=S(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short s not rejected by mfi_pbsvx")

    call mfi_force_cpu()
end subroutine
subroutine test_zpbsvx_gpu
    use f77_lapack, only: zpbsvx, f77_pbsvx
    use mfi_blas
    use mfi_lapack, only: mfi_pbsvx, mfi_zpbsvx

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2, KD = 1, LDAB = KD + 1
    complex(REAL64) :: A(N,N), AB(LDAB,N), AB_in(LDAB,N), AB_rf(LDAB,N)
    complex(REAL64) :: AFB(LDAB,N), AFB_rf(LDAB,N), AFB_mfi(LDAB,N)
    complex(REAL64) :: B(N,NRHS), B_in(N,NRHS), B_rf(N,NRHS)
    complex(REAL64) :: X(N,NRHS), X_rf(N,NRHS)
    real(REAL64) :: S(N), S_rf(N), FERR(NRHS), BERR(NRHS)
    real(REAL64) :: FERR_rf(NRHS), BERR_rf(NRHS), RCOND_rf, RCOND_mfi, tol
    character :: equed, equed_rf
    complex(REAL64) :: work(2*N)
    real(REAL64) :: rwork(N)
    integer :: i, j, info_rf, info_mfi
    logical :: afb_ok

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    S = 0.0_wp
    S_rf = 0.0_wp

    ! Symmetric positive definite banded matrix and two right-hand sides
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
    ! Pack the upper band: AB(KD+1+i-j, j) = A(i,j)
    AB = 0.0_wp
    do j = 1, N
        do i = max(1, j-KD), j
            AB(KD+1+i-j, j) = A(i,j)
        end do
    end do

    ! Reference: f77 driver, fact = 'N', uplo = 'U'
    AB_in = AB
    B_in = B
    equed_rf = 'N'
    call zpbsvx('N', 'U', N, KD, NRHS, AB_in, LDAB, AFB, LDAB, equed_rf, &
                 S_rf, B_in, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, &
                 rwork, info_rf)
    call assert(info_rf == 0, "f77 zpbsvx failed")
    X_rf = X
    AFB_rf = AFB

    ! mfi short form
    AB_in = AB
    B_in = B
    X = 0.0_wp
    call mfi_zpbsvx(AB_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_zpbsvx")

    ! mfi full form, fact = 'N'
    AB_in = AB
    B_in = B
    X = 0.0_wp
    AFB_mfi = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, uplo='U', fact='N', afb=AFB_mfi, &
                 ferr=FERR, berr=BERR, info=info_mfi)
    ! Only the stored band positions of AFB are meaningful
    afb_ok = .true.
    do j = 1, N
        do i = max(1, j-KD), j
            afb_ok = afb_ok .and. &
                abs(AFB_mfi(KD+1+i-j,j) - AFB_rf(KD+1+i-j,j)) <= tol * max(1.0_wp, maxval(abs(A)))
        end do
    end do
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. afb_ok .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_pbsvx")

    ! Badly scaled matrix to exercise the equilibration path, fact = 'E'
    A(1,:) = A(1,:) * 1.0e4_wp
    A(:,1) = A(:,1) * 1.0e4_wp
    AB = 0.0_wp
    do j = 1, N
        do i = max(1, j-KD), j
            AB(KD+1+i-j, j) = A(i,j)
        end do
    end do
    AB_in = AB
    B_in = B
    equed_rf = 'N'
    S_rf = 0.0_wp
    call zpbsvx('E', 'U', N, KD, NRHS, AB_in, LDAB, AFB, LDAB, equed_rf, &
                 S_rf, B_in, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, &
                 rwork, info_rf)
    call assert(info_rf == 0, "f77 zpbsvx failed (fact = 'E')")
    call assert(equed_rf == 'Y', "equilibration did not trigger for zpbsvx")
    X_rf = X
    AFB_rf = AFB
    B_rf = B_in
    AB_rf = AB_in

    AB_in = AB
    B_in = B
    X = 0.0_wp
    AFB_mfi = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    S = 0.0_wp
    equed = 'N'
    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, uplo='U', fact='E', equed=equed, &
                 s=S, afb=AFB_mfi, ferr=FERR, berr=BERR, info=info_mfi)
    afb_ok = .true.
    do j = 1, N
        do i = max(1, j-KD), j
            afb_ok = afb_ok .and. &
                abs(AFB_mfi(KD+1+i-j,j) - AFB_rf(KD+1+i-j,j)) <= tol * max(1.0_wp, maxval(abs(AB_rf)))
        end do
    end do
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol * max(1.0_wp, maxval(abs(B_rf)))) .and. &
        all(abs(AB_in - AB_rf) <= tol * max(1.0_wp, maxval(abs(AB_rf)))) .and. &
        afb_ok .and. equed == equed_rf .and. &
        all(abs(S - S_rf) <= tol * max(1.0_wp, maxval(abs(S_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_pbsvx (fact = 'E')")

    ! Reuse the factorization, fact = 'F'
    AB_in = AB_rf
    B_in = B
    call zpbsvx('F', 'U', N, KD, NRHS, AB_in, LDAB, AFB_rf, LDAB, equed_rf, &
                 S_rf, B_in, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, &
                 rwork, info_rf)
    call assert(info_rf == 0, "f77 zpbsvx failed (fact = 'F')")
    X_rf = X
    B_rf = B_in

    AB_in = AB_rf
    B_in = B
    X = 0.0_wp
    equed = equed_rf
    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, uplo='U', fact='F', equed=equed, &
                 s=S_rf, afb=AFB_rf, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol * max(1.0_wp, maxval(abs(B_rf)))) .and. &
        equed == equed_rf, "different results for mfi_pbsvx (fact = 'F')")

    ! fact='F' with equed='N' does not require s
    AB_in = AB_rf
    B_in = B
    X = 0.0_wp
    equed = 'N'
    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, fact='F', equed=equed, afb=AFB_rf, &
                 info=info_mfi)
    call assert(info_mfi == 0, "mfi_pbsvx failed for fact='F', equed='N'")

    ! Lower triangle
    A = 0.0_wp
    do i = 1, N
        A(i,i) = 10.0_wp + i
        if (i < N) A(i,i+1) = 1.0_wp
        if (i < N) A(i+1,i) = 1.0_wp
    end do
    ! Pack the lower band: AB(1+i-j, j) = A(i,j)
    AB = 0.0_wp
    do j = 1, N
        do i = j, min(N, j+KD)
            AB(1+i-j, j) = A(i,j)
        end do
    end do
    AB_in = AB
    B_in = B
    call zpbsvx('N', 'L', N, KD, NRHS, AB_in, LDAB, AFB, LDAB, equed_rf, &
                 S_rf, B_in, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, &
                 rwork, info_rf)
    call assert(info_rf == 0, "f77 zpbsvx failed (uplo = 'L')")
    X_rf = X

    AB_in = AB
    B_in = B
    X = 0.0_wp
    call mfi_zpbsvx(AB_in, B_in, X, RCOND_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_zpbsvx (uplo = 'L')")

    ! Error paths
    AB_in = 0.0_wp
    B_in = B
    X = 0.0_wp
    call mfi_zpbsvx(AB_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi > 0 .and. RCOND_mfi == 0.0_wp, &
        "non positive definite matrix not reported by mfi_zpbsvx")

    AB_in = AB
    B_in = B
    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, fact='F', info=info_mfi)
    call assert(info_mfi == -1001, "missing afb not rejected by mfi_pbsvx")

    equed = 'Y'
    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, fact='F', equed=equed, afb=AFB_rf, &
                 info=info_mfi)
    call assert(info_mfi == -1001, "missing s with equed='Y' not rejected by mfi_pbsvx")

    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_pbsvx")

    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, fact='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid fact not rejected by mfi_pbsvx")

    call mfi_pbsvx(AB_in, B_in, X(1:1,1:1), RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_pbsvx")

    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, afb=AFB_mfi(1:1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short afb not rejected by mfi_pbsvx")

    call mfi_pbsvx(AB_in, B_in, X, RCOND_mfi, s=S(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short s not rejected by mfi_pbsvx")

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


