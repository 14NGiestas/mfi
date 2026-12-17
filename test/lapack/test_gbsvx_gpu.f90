  program test_gbsvx_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sgbsvx, dgbsvx, cgbsvx, zgbsvx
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
 call test_sgbsvx_gpu 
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
        "testing [31ms[0m mfi_gbsvx ([32mGPU[0m) against [31msgbsvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dgbsvx_gpu 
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
        "testing [32md[0m mfi_gbsvx ([32mGPU[0m) against [32mdgbsvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cgbsvx_gpu 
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
        "testing [34mc[0m mfi_gbsvx ([32mGPU[0m) against [34mcgbsvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zgbsvx_gpu 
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
        "testing [33mz[0m mfi_gbsvx ([32mGPU[0m) against [33mzgbsvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sgbsvx_gpu
    use f77_lapack, only: sgbsvx, f77_gbsvx
    use mfi_blas
    use mfi_lapack, only: mfi_gbsvx, mfi_sgbsvx

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2, KL = 1, KU = 1, LDAB = 2*KL + KU + 1
    real(REAL32) :: A(N,N), AB(LDAB,N), AB_in(LDAB,N), AB_rf(LDAB,N)
    real(REAL32) :: AFB(LDAB,N), AFB_rf(LDAB,N), AFB_mfi(LDAB,N)
    real(REAL32) :: B(N,NRHS), B_in(N,NRHS), B_rf(N,NRHS)
    real(REAL32) :: X(N,NRHS), X_rf(N,NRHS)
    real(REAL32) :: R(N), C(N), R_rf(N), C_rf(N)
    real(REAL32) :: FERR(NRHS), BERR(NRHS), FERR_rf(NRHS), BERR_rf(NRHS)
    real(REAL32) :: RCOND_rf, RCOND_mfi, tol
    character :: equed, equed_rf
    real(REAL32) :: work(3*N)
    integer :: iwork(N)
    integer :: IPIV_rf(N), IPIV_mfi(N), i, j, info_rf, info_mfi

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    R_rf = 0.0_wp
    C_rf = 0.0_wp

    ! Nonsymmetric diagonally dominant banded matrix and two right-hand sides
    A = 0.0_wp
    A(1,1) = 4.0_wp
    A(2,2) = 5.0_wp
    A(3,3) = 6.0_wp
    A(4,4) = 7.0_wp
    A(1,2) = 1.0_wp
    A(2,3) = 1.0_wp
    A(3,4) = 1.0_wp
    A(2,1) = 2.0_wp
    A(3,2) = 2.0_wp
    A(4,3) = 3.0_wp
    B = 0.0_wp
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i + j, wp)
        end do
    end do
    ! Pack the band (LAPACK gbsvx convention: A in rows 1..kl+ku+1)
    AB = 0.0_wp
    do j = 1, N
        do i = max(1, j-KU), min(N, j+KL)
            AB(KU+1+i-j, j) = A(i,j)
        end do
    end do

    ! Reference: f77 driver, fact = 'N'
    AB_in = AB
    AFB = 0.0_wp
    B_in = B
    equed_rf = 'N'
    call sgbsvx('N', 'N', N, KL, KU, NRHS, AB_in, LDAB, AFB, LDAB, IPIV_rf, &
                 equed_rf, R_rf, C_rf, B_in, N, X, N, RCOND_rf, FERR_rf, BERR_rf, &
                 work, iwork, info_rf)
    call assert(info_rf == 0, "f77 sgbsvx failed")
    X_rf = X
    AFB_rf = AFB
    B_rf = B_in

    ! mfi short form
    AB_in = AB
    B_in = B
    X = 0.0_wp
    call mfi_sgbsvx(AB_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_sgbsvx")

    ! mfi full form, fact = 'N'
    AB_in = AB
    B_in = B
    X = 0.0_wp
    AFB_mfi = 0.0_wp
    IPIV_mfi = 0
    FERR = 0.0_wp
    BERR = 0.0_wp
    call mfi_gbsvx(AB_in, B_in, X, RCOND_mfi, fact='N', trans='N', afb=AFB_mfi, &
                 ipiv=IPIV_mfi, ferr=FERR, berr=BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(IPIV_mfi == IPIV_rf) .and. &
        all(abs(B_in - B_rf) <= tol) .and. &
        all(abs(AFB_mfi - AFB_rf) <= tol * max(1.0_wp, maxval(abs(AFB_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_gbsvx")

    ! Badly scaled matrix to exercise the equilibration path, fact = 'E'
    A(1,:) = A(1,:) * 1.0e4_wp
    A(:,1) = A(:,1) * 1.0e4_wp
    AB = 0.0_wp
    do j = 1, N
        do i = max(1, j-KU), min(N, j+KL)
            AB(KU+1+i-j, j) = A(i,j)
        end do
    end do
    AB_in = AB
    AFB = 0.0_wp
    B_in = B
    equed_rf = 'N'
    R_rf = 0.0_wp
    C_rf = 0.0_wp
    call sgbsvx('E', 'N', N, KL, KU, NRHS, AB_in, LDAB, AFB, LDAB, IPIV_rf, &
                 equed_rf, R_rf, C_rf, B_in, N, X, N, RCOND_rf, FERR_rf, BERR_rf, &
                 work, iwork, info_rf)
    call assert(info_rf == 0, "f77 sgbsvx failed (fact = 'E')")
    call assert(equed_rf /= 'N', "equilibration did not trigger for sgbsvx")
    X_rf = X
    AFB_rf = AFB
    B_rf = B_in
    AB_rf = AB_in

    AB_in = AB
    B_in = B
    X = 0.0_wp
    AFB_mfi = 0.0_wp
    IPIV_mfi = 0
    FERR = 0.0_wp
    BERR = 0.0_wp
    R = 0.0_wp
    C = 0.0_wp
    equed = 'N'
    call mfi_gbsvx(AB_in, B_in, X, RCOND_mfi, fact='E', equed=equed, r=R, c=C, &
                 afb=AFB_mfi, ipiv=IPIV_mfi, ferr=FERR, berr=BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol * max(1.0_wp, maxval(abs(B_rf)))) .and. &
        all(abs(AB_in - AB_rf) <= tol * max(1.0_wp, maxval(abs(AB_rf)))) .and. &
        all(IPIV_mfi == IPIV_rf) .and. equed == equed_rf .and. &
        all(abs(R - R_rf) <= tol * max(1.0_wp, maxval(abs(R_rf)))) .and. &
        all(abs(C - C_rf) <= tol * max(1.0_wp, maxval(abs(C_rf)))) .and. &
        all(abs(AFB_mfi - AFB_rf) <= tol * max(1.0_wp, maxval(abs(AFB_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_gbsvx (fact = 'E')")

    ! Reuse the factorization with a transposed solve, fact = 'F'
    B_in = B
    call sgbsvx('F', 'T', N, KL, KU, NRHS, AB_rf, LDAB, AFB_rf, LDAB, IPIV_rf, &
                 equed_rf, R_rf, C_rf, B_in, N, X, N, RCOND_rf, &
                 FERR_rf, BERR_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 sgbsvx failed (fact = 'F')")
    X_rf = X

    AB_in = AB_rf
    B_in = B
    X = 0.0_wp
    equed = equed_rf
    call mfi_gbsvx(AB_in, B_in, X, RCOND_mfi, fact='F', trans='T', equed=equed, &
                 r=R_rf, c=C_rf, afb=AFB_rf, ipiv=IPIV_rf, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_gbsvx (fact = 'F')")

    ! Error paths
    AB_in = 0.0_wp
    B_in = B
    X = 0.0_wp
    call mfi_sgbsvx(AB_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi > 0 .and. RCOND_mfi == 0.0_wp, &
        "singular matrix not reported by mfi_sgbsvx")

    AB_in = AB
    B_in = B
    call mfi_gbsvx(AB_in, B_in, X, RCOND_mfi, fact='F', info=info_mfi)
    call assert(info_mfi == -1001, "missing afb/ipiv not rejected by mfi_gbsvx")

    call mfi_gbsvx(AB_in, B_in, X, RCOND_mfi, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_gbsvx")

    call mfi_gbsvx(AB_in, B_in, X(1:1,1:1), RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_gbsvx")

    call mfi_gbsvx(AB_in, B_in, X, RCOND_mfi, kl=huge(0), info=info_mfi)
    call assert(info_mfi == -1001, "huge kl not rejected by mfi_gbsvx")

    call mfi_gbsvx(AB_in, B_in, X, RCOND_mfi, fact='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid fact not rejected by mfi_gbsvx")

    call mfi_gbsvx(AB_in(1:2,:), B_in, X, RCOND_mfi, kl=2, ku=1, info=info_mfi)
    call assert(info_mfi == -1001, "short ab not rejected by mfi_gbsvx")

    call mfi_gbsvx(AB_in, B_in, X, RCOND_mfi, afb=AFB_mfi(1:1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short afb not rejected by mfi_gbsvx")

    call mfi_gbsvx(AB_in, B_in, X, RCOND_mfi, ferr=FERR(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_gbsvx")

    ! Wider band (kl = 2, ku = 1), explicit kl/ku
    block
        integer, parameter :: KL2 = 2, KU2 = 1, LDAB2 = 2*KL2 + KU2 + 1
        real(REAL32) :: A2(N,N), AB2(LDAB2,N), AB2_in(LDAB2,N)
        real(REAL32) :: B2(N,NRHS), X2(N,NRHS), X2_rf(N,NRHS)
        real(REAL32) :: RC2_rf, RC2_mfi
        integer :: i2, j2, inf2_rf, inf2_mfi
        A2 = 0.0_wp
        do i2 = 1, N
            A2(i2,i2) = 8.0_wp + i2
        end do
        A2(1,2) = 1.0_wp
        A2(2,3) = 1.0_wp
        A2(3,4) = 1.0_wp
        A2(3,1) = 2.0_wp
        A2(4,2) = 2.0_wp
        A2(4,3) = 3.0_wp
        AB2 = 0.0_wp
        do j2 = 1, N
            do i2 = max(1, j2-KU2), min(N, j2+KL2)
                AB2(KU2+1+i2-j2, j2) = A2(i2,j2)
            end do
        end do
        B2 = 0.0_wp
        do j2 = 1, NRHS
            do i2 = 1, N
                B2(i2,j2) = real(i2*j2, wp)
            end do
        end do
        AB2_in = AB2
        call sgbsvx('N', 'N', N, KL2, KU2, NRHS, AB2_in, LDAB2, AFB, LDAB2, &
                     IPIV_rf, equed_rf, R_rf, C_rf, B2, N, X2_rf, N, RC2_rf, &
                     FERR_rf, BERR_rf, work, iwork, inf2_rf)
        call assert(inf2_rf == 0, "f77 sgbsvx failed (kl = 2)")
        AB2_in = AB2
        X2 = 0.0_wp
        call mfi_sgbsvx(AB2_in, B2, X2, RC2_mfi, kl=KL2, ku=KU2, info=inf2_mfi)
        call assert(inf2_mfi == inf2_rf .and. abs(RC2_mfi - RC2_rf) <= tol .and. &
            all(abs(X2 - X2_rf) <= tol * max(1.0_wp, maxval(abs(X2_rf)))), &
            "different results for mfi_sgbsvx (kl = 2)")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dgbsvx_gpu
    use f77_lapack, only: dgbsvx, f77_gbsvx
    use mfi_blas
    use mfi_lapack, only: mfi_gbsvx, mfi_dgbsvx

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2, KL = 1, KU = 1, LDAB = 2*KL + KU + 1
    real(REAL64) :: A(N,N), AB(LDAB,N), AB_in(LDAB,N), AB_rf(LDAB,N)
    real(REAL64) :: AFB(LDAB,N), AFB_rf(LDAB,N), AFB_mfi(LDAB,N)
    real(REAL64) :: B(N,NRHS), B_in(N,NRHS), B_rf(N,NRHS)
    real(REAL64) :: X(N,NRHS), X_rf(N,NRHS)
    real(REAL64) :: R(N), C(N), R_rf(N), C_rf(N)
    real(REAL64) :: FERR(NRHS), BERR(NRHS), FERR_rf(NRHS), BERR_rf(NRHS)
    real(REAL64) :: RCOND_rf, RCOND_mfi, tol
    character :: equed, equed_rf
    real(REAL64) :: work(3*N)
    integer :: iwork(N)
    integer :: IPIV_rf(N), IPIV_mfi(N), i, j, info_rf, info_mfi

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    R_rf = 0.0_wp
    C_rf = 0.0_wp

    ! Nonsymmetric diagonally dominant banded matrix and two right-hand sides
    A = 0.0_wp
    A(1,1) = 4.0_wp
    A(2,2) = 5.0_wp
    A(3,3) = 6.0_wp
    A(4,4) = 7.0_wp
    A(1,2) = 1.0_wp
    A(2,3) = 1.0_wp
    A(3,4) = 1.0_wp
    A(2,1) = 2.0_wp
    A(3,2) = 2.0_wp
    A(4,3) = 3.0_wp
    B = 0.0_wp
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i + j, wp)
        end do
    end do
    ! Pack the band (LAPACK gbsvx convention: A in rows 1..kl+ku+1)
    AB = 0.0_wp
    do j = 1, N
        do i = max(1, j-KU), min(N, j+KL)
            AB(KU+1+i-j, j) = A(i,j)
        end do
    end do

    ! Reference: f77 driver, fact = 'N'
    AB_in = AB
    AFB = 0.0_wp
    B_in = B
    equed_rf = 'N'
    call dgbsvx('N', 'N', N, KL, KU, NRHS, AB_in, LDAB, AFB, LDAB, IPIV_rf, &
                 equed_rf, R_rf, C_rf, B_in, N, X, N, RCOND_rf, FERR_rf, BERR_rf, &
                 work, iwork, info_rf)
    call assert(info_rf == 0, "f77 dgbsvx failed")
    X_rf = X
    AFB_rf = AFB
    B_rf = B_in

    ! mfi short form
    AB_in = AB
    B_in = B
    X = 0.0_wp
    call mfi_dgbsvx(AB_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_dgbsvx")

    ! mfi full form, fact = 'N'
    AB_in = AB
    B_in = B
    X = 0.0_wp
    AFB_mfi = 0.0_wp
    IPIV_mfi = 0
    FERR = 0.0_wp
    BERR = 0.0_wp
    call mfi_gbsvx(AB_in, B_in, X, RCOND_mfi, fact='N', trans='N', afb=AFB_mfi, &
                 ipiv=IPIV_mfi, ferr=FERR, berr=BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(IPIV_mfi == IPIV_rf) .and. &
        all(abs(B_in - B_rf) <= tol) .and. &
        all(abs(AFB_mfi - AFB_rf) <= tol * max(1.0_wp, maxval(abs(AFB_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_gbsvx")

    ! Badly scaled matrix to exercise the equilibration path, fact = 'E'
    A(1,:) = A(1,:) * 1.0e4_wp
    A(:,1) = A(:,1) * 1.0e4_wp
    AB = 0.0_wp
    do j = 1, N
        do i = max(1, j-KU), min(N, j+KL)
            AB(KU+1+i-j, j) = A(i,j)
        end do
    end do
    AB_in = AB
    AFB = 0.0_wp
    B_in = B
    equed_rf = 'N'
    R_rf = 0.0_wp
    C_rf = 0.0_wp
    call dgbsvx('E', 'N', N, KL, KU, NRHS, AB_in, LDAB, AFB, LDAB, IPIV_rf, &
                 equed_rf, R_rf, C_rf, B_in, N, X, N, RCOND_rf, FERR_rf, BERR_rf, &
                 work, iwork, info_rf)
    call assert(info_rf == 0, "f77 dgbsvx failed (fact = 'E')")
    call assert(equed_rf /= 'N', "equilibration did not trigger for dgbsvx")
    X_rf = X
    AFB_rf = AFB
    B_rf = B_in
    AB_rf = AB_in

    AB_in = AB
    B_in = B
    X = 0.0_wp
    AFB_mfi = 0.0_wp
    IPIV_mfi = 0
    FERR = 0.0_wp
    BERR = 0.0_wp
    R = 0.0_wp
    C = 0.0_wp
    equed = 'N'
    call mfi_gbsvx(AB_in, B_in, X, RCOND_mfi, fact='E', equed=equed, r=R, c=C, &
                 afb=AFB_mfi, ipiv=IPIV_mfi, ferr=FERR, berr=BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol * max(1.0_wp, maxval(abs(B_rf)))) .and. &
        all(abs(AB_in - AB_rf) <= tol * max(1.0_wp, maxval(abs(AB_rf)))) .and. &
        all(IPIV_mfi == IPIV_rf) .and. equed == equed_rf .and. &
        all(abs(R - R_rf) <= tol * max(1.0_wp, maxval(abs(R_rf)))) .and. &
        all(abs(C - C_rf) <= tol * max(1.0_wp, maxval(abs(C_rf)))) .and. &
        all(abs(AFB_mfi - AFB_rf) <= tol * max(1.0_wp, maxval(abs(AFB_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_gbsvx (fact = 'E')")

    ! Reuse the factorization with a transposed solve, fact = 'F'
    B_in = B
    call dgbsvx('F', 'T', N, KL, KU, NRHS, AB_rf, LDAB, AFB_rf, LDAB, IPIV_rf, &
                 equed_rf, R_rf, C_rf, B_in, N, X, N, RCOND_rf, &
                 FERR_rf, BERR_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 dgbsvx failed (fact = 'F')")
    X_rf = X

    AB_in = AB_rf
    B_in = B
    X = 0.0_wp
    equed = equed_rf
    call mfi_gbsvx(AB_in, B_in, X, RCOND_mfi, fact='F', trans='T', equed=equed, &
                 r=R_rf, c=C_rf, afb=AFB_rf, ipiv=IPIV_rf, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_gbsvx (fact = 'F')")

    ! Error paths
    AB_in = 0.0_wp
    B_in = B
    X = 0.0_wp
    call mfi_dgbsvx(AB_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi > 0 .and. RCOND_mfi == 0.0_wp, &
        "singular matrix not reported by mfi_dgbsvx")

    AB_in = AB
    B_in = B
    call mfi_gbsvx(AB_in, B_in, X, RCOND_mfi, fact='F', info=info_mfi)
    call assert(info_mfi == -1001, "missing afb/ipiv not rejected by mfi_gbsvx")

    call mfi_gbsvx(AB_in, B_in, X, RCOND_mfi, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_gbsvx")

    call mfi_gbsvx(AB_in, B_in, X(1:1,1:1), RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_gbsvx")

    call mfi_gbsvx(AB_in, B_in, X, RCOND_mfi, kl=huge(0), info=info_mfi)
    call assert(info_mfi == -1001, "huge kl not rejected by mfi_gbsvx")

    call mfi_gbsvx(AB_in, B_in, X, RCOND_mfi, fact='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid fact not rejected by mfi_gbsvx")

    call mfi_gbsvx(AB_in(1:2,:), B_in, X, RCOND_mfi, kl=2, ku=1, info=info_mfi)
    call assert(info_mfi == -1001, "short ab not rejected by mfi_gbsvx")

    call mfi_gbsvx(AB_in, B_in, X, RCOND_mfi, afb=AFB_mfi(1:1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short afb not rejected by mfi_gbsvx")

    call mfi_gbsvx(AB_in, B_in, X, RCOND_mfi, ferr=FERR(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_gbsvx")

    ! Wider band (kl = 2, ku = 1), explicit kl/ku
    block
        integer, parameter :: KL2 = 2, KU2 = 1, LDAB2 = 2*KL2 + KU2 + 1
        real(REAL64) :: A2(N,N), AB2(LDAB2,N), AB2_in(LDAB2,N)
        real(REAL64) :: B2(N,NRHS), X2(N,NRHS), X2_rf(N,NRHS)
        real(REAL64) :: RC2_rf, RC2_mfi
        integer :: i2, j2, inf2_rf, inf2_mfi
        A2 = 0.0_wp
        do i2 = 1, N
            A2(i2,i2) = 8.0_wp + i2
        end do
        A2(1,2) = 1.0_wp
        A2(2,3) = 1.0_wp
        A2(3,4) = 1.0_wp
        A2(3,1) = 2.0_wp
        A2(4,2) = 2.0_wp
        A2(4,3) = 3.0_wp
        AB2 = 0.0_wp
        do j2 = 1, N
            do i2 = max(1, j2-KU2), min(N, j2+KL2)
                AB2(KU2+1+i2-j2, j2) = A2(i2,j2)
            end do
        end do
        B2 = 0.0_wp
        do j2 = 1, NRHS
            do i2 = 1, N
                B2(i2,j2) = real(i2*j2, wp)
            end do
        end do
        AB2_in = AB2
        call dgbsvx('N', 'N', N, KL2, KU2, NRHS, AB2_in, LDAB2, AFB, LDAB2, &
                     IPIV_rf, equed_rf, R_rf, C_rf, B2, N, X2_rf, N, RC2_rf, &
                     FERR_rf, BERR_rf, work, iwork, inf2_rf)
        call assert(inf2_rf == 0, "f77 dgbsvx failed (kl = 2)")
        AB2_in = AB2
        X2 = 0.0_wp
        call mfi_dgbsvx(AB2_in, B2, X2, RC2_mfi, kl=KL2, ku=KU2, info=inf2_mfi)
        call assert(inf2_mfi == inf2_rf .and. abs(RC2_mfi - RC2_rf) <= tol .and. &
            all(abs(X2 - X2_rf) <= tol * max(1.0_wp, maxval(abs(X2_rf)))), &
            "different results for mfi_dgbsvx (kl = 2)")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_cgbsvx_gpu
    use f77_lapack, only: cgbsvx, f77_gbsvx
    use mfi_blas
    use mfi_lapack, only: mfi_gbsvx, mfi_cgbsvx

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2, KL = 1, KU = 1, LDAB = 2*KL + KU + 1
    complex(REAL32) :: A(N,N), AB(LDAB,N), AB_in(LDAB,N), AB_rf(LDAB,N)
    complex(REAL32) :: AFB(LDAB,N), AFB_rf(LDAB,N), AFB_mfi(LDAB,N)
    complex(REAL32) :: B(N,NRHS), B_in(N,NRHS), B_rf(N,NRHS)
    complex(REAL32) :: X(N,NRHS), X_rf(N,NRHS)
    real(REAL32) :: R(N), C(N), R_rf(N), C_rf(N)
    real(REAL32) :: FERR(NRHS), BERR(NRHS), FERR_rf(NRHS), BERR_rf(NRHS)
    real(REAL32) :: RCOND_rf, RCOND_mfi, tol
    character :: equed, equed_rf
    complex(REAL32) :: work(2*N)
    real(REAL32) :: rwork(N)
    integer :: IPIV_rf(N), IPIV_mfi(N), i, j, info_rf, info_mfi

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    R_rf = 0.0_wp
    C_rf = 0.0_wp

    ! Nonsymmetric diagonally dominant banded matrix and two right-hand sides
    A = 0.0_wp
    A(1,1) = 4.0_wp
    A(2,2) = 5.0_wp
    A(3,3) = 6.0_wp
    A(4,4) = 7.0_wp
    A(1,2) = 1.0_wp
    A(2,3) = 1.0_wp
    A(3,4) = 1.0_wp
    A(2,1) = 2.0_wp
    A(3,2) = 2.0_wp
    A(4,3) = 3.0_wp
    B = 0.0_wp
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = cmplx(real(i + j, wp), real(i - j, wp), wp)
        end do
    end do
    ! Pack the band (LAPACK gbsvx convention: A in rows 1..kl+ku+1)
    AB = 0.0_wp
    do j = 1, N
        do i = max(1, j-KU), min(N, j+KL)
            AB(KU+1+i-j, j) = A(i,j)
        end do
    end do

    ! Reference: f77 driver, fact = 'N'
    AB_in = AB
    AFB = 0.0_wp
    B_in = B
    equed_rf = 'N'
    call cgbsvx('N', 'N', N, KL, KU, NRHS, AB_in, LDAB, AFB, LDAB, IPIV_rf, &
                 equed_rf, R_rf, C_rf, B_in, N, X, N, RCOND_rf, FERR_rf, BERR_rf, &
                 work, rwork, info_rf)
    call assert(info_rf == 0, "f77 cgbsvx failed")
    X_rf = X
    AFB_rf = AFB
    B_rf = B_in

    ! mfi short form
    AB_in = AB
    B_in = B
    X = 0.0_wp
    call mfi_cgbsvx(AB_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_cgbsvx")

    ! mfi full form, fact = 'N'
    AB_in = AB
    B_in = B
    X = 0.0_wp
    AFB_mfi = 0.0_wp
    IPIV_mfi = 0
    FERR = 0.0_wp
    BERR = 0.0_wp
    call mfi_gbsvx(AB_in, B_in, X, RCOND_mfi, fact='N', trans='N', afb=AFB_mfi, &
                 ipiv=IPIV_mfi, ferr=FERR, berr=BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(IPIV_mfi == IPIV_rf) .and. &
        all(abs(B_in - B_rf) <= tol) .and. &
        all(abs(AFB_mfi - AFB_rf) <= tol * max(1.0_wp, maxval(abs(AFB_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_gbsvx")

    ! Badly scaled matrix to exercise the equilibration path, fact = 'E'
    A(1,:) = A(1,:) * 1.0e4_wp
    A(:,1) = A(:,1) * 1.0e4_wp
    AB = 0.0_wp
    do j = 1, N
        do i = max(1, j-KU), min(N, j+KL)
            AB(KU+1+i-j, j) = A(i,j)
        end do
    end do
    AB_in = AB
    AFB = 0.0_wp
    B_in = B
    equed_rf = 'N'
    R_rf = 0.0_wp
    C_rf = 0.0_wp
    call cgbsvx('E', 'N', N, KL, KU, NRHS, AB_in, LDAB, AFB, LDAB, IPIV_rf, &
                 equed_rf, R_rf, C_rf, B_in, N, X, N, RCOND_rf, FERR_rf, BERR_rf, &
                 work, rwork, info_rf)
    call assert(info_rf == 0, "f77 cgbsvx failed (fact = 'E')")
    call assert(equed_rf /= 'N', "equilibration did not trigger for cgbsvx")
    X_rf = X
    AFB_rf = AFB
    B_rf = B_in
    AB_rf = AB_in

    AB_in = AB
    B_in = B
    X = 0.0_wp
    AFB_mfi = 0.0_wp
    IPIV_mfi = 0
    FERR = 0.0_wp
    BERR = 0.0_wp
    R = 0.0_wp
    C = 0.0_wp
    equed = 'N'
    call mfi_gbsvx(AB_in, B_in, X, RCOND_mfi, fact='E', equed=equed, r=R, c=C, &
                 afb=AFB_mfi, ipiv=IPIV_mfi, ferr=FERR, berr=BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol * max(1.0_wp, maxval(abs(B_rf)))) .and. &
        all(abs(AB_in - AB_rf) <= tol * max(1.0_wp, maxval(abs(AB_rf)))) .and. &
        all(IPIV_mfi == IPIV_rf) .and. equed == equed_rf .and. &
        all(abs(R - R_rf) <= tol * max(1.0_wp, maxval(abs(R_rf)))) .and. &
        all(abs(C - C_rf) <= tol * max(1.0_wp, maxval(abs(C_rf)))) .and. &
        all(abs(AFB_mfi - AFB_rf) <= tol * max(1.0_wp, maxval(abs(AFB_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_gbsvx (fact = 'E')")

    ! Reuse the factorization with a transposed solve, fact = 'F'
    B_in = B
    call cgbsvx('F', 'C', N, KL, KU, NRHS, AB_rf, LDAB, AFB_rf, LDAB, IPIV_rf, &
                 equed_rf, R_rf, C_rf, B_in, N, X, N, RCOND_rf, &
                 FERR_rf, BERR_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 cgbsvx failed (fact = 'F')")
    X_rf = X

    AB_in = AB_rf
    B_in = B
    X = 0.0_wp
    equed = equed_rf
    call mfi_gbsvx(AB_in, B_in, X, RCOND_mfi, fact='F', trans='C', equed=equed, &
                 r=R_rf, c=C_rf, afb=AFB_rf, ipiv=IPIV_rf, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_gbsvx (fact = 'F')")

    ! Error paths
    AB_in = 0.0_wp
    B_in = B
    X = 0.0_wp
    call mfi_cgbsvx(AB_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi > 0 .and. RCOND_mfi == 0.0_wp, &
        "singular matrix not reported by mfi_cgbsvx")

    AB_in = AB
    B_in = B
    call mfi_gbsvx(AB_in, B_in, X, RCOND_mfi, fact='F', info=info_mfi)
    call assert(info_mfi == -1001, "missing afb/ipiv not rejected by mfi_gbsvx")

    call mfi_gbsvx(AB_in, B_in, X, RCOND_mfi, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_gbsvx")

    call mfi_gbsvx(AB_in, B_in, X(1:1,1:1), RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_gbsvx")

    call mfi_gbsvx(AB_in, B_in, X, RCOND_mfi, kl=huge(0), info=info_mfi)
    call assert(info_mfi == -1001, "huge kl not rejected by mfi_gbsvx")

    call mfi_gbsvx(AB_in, B_in, X, RCOND_mfi, fact='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid fact not rejected by mfi_gbsvx")

    call mfi_gbsvx(AB_in(1:2,:), B_in, X, RCOND_mfi, kl=2, ku=1, info=info_mfi)
    call assert(info_mfi == -1001, "short ab not rejected by mfi_gbsvx")

    call mfi_gbsvx(AB_in, B_in, X, RCOND_mfi, afb=AFB_mfi(1:1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short afb not rejected by mfi_gbsvx")

    call mfi_gbsvx(AB_in, B_in, X, RCOND_mfi, ferr=FERR(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_gbsvx")

    ! Wider band (kl = 2, ku = 1), explicit kl/ku
    block
        integer, parameter :: KL2 = 2, KU2 = 1, LDAB2 = 2*KL2 + KU2 + 1
        complex(REAL32) :: A2(N,N), AB2(LDAB2,N), AB2_in(LDAB2,N)
        complex(REAL32) :: B2(N,NRHS), X2(N,NRHS), X2_rf(N,NRHS)
        real(REAL32) :: RC2_rf, RC2_mfi
        integer :: i2, j2, inf2_rf, inf2_mfi
        A2 = 0.0_wp
        do i2 = 1, N
            A2(i2,i2) = 8.0_wp + i2
        end do
        A2(1,2) = 1.0_wp
        A2(2,3) = 1.0_wp
        A2(3,4) = 1.0_wp
        A2(3,1) = 2.0_wp
        A2(4,2) = 2.0_wp
        A2(4,3) = 3.0_wp
        AB2 = 0.0_wp
        do j2 = 1, N
            do i2 = max(1, j2-KU2), min(N, j2+KL2)
                AB2(KU2+1+i2-j2, j2) = A2(i2,j2)
            end do
        end do
        B2 = 0.0_wp
        do j2 = 1, NRHS
            do i2 = 1, N
                B2(i2,j2) = real(i2*j2, wp)
            end do
        end do
        AB2_in = AB2
        call cgbsvx('N', 'N', N, KL2, KU2, NRHS, AB2_in, LDAB2, AFB, LDAB2, &
                     IPIV_rf, equed_rf, R_rf, C_rf, B2, N, X2_rf, N, RC2_rf, &
                     FERR_rf, BERR_rf, work, rwork, inf2_rf)
        call assert(inf2_rf == 0, "f77 cgbsvx failed (kl = 2)")
        AB2_in = AB2
        X2 = 0.0_wp
        call mfi_cgbsvx(AB2_in, B2, X2, RC2_mfi, kl=KL2, ku=KU2, info=inf2_mfi)
        call assert(inf2_mfi == inf2_rf .and. abs(RC2_mfi - RC2_rf) <= tol .and. &
            all(abs(X2 - X2_rf) <= tol * max(1.0_wp, maxval(abs(X2_rf)))), &
            "different results for mfi_cgbsvx (kl = 2)")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zgbsvx_gpu
    use f77_lapack, only: zgbsvx, f77_gbsvx
    use mfi_blas
    use mfi_lapack, only: mfi_gbsvx, mfi_zgbsvx

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2, KL = 1, KU = 1, LDAB = 2*KL + KU + 1
    complex(REAL64) :: A(N,N), AB(LDAB,N), AB_in(LDAB,N), AB_rf(LDAB,N)
    complex(REAL64) :: AFB(LDAB,N), AFB_rf(LDAB,N), AFB_mfi(LDAB,N)
    complex(REAL64) :: B(N,NRHS), B_in(N,NRHS), B_rf(N,NRHS)
    complex(REAL64) :: X(N,NRHS), X_rf(N,NRHS)
    real(REAL64) :: R(N), C(N), R_rf(N), C_rf(N)
    real(REAL64) :: FERR(NRHS), BERR(NRHS), FERR_rf(NRHS), BERR_rf(NRHS)
    real(REAL64) :: RCOND_rf, RCOND_mfi, tol
    character :: equed, equed_rf
    complex(REAL64) :: work(2*N)
    real(REAL64) :: rwork(N)
    integer :: IPIV_rf(N), IPIV_mfi(N), i, j, info_rf, info_mfi

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    R_rf = 0.0_wp
    C_rf = 0.0_wp

    ! Nonsymmetric diagonally dominant banded matrix and two right-hand sides
    A = 0.0_wp
    A(1,1) = 4.0_wp
    A(2,2) = 5.0_wp
    A(3,3) = 6.0_wp
    A(4,4) = 7.0_wp
    A(1,2) = 1.0_wp
    A(2,3) = 1.0_wp
    A(3,4) = 1.0_wp
    A(2,1) = 2.0_wp
    A(3,2) = 2.0_wp
    A(4,3) = 3.0_wp
    B = 0.0_wp
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = cmplx(real(i + j, wp), real(i - j, wp), wp)
        end do
    end do
    ! Pack the band (LAPACK gbsvx convention: A in rows 1..kl+ku+1)
    AB = 0.0_wp
    do j = 1, N
        do i = max(1, j-KU), min(N, j+KL)
            AB(KU+1+i-j, j) = A(i,j)
        end do
    end do

    ! Reference: f77 driver, fact = 'N'
    AB_in = AB
    AFB = 0.0_wp
    B_in = B
    equed_rf = 'N'
    call zgbsvx('N', 'N', N, KL, KU, NRHS, AB_in, LDAB, AFB, LDAB, IPIV_rf, &
                 equed_rf, R_rf, C_rf, B_in, N, X, N, RCOND_rf, FERR_rf, BERR_rf, &
                 work, rwork, info_rf)
    call assert(info_rf == 0, "f77 zgbsvx failed")
    X_rf = X
    AFB_rf = AFB
    B_rf = B_in

    ! mfi short form
    AB_in = AB
    B_in = B
    X = 0.0_wp
    call mfi_zgbsvx(AB_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_zgbsvx")

    ! mfi full form, fact = 'N'
    AB_in = AB
    B_in = B
    X = 0.0_wp
    AFB_mfi = 0.0_wp
    IPIV_mfi = 0
    FERR = 0.0_wp
    BERR = 0.0_wp
    call mfi_gbsvx(AB_in, B_in, X, RCOND_mfi, fact='N', trans='N', afb=AFB_mfi, &
                 ipiv=IPIV_mfi, ferr=FERR, berr=BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(IPIV_mfi == IPIV_rf) .and. &
        all(abs(B_in - B_rf) <= tol) .and. &
        all(abs(AFB_mfi - AFB_rf) <= tol * max(1.0_wp, maxval(abs(AFB_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_gbsvx")

    ! Badly scaled matrix to exercise the equilibration path, fact = 'E'
    A(1,:) = A(1,:) * 1.0e4_wp
    A(:,1) = A(:,1) * 1.0e4_wp
    AB = 0.0_wp
    do j = 1, N
        do i = max(1, j-KU), min(N, j+KL)
            AB(KU+1+i-j, j) = A(i,j)
        end do
    end do
    AB_in = AB
    AFB = 0.0_wp
    B_in = B
    equed_rf = 'N'
    R_rf = 0.0_wp
    C_rf = 0.0_wp
    call zgbsvx('E', 'N', N, KL, KU, NRHS, AB_in, LDAB, AFB, LDAB, IPIV_rf, &
                 equed_rf, R_rf, C_rf, B_in, N, X, N, RCOND_rf, FERR_rf, BERR_rf, &
                 work, rwork, info_rf)
    call assert(info_rf == 0, "f77 zgbsvx failed (fact = 'E')")
    call assert(equed_rf /= 'N', "equilibration did not trigger for zgbsvx")
    X_rf = X
    AFB_rf = AFB
    B_rf = B_in
    AB_rf = AB_in

    AB_in = AB
    B_in = B
    X = 0.0_wp
    AFB_mfi = 0.0_wp
    IPIV_mfi = 0
    FERR = 0.0_wp
    BERR = 0.0_wp
    R = 0.0_wp
    C = 0.0_wp
    equed = 'N'
    call mfi_gbsvx(AB_in, B_in, X, RCOND_mfi, fact='E', equed=equed, r=R, c=C, &
                 afb=AFB_mfi, ipiv=IPIV_mfi, ferr=FERR, berr=BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol * max(1.0_wp, maxval(abs(B_rf)))) .and. &
        all(abs(AB_in - AB_rf) <= tol * max(1.0_wp, maxval(abs(AB_rf)))) .and. &
        all(IPIV_mfi == IPIV_rf) .and. equed == equed_rf .and. &
        all(abs(R - R_rf) <= tol * max(1.0_wp, maxval(abs(R_rf)))) .and. &
        all(abs(C - C_rf) <= tol * max(1.0_wp, maxval(abs(C_rf)))) .and. &
        all(abs(AFB_mfi - AFB_rf) <= tol * max(1.0_wp, maxval(abs(AFB_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_gbsvx (fact = 'E')")

    ! Reuse the factorization with a transposed solve, fact = 'F'
    B_in = B
    call zgbsvx('F', 'C', N, KL, KU, NRHS, AB_rf, LDAB, AFB_rf, LDAB, IPIV_rf, &
                 equed_rf, R_rf, C_rf, B_in, N, X, N, RCOND_rf, &
                 FERR_rf, BERR_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 zgbsvx failed (fact = 'F')")
    X_rf = X

    AB_in = AB_rf
    B_in = B
    X = 0.0_wp
    equed = equed_rf
    call mfi_gbsvx(AB_in, B_in, X, RCOND_mfi, fact='F', trans='C', equed=equed, &
                 r=R_rf, c=C_rf, afb=AFB_rf, ipiv=IPIV_rf, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_gbsvx (fact = 'F')")

    ! Error paths
    AB_in = 0.0_wp
    B_in = B
    X = 0.0_wp
    call mfi_zgbsvx(AB_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi > 0 .and. RCOND_mfi == 0.0_wp, &
        "singular matrix not reported by mfi_zgbsvx")

    AB_in = AB
    B_in = B
    call mfi_gbsvx(AB_in, B_in, X, RCOND_mfi, fact='F', info=info_mfi)
    call assert(info_mfi == -1001, "missing afb/ipiv not rejected by mfi_gbsvx")

    call mfi_gbsvx(AB_in, B_in, X, RCOND_mfi, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_gbsvx")

    call mfi_gbsvx(AB_in, B_in, X(1:1,1:1), RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_gbsvx")

    call mfi_gbsvx(AB_in, B_in, X, RCOND_mfi, kl=huge(0), info=info_mfi)
    call assert(info_mfi == -1001, "huge kl not rejected by mfi_gbsvx")

    call mfi_gbsvx(AB_in, B_in, X, RCOND_mfi, fact='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid fact not rejected by mfi_gbsvx")

    call mfi_gbsvx(AB_in(1:2,:), B_in, X, RCOND_mfi, kl=2, ku=1, info=info_mfi)
    call assert(info_mfi == -1001, "short ab not rejected by mfi_gbsvx")

    call mfi_gbsvx(AB_in, B_in, X, RCOND_mfi, afb=AFB_mfi(1:1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short afb not rejected by mfi_gbsvx")

    call mfi_gbsvx(AB_in, B_in, X, RCOND_mfi, ferr=FERR(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_gbsvx")

    ! Wider band (kl = 2, ku = 1), explicit kl/ku
    block
        integer, parameter :: KL2 = 2, KU2 = 1, LDAB2 = 2*KL2 + KU2 + 1
        complex(REAL64) :: A2(N,N), AB2(LDAB2,N), AB2_in(LDAB2,N)
        complex(REAL64) :: B2(N,NRHS), X2(N,NRHS), X2_rf(N,NRHS)
        real(REAL64) :: RC2_rf, RC2_mfi
        integer :: i2, j2, inf2_rf, inf2_mfi
        A2 = 0.0_wp
        do i2 = 1, N
            A2(i2,i2) = 8.0_wp + i2
        end do
        A2(1,2) = 1.0_wp
        A2(2,3) = 1.0_wp
        A2(3,4) = 1.0_wp
        A2(3,1) = 2.0_wp
        A2(4,2) = 2.0_wp
        A2(4,3) = 3.0_wp
        AB2 = 0.0_wp
        do j2 = 1, N
            do i2 = max(1, j2-KU2), min(N, j2+KL2)
                AB2(KU2+1+i2-j2, j2) = A2(i2,j2)
            end do
        end do
        B2 = 0.0_wp
        do j2 = 1, NRHS
            do i2 = 1, N
                B2(i2,j2) = real(i2*j2, wp)
            end do
        end do
        AB2_in = AB2
        call zgbsvx('N', 'N', N, KL2, KU2, NRHS, AB2_in, LDAB2, AFB, LDAB2, &
                     IPIV_rf, equed_rf, R_rf, C_rf, B2, N, X2_rf, N, RC2_rf, &
                     FERR_rf, BERR_rf, work, rwork, inf2_rf)
        call assert(inf2_rf == 0, "f77 zgbsvx failed (kl = 2)")
        AB2_in = AB2
        X2 = 0.0_wp
        call mfi_zgbsvx(AB2_in, B2, X2, RC2_mfi, kl=KL2, ku=KU2, info=inf2_mfi)
        call assert(inf2_mfi == inf2_rf .and. abs(RC2_mfi - RC2_rf) <= tol .and. &
            all(abs(X2 - X2_rf) <= tol * max(1.0_wp, maxval(abs(X2_rf)))), &
            "different results for mfi_zgbsvx (kl = 2)")
    end block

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


