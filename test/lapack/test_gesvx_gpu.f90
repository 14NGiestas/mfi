  program test_gesvx_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sgesvx, dgesvx, cgesvx, zgesvx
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
 call test_sgesvx_gpu 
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
        "testing [31ms[0m mfi_gesvx ([32mGPU[0m) against [31msgesvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dgesvx_gpu 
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
        "testing [32md[0m mfi_gesvx ([32mGPU[0m) against [32mdgesvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cgesvx_gpu 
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
        "testing [34mc[0m mfi_gesvx ([32mGPU[0m) against [34mcgesvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zgesvx_gpu 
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
        "testing [33mz[0m mfi_gesvx ([32mGPU[0m) against [33mzgesvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sgesvx_gpu
    use f77_lapack, only: sgesvx, f77_gesvx
    use mfi_blas
    use mfi_lapack, only: mfi_gesvx, mfi_sgesvx

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2
    real(REAL32) :: A(N,N), A_eq(N,N), A_in(N,N), A_rf(N,N)
    real(REAL32) :: AF(N,N), AF_rf(N,N), AF_mfi(N,N)
    real(REAL32) :: B(N,NRHS), B_in(N,NRHS), B_rf(N,NRHS)
    real(REAL32) :: X(N,NRHS), X_rf(N,NRHS)
    real(REAL32) :: R(N), C(N), FERR(NRHS), BERR(NRHS)
    real(REAL32) :: R_rf(N), C_rf(N), FERR_rf(NRHS), BERR_rf(NRHS)
    real(REAL32) :: RCOND_rf, RCOND_mfi, tol
    character :: equed, equed_rf
    integer :: ipiv_rf(N), ipiv_mfi(N), info_rf, info_mfi
    real(REAL32) :: work(4*N)
    integer :: iwork(N)
    integer :: i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    R_rf = 0.0_wp
    C_rf = 0.0_wp

    ! Diagonally dominant general matrix and two right-hand sides
    A = 0.0_wp
    do i = 1, N
        A(i,i) = 10.0_wp + i
        A(i, mod(i,N) + 1) = 1.0_wp
    end do
    B = 0.0_wp
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i + j, wp)
        end do
    end do

    ! Reference: f77 driver, fact = 'N' (plain factorization)
    A_in = A
    B_in = B
    equed_rf = 'N'
    call sgesvx('N', 'N', N, NRHS, A_in, N, AF, N, ipiv_rf, equed_rf, &
                 R_rf, C_rf, B_in, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, &
                 iwork, info_rf)
    call assert(info_rf == 0, "f77 sgesvx failed")
    X_rf = X
    AF_rf = AF
    B_rf = B_in

    ! mfi short form
    A_in = A
    B_in = B
    X = 0.0_wp
    call mfi_sgesvx(A_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol), "different results for mfi_sgesvx")

    ! mfi full form, fact = 'N'
    A_in = A
    B_in = B
    X = 0.0_wp
    equed = 'N'
    ipiv_mfi = 0
    AF_mfi = 0.0_wp
    R = 0.0_wp
    C = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    call mfi_gesvx(A_in, B_in, X, RCOND_mfi, fact='N', trans='N', equed=equed, &
                 r=R, c=C, af=AF_mfi, ipiv=ipiv_mfi, ferr=FERR, berr=BERR, &
                 info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol) .and. all(ipiv_mfi == ipiv_rf) .and. &
        all(abs(AF_mfi - AF_rf) <= tol * max(1.0_wp, maxval(abs(AF_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))) .and. &
        equed == equed_rf, "different results for mfi_gesvx")

    ! Badly scaled matrix to exercise the equilibration path, fact = 'E'
    A_eq = A
    A_eq(1,:) = A_eq(1,:) * 1.0e4_wp
    A_eq(:,1) = A_eq(:,1) * 1.0e4_wp
    A_in = A_eq
    B_in = B
    equed_rf = 'N'
    call sgesvx('E', 'N', N, NRHS, A_in, N, AF, N, ipiv_rf, equed_rf, &
                 R_rf, C_rf, B_in, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, &
                 iwork, info_rf)
    call assert(info_rf == 0, "f77 sgesvx failed (fact = 'E')")
    call assert(equed_rf /= 'N', "equilibration did not trigger for sgesvx")
    X_rf = X
    AF_rf = AF
    B_rf = B_in
    A_rf = A_in

    A_in = A_eq
    B_in = B
    X = 0.0_wp
    equed = 'N'
    ipiv_mfi = 0
    AF_mfi = 0.0_wp
    R = 0.0_wp
    C = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    call mfi_gesvx(A_in, B_in, X, RCOND_mfi, fact='E', equed=equed, &
                 r=R, c=C, af=AF_mfi, ipiv=ipiv_mfi, ferr=FERR, berr=BERR, &
                 info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol * max(1.0_wp, maxval(abs(B_rf)))) .and. &
        all(abs(A_in - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))) .and. &
        all(ipiv_mfi == ipiv_rf) .and. equed == equed_rf .and. &
        all(abs(R - R_rf) <= tol) .and. all(abs(C - C_rf) <= tol) .and. &
        all(abs(AF_mfi - AF_rf) <= tol * max(1.0_wp, maxval(abs(AF_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_gesvx (fact = 'E')")

    ! Reuse the factorization, fact = 'F'
    A_in = A_rf
    B_in = B
    call sgesvx('F', 'T', N, NRHS, A_in, N, AF_rf, N, ipiv_rf, equed_rf, &
                 R_rf, C_rf, B_in, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, &
                 iwork, info_rf)
    call assert(info_rf == 0, "f77 sgesvx failed (fact = 'F')")
    X_rf = X
    B_rf = B_in

    A_in = A_rf
    B_in = B
    X = 0.0_wp
    equed = equed_rf
    call mfi_gesvx(A_in, B_in, X, RCOND_mfi, fact='F', trans='T', equed=equed, &
                 r=R_rf, c=C_rf, af=AF_rf, ipiv=ipiv_rf, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol * max(1.0_wp, maxval(abs(B_rf)))) .and. &
        equed == equed_rf, "different results for mfi_gesvx (fact = 'F')")

    call mfi_force_cpu()
end subroutine
subroutine test_dgesvx_gpu
    use f77_lapack, only: dgesvx, f77_gesvx
    use mfi_blas
    use mfi_lapack, only: mfi_gesvx, mfi_dgesvx

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2
    real(REAL64) :: A(N,N), A_eq(N,N), A_in(N,N), A_rf(N,N)
    real(REAL64) :: AF(N,N), AF_rf(N,N), AF_mfi(N,N)
    real(REAL64) :: B(N,NRHS), B_in(N,NRHS), B_rf(N,NRHS)
    real(REAL64) :: X(N,NRHS), X_rf(N,NRHS)
    real(REAL64) :: R(N), C(N), FERR(NRHS), BERR(NRHS)
    real(REAL64) :: R_rf(N), C_rf(N), FERR_rf(NRHS), BERR_rf(NRHS)
    real(REAL64) :: RCOND_rf, RCOND_mfi, tol
    character :: equed, equed_rf
    integer :: ipiv_rf(N), ipiv_mfi(N), info_rf, info_mfi
    real(REAL64) :: work(4*N)
    integer :: iwork(N)
    integer :: i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    R_rf = 0.0_wp
    C_rf = 0.0_wp

    ! Diagonally dominant general matrix and two right-hand sides
    A = 0.0_wp
    do i = 1, N
        A(i,i) = 10.0_wp + i
        A(i, mod(i,N) + 1) = 1.0_wp
    end do
    B = 0.0_wp
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i + j, wp)
        end do
    end do

    ! Reference: f77 driver, fact = 'N' (plain factorization)
    A_in = A
    B_in = B
    equed_rf = 'N'
    call dgesvx('N', 'N', N, NRHS, A_in, N, AF, N, ipiv_rf, equed_rf, &
                 R_rf, C_rf, B_in, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, &
                 iwork, info_rf)
    call assert(info_rf == 0, "f77 dgesvx failed")
    X_rf = X
    AF_rf = AF
    B_rf = B_in

    ! mfi short form
    A_in = A
    B_in = B
    X = 0.0_wp
    call mfi_dgesvx(A_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol), "different results for mfi_dgesvx")

    ! mfi full form, fact = 'N'
    A_in = A
    B_in = B
    X = 0.0_wp
    equed = 'N'
    ipiv_mfi = 0
    AF_mfi = 0.0_wp
    R = 0.0_wp
    C = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    call mfi_gesvx(A_in, B_in, X, RCOND_mfi, fact='N', trans='N', equed=equed, &
                 r=R, c=C, af=AF_mfi, ipiv=ipiv_mfi, ferr=FERR, berr=BERR, &
                 info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol) .and. all(ipiv_mfi == ipiv_rf) .and. &
        all(abs(AF_mfi - AF_rf) <= tol * max(1.0_wp, maxval(abs(AF_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))) .and. &
        equed == equed_rf, "different results for mfi_gesvx")

    ! Badly scaled matrix to exercise the equilibration path, fact = 'E'
    A_eq = A
    A_eq(1,:) = A_eq(1,:) * 1.0e4_wp
    A_eq(:,1) = A_eq(:,1) * 1.0e4_wp
    A_in = A_eq
    B_in = B
    equed_rf = 'N'
    call dgesvx('E', 'N', N, NRHS, A_in, N, AF, N, ipiv_rf, equed_rf, &
                 R_rf, C_rf, B_in, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, &
                 iwork, info_rf)
    call assert(info_rf == 0, "f77 dgesvx failed (fact = 'E')")
    call assert(equed_rf /= 'N', "equilibration did not trigger for dgesvx")
    X_rf = X
    AF_rf = AF
    B_rf = B_in
    A_rf = A_in

    A_in = A_eq
    B_in = B
    X = 0.0_wp
    equed = 'N'
    ipiv_mfi = 0
    AF_mfi = 0.0_wp
    R = 0.0_wp
    C = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    call mfi_gesvx(A_in, B_in, X, RCOND_mfi, fact='E', equed=equed, &
                 r=R, c=C, af=AF_mfi, ipiv=ipiv_mfi, ferr=FERR, berr=BERR, &
                 info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol * max(1.0_wp, maxval(abs(B_rf)))) .and. &
        all(abs(A_in - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))) .and. &
        all(ipiv_mfi == ipiv_rf) .and. equed == equed_rf .and. &
        all(abs(R - R_rf) <= tol) .and. all(abs(C - C_rf) <= tol) .and. &
        all(abs(AF_mfi - AF_rf) <= tol * max(1.0_wp, maxval(abs(AF_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_gesvx (fact = 'E')")

    ! Reuse the factorization, fact = 'F'
    A_in = A_rf
    B_in = B
    call dgesvx('F', 'T', N, NRHS, A_in, N, AF_rf, N, ipiv_rf, equed_rf, &
                 R_rf, C_rf, B_in, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, &
                 iwork, info_rf)
    call assert(info_rf == 0, "f77 dgesvx failed (fact = 'F')")
    X_rf = X
    B_rf = B_in

    A_in = A_rf
    B_in = B
    X = 0.0_wp
    equed = equed_rf
    call mfi_gesvx(A_in, B_in, X, RCOND_mfi, fact='F', trans='T', equed=equed, &
                 r=R_rf, c=C_rf, af=AF_rf, ipiv=ipiv_rf, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol * max(1.0_wp, maxval(abs(B_rf)))) .and. &
        equed == equed_rf, "different results for mfi_gesvx (fact = 'F')")

    call mfi_force_cpu()
end subroutine
subroutine test_cgesvx_gpu
    use f77_lapack, only: cgesvx, f77_gesvx
    use mfi_blas
    use mfi_lapack, only: mfi_gesvx, mfi_cgesvx

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2
    complex(REAL32) :: A(N,N), A_eq(N,N), A_in(N,N), A_rf(N,N)
    complex(REAL32) :: AF(N,N), AF_rf(N,N), AF_mfi(N,N)
    complex(REAL32) :: B(N,NRHS), B_in(N,NRHS), B_rf(N,NRHS)
    complex(REAL32) :: X(N,NRHS), X_rf(N,NRHS)
    real(REAL32) :: R(N), C(N), FERR(NRHS), BERR(NRHS)
    real(REAL32) :: R_rf(N), C_rf(N), FERR_rf(NRHS), BERR_rf(NRHS)
    real(REAL32) :: RCOND_rf, RCOND_mfi, tol
    character :: equed, equed_rf
    integer :: ipiv_rf(N), ipiv_mfi(N), info_rf, info_mfi
    complex(REAL32) :: work(2*N)
    real(REAL32) :: rwork(2*N)
    integer :: i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    R_rf = 0.0_wp
    C_rf = 0.0_wp

    ! Diagonally dominant general matrix and two right-hand sides
    A = 0.0_wp
    do i = 1, N
        A(i,i) = 10.0_wp + i
        A(i, mod(i,N) + 1) = 1.0_wp
    end do
    B = 0.0_wp
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i + j, wp)
        end do
    end do

    ! Reference: f77 driver, fact = 'N' (plain factorization)
    A_in = A
    B_in = B
    equed_rf = 'N'
    call cgesvx('N', 'N', N, NRHS, A_in, N, AF, N, ipiv_rf, equed_rf, &
                 R_rf, C_rf, B_in, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, &
                 rwork, info_rf)
    call assert(info_rf == 0, "f77 cgesvx failed")
    X_rf = X
    AF_rf = AF
    B_rf = B_in

    ! mfi short form
    A_in = A
    B_in = B
    X = 0.0_wp
    call mfi_cgesvx(A_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol), "different results for mfi_cgesvx")

    ! mfi full form, fact = 'N'
    A_in = A
    B_in = B
    X = 0.0_wp
    equed = 'N'
    ipiv_mfi = 0
    AF_mfi = 0.0_wp
    R = 0.0_wp
    C = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    call mfi_gesvx(A_in, B_in, X, RCOND_mfi, fact='N', trans='N', equed=equed, &
                 r=R, c=C, af=AF_mfi, ipiv=ipiv_mfi, ferr=FERR, berr=BERR, &
                 info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol) .and. all(ipiv_mfi == ipiv_rf) .and. &
        all(abs(AF_mfi - AF_rf) <= tol * max(1.0_wp, maxval(abs(AF_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))) .and. &
        equed == equed_rf, "different results for mfi_gesvx")

    ! Badly scaled matrix to exercise the equilibration path, fact = 'E'
    A_eq = A
    A_eq(1,:) = A_eq(1,:) * 1.0e4_wp
    A_eq(:,1) = A_eq(:,1) * 1.0e4_wp
    A_in = A_eq
    B_in = B
    equed_rf = 'N'
    call cgesvx('E', 'N', N, NRHS, A_in, N, AF, N, ipiv_rf, equed_rf, &
                 R_rf, C_rf, B_in, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, &
                 rwork, info_rf)
    call assert(info_rf == 0, "f77 cgesvx failed (fact = 'E')")
    call assert(equed_rf /= 'N', "equilibration did not trigger for cgesvx")
    X_rf = X
    AF_rf = AF
    B_rf = B_in
    A_rf = A_in

    A_in = A_eq
    B_in = B
    X = 0.0_wp
    equed = 'N'
    ipiv_mfi = 0
    AF_mfi = 0.0_wp
    R = 0.0_wp
    C = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    call mfi_gesvx(A_in, B_in, X, RCOND_mfi, fact='E', equed=equed, &
                 r=R, c=C, af=AF_mfi, ipiv=ipiv_mfi, ferr=FERR, berr=BERR, &
                 info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol * max(1.0_wp, maxval(abs(B_rf)))) .and. &
        all(abs(A_in - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))) .and. &
        all(ipiv_mfi == ipiv_rf) .and. equed == equed_rf .and. &
        all(abs(R - R_rf) <= tol) .and. all(abs(C - C_rf) <= tol) .and. &
        all(abs(AF_mfi - AF_rf) <= tol * max(1.0_wp, maxval(abs(AF_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_gesvx (fact = 'E')")

    ! Reuse the factorization, fact = 'F'
    A_in = A_rf
    B_in = B
    call cgesvx('F', 'C', N, NRHS, A_in, N, AF_rf, N, ipiv_rf, equed_rf, &
                 R_rf, C_rf, B_in, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, &
                 rwork, info_rf)
    call assert(info_rf == 0, "f77 cgesvx failed (fact = 'F')")
    X_rf = X
    B_rf = B_in

    A_in = A_rf
    B_in = B
    X = 0.0_wp
    equed = equed_rf
    call mfi_gesvx(A_in, B_in, X, RCOND_mfi, fact='F', trans='C', equed=equed, &
                 r=R_rf, c=C_rf, af=AF_rf, ipiv=ipiv_rf, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol * max(1.0_wp, maxval(abs(B_rf)))) .and. &
        equed == equed_rf, "different results for mfi_gesvx (fact = 'F')")

    call mfi_force_cpu()
end subroutine
subroutine test_zgesvx_gpu
    use f77_lapack, only: zgesvx, f77_gesvx
    use mfi_blas
    use mfi_lapack, only: mfi_gesvx, mfi_zgesvx

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2
    complex(REAL64) :: A(N,N), A_eq(N,N), A_in(N,N), A_rf(N,N)
    complex(REAL64) :: AF(N,N), AF_rf(N,N), AF_mfi(N,N)
    complex(REAL64) :: B(N,NRHS), B_in(N,NRHS), B_rf(N,NRHS)
    complex(REAL64) :: X(N,NRHS), X_rf(N,NRHS)
    real(REAL64) :: R(N), C(N), FERR(NRHS), BERR(NRHS)
    real(REAL64) :: R_rf(N), C_rf(N), FERR_rf(NRHS), BERR_rf(NRHS)
    real(REAL64) :: RCOND_rf, RCOND_mfi, tol
    character :: equed, equed_rf
    integer :: ipiv_rf(N), ipiv_mfi(N), info_rf, info_mfi
    complex(REAL64) :: work(2*N)
    real(REAL64) :: rwork(2*N)
    integer :: i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    R_rf = 0.0_wp
    C_rf = 0.0_wp

    ! Diagonally dominant general matrix and two right-hand sides
    A = 0.0_wp
    do i = 1, N
        A(i,i) = 10.0_wp + i
        A(i, mod(i,N) + 1) = 1.0_wp
    end do
    B = 0.0_wp
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i + j, wp)
        end do
    end do

    ! Reference: f77 driver, fact = 'N' (plain factorization)
    A_in = A
    B_in = B
    equed_rf = 'N'
    call zgesvx('N', 'N', N, NRHS, A_in, N, AF, N, ipiv_rf, equed_rf, &
                 R_rf, C_rf, B_in, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, &
                 rwork, info_rf)
    call assert(info_rf == 0, "f77 zgesvx failed")
    X_rf = X
    AF_rf = AF
    B_rf = B_in

    ! mfi short form
    A_in = A
    B_in = B
    X = 0.0_wp
    call mfi_zgesvx(A_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol), "different results for mfi_zgesvx")

    ! mfi full form, fact = 'N'
    A_in = A
    B_in = B
    X = 0.0_wp
    equed = 'N'
    ipiv_mfi = 0
    AF_mfi = 0.0_wp
    R = 0.0_wp
    C = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    call mfi_gesvx(A_in, B_in, X, RCOND_mfi, fact='N', trans='N', equed=equed, &
                 r=R, c=C, af=AF_mfi, ipiv=ipiv_mfi, ferr=FERR, berr=BERR, &
                 info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol) .and. all(ipiv_mfi == ipiv_rf) .and. &
        all(abs(AF_mfi - AF_rf) <= tol * max(1.0_wp, maxval(abs(AF_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))) .and. &
        equed == equed_rf, "different results for mfi_gesvx")

    ! Badly scaled matrix to exercise the equilibration path, fact = 'E'
    A_eq = A
    A_eq(1,:) = A_eq(1,:) * 1.0e4_wp
    A_eq(:,1) = A_eq(:,1) * 1.0e4_wp
    A_in = A_eq
    B_in = B
    equed_rf = 'N'
    call zgesvx('E', 'N', N, NRHS, A_in, N, AF, N, ipiv_rf, equed_rf, &
                 R_rf, C_rf, B_in, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, &
                 rwork, info_rf)
    call assert(info_rf == 0, "f77 zgesvx failed (fact = 'E')")
    call assert(equed_rf /= 'N', "equilibration did not trigger for zgesvx")
    X_rf = X
    AF_rf = AF
    B_rf = B_in
    A_rf = A_in

    A_in = A_eq
    B_in = B
    X = 0.0_wp
    equed = 'N'
    ipiv_mfi = 0
    AF_mfi = 0.0_wp
    R = 0.0_wp
    C = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    call mfi_gesvx(A_in, B_in, X, RCOND_mfi, fact='E', equed=equed, &
                 r=R, c=C, af=AF_mfi, ipiv=ipiv_mfi, ferr=FERR, berr=BERR, &
                 info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol * max(1.0_wp, maxval(abs(B_rf)))) .and. &
        all(abs(A_in - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))) .and. &
        all(ipiv_mfi == ipiv_rf) .and. equed == equed_rf .and. &
        all(abs(R - R_rf) <= tol) .and. all(abs(C - C_rf) <= tol) .and. &
        all(abs(AF_mfi - AF_rf) <= tol * max(1.0_wp, maxval(abs(AF_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_gesvx (fact = 'E')")

    ! Reuse the factorization, fact = 'F'
    A_in = A_rf
    B_in = B
    call zgesvx('F', 'C', N, NRHS, A_in, N, AF_rf, N, ipiv_rf, equed_rf, &
                 R_rf, C_rf, B_in, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, &
                 rwork, info_rf)
    call assert(info_rf == 0, "f77 zgesvx failed (fact = 'F')")
    X_rf = X
    B_rf = B_in

    A_in = A_rf
    B_in = B
    X = 0.0_wp
    equed = equed_rf
    call mfi_gesvx(A_in, B_in, X, RCOND_mfi, fact='F', trans='C', equed=equed, &
                 r=R_rf, c=C_rf, af=AF_rf, ipiv=ipiv_rf, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(B_in - B_rf) <= tol * max(1.0_wp, maxval(abs(B_rf)))) .and. &
        equed == equed_rf, "different results for mfi_gesvx (fact = 'F')")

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


