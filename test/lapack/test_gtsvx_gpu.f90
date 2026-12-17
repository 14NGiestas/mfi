  program test_gtsvx_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sgtsvx, dgtsvx, cgtsvx, zgtsvx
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
 call test_sgtsvx_gpu 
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
        "testing [31ms[0m mfi_gtsvx ([32mGPU[0m) against [31msgtsvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dgtsvx_gpu 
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
        "testing [32md[0m mfi_gtsvx ([32mGPU[0m) against [32mdgtsvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cgtsvx_gpu 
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
        "testing [34mc[0m mfi_gtsvx ([32mGPU[0m) against [34mcgtsvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zgtsvx_gpu 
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
        "testing [33mz[0m mfi_gtsvx ([32mGPU[0m) against [33mzgtsvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sgtsvx_gpu
    use f77_lapack, only: sgtsvx, f77_gtsvx
    use mfi_blas
    use mfi_lapack, only: mfi_gtsvx, mfi_sgtsvx

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2
    real(REAL32) :: DL(N-1), D(N), DU(N-1)
    real(REAL32) :: DLF(N-1), DF(N), DUF(N-1), DU2(N-2)
    real(REAL32) :: DLF_rf(N-1), DF_rf(N), DUF_rf(N-1), DU2_rf(N-2)
    real(REAL32) :: DLF_mfi(N-1), DF_mfi(N), DUF_mfi(N-1), DU2_mfi(N-2)
    real(REAL32) :: B(N,NRHS), X(N,NRHS), X_rf(N,NRHS)
    real(REAL32) :: FERR(NRHS), BERR(NRHS), FERR_rf(NRHS), BERR_rf(NRHS)
    real(REAL32) :: RCOND_rf, RCOND_mfi, tol
    integer :: IPIV(N), IPIV_rf(N), IPIV_mfi(N), i, j, info_rf, info_mfi
    real(REAL32) :: work(3*N)
    integer :: iwork(N)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Tridiagonal matrix; the zero diagonal entry forces pivoting
    DL = 1.0_wp
    D = [4.0_wp, 0.0_wp, 6.0_wp, 7.0_wp]
    DU = 1.0_wp
    B = 0.0_wp
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i + j, wp)
        end do
    end do

    ! Reference: f77 driver, fact = 'N'
    call sgtsvx('N', 'N', N, NRHS, DL, D, DU, DLF, DF, DUF, DU2, IPIV_rf, &
                 B, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 sgtsvx failed")
    call assert(any(IPIV_rf /= [(i, i = 1, N)]), "no pivoting exercised by sgtsvx")
    X_rf = X
    DLF_rf = DLF
    DF_rf = DF
    DUF_rf = DUF
    DU2_rf = DU2

    ! mfi short form
    X = 0.0_wp
    call mfi_sgtsvx(DL, D, DU, B, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_sgtsvx")

    ! mfi full form, fact = 'N'
    X = 0.0_wp
    DLF_mfi = 0.0_wp
    DF_mfi = 0.0_wp
    DUF_mfi = 0.0_wp
    DU2_mfi = 0.0_wp
    IPIV_mfi = 0
    FERR = 0.0_wp
    BERR = 0.0_wp
    call mfi_gtsvx(DL, D, DU, B, X, RCOND_mfi, fact='N', trans='N', df=DF_mfi, &
                 dlf=DLF_mfi, duf=DUF_mfi, du2=DU2_mfi, ipiv=IPIV_mfi, &
                 ferr=FERR, berr=BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(IPIV_mfi == IPIV_rf) .and. &
        all(abs(DLF_mfi - DLF_rf) <= tol * max(1.0_wp, maxval(abs(DLF_rf)))) .and. &
        all(abs(DF_mfi - DF_rf) <= tol * max(1.0_wp, maxval(abs(DF_rf)))) .and. &
        all(abs(DUF_mfi - DUF_rf) <= tol * max(1.0_wp, maxval(abs(DUF_rf)))) .and. &
        all(abs(DU2_mfi - DU2_rf) <= tol * max(1.0_wp, maxval(abs(DU2_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_gtsvx")

    ! Transposed solve
    call sgtsvx('N', 'T', N, NRHS, DL, D, DU, DLF_mfi, DF_mfi, DUF_mfi, DU2_mfi, &
                 IPIV_mfi, B, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 sgtsvx failed (trans)")
    X_rf = X
    X = 0.0_wp
    call mfi_sgtsvx(DL, D, DU, B, X, RCOND_mfi, trans='T', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_sgtsvx (trans)")

    ! Reuse the factorization, fact = 'F'
    call sgtsvx('F', 'N', N, NRHS, DL, D, DU, DLF_rf, DF_rf, DUF_rf, DU2_rf, &
                 IPIV_rf, B, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 sgtsvx failed (fact = 'F')")
    X_rf = X
    X = 0.0_wp
    call mfi_gtsvx(DL, D, DU, B, X, RCOND_mfi, fact='F', dlf=DLF_rf, df=DF_rf, &
                 duf=DUF_rf, du2=DU2_rf, ipiv=IPIV_rf, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_gtsvx (fact = 'F')")

    ! Error paths
    X = 0.0_wp
    call mfi_sgtsvx(0.0_wp*DL, 0.0_wp*D, 0.0_wp*DU, B, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi > 0 .and. RCOND_mfi == 0.0_wp, &
        "singular matrix not reported by mfi_sgtsvx")

    call mfi_gtsvx(DL, D, DU, B, X, RCOND_mfi, fact='F', info=info_mfi)
    call assert(info_mfi == -1001, "missing factors not rejected by mfi_gtsvx")

    call mfi_gtsvx(DL, D, DU, B, X, RCOND_mfi, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_gtsvx")

    call mfi_gtsvx(DL(1:1), D, DU, B, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short dl not rejected by mfi_gtsvx")

    call mfi_gtsvx(DL, D, DU(1:1), B, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short du not rejected by mfi_gtsvx")

    call mfi_gtsvx(DL, D, DU, B(1:N-1,:), X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short b not rejected by mfi_gtsvx")

    call mfi_gtsvx(DL, D, DU, B, X, RCOND_mfi, ferr=FERR(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_gtsvx")

    call mfi_gtsvx(DL, D, DU, B, X, RCOND_mfi, fact='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid fact not rejected by mfi_gtsvx")

    ! n = 1: dl, du and du2 are empty
    block
        real(REAL32) :: B1(1,1), X1(1,1)
        real(REAL32) :: rc1
        integer :: inf1
        B1 = 1.0_wp
        X1 = 0.0_wp
        call mfi_sgtsvx(DL(1:0), D(1:1), DU(1:0), B1, X1, rc1, info=inf1)
        call assert(inf1 == 0 .and. abs(X1(1,1) - B1(1,1)/D(1)) <= tol, &
            "n = 1 failed for mfi_sgtsvx")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dgtsvx_gpu
    use f77_lapack, only: dgtsvx, f77_gtsvx
    use mfi_blas
    use mfi_lapack, only: mfi_gtsvx, mfi_dgtsvx

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2
    real(REAL64) :: DL(N-1), D(N), DU(N-1)
    real(REAL64) :: DLF(N-1), DF(N), DUF(N-1), DU2(N-2)
    real(REAL64) :: DLF_rf(N-1), DF_rf(N), DUF_rf(N-1), DU2_rf(N-2)
    real(REAL64) :: DLF_mfi(N-1), DF_mfi(N), DUF_mfi(N-1), DU2_mfi(N-2)
    real(REAL64) :: B(N,NRHS), X(N,NRHS), X_rf(N,NRHS)
    real(REAL64) :: FERR(NRHS), BERR(NRHS), FERR_rf(NRHS), BERR_rf(NRHS)
    real(REAL64) :: RCOND_rf, RCOND_mfi, tol
    integer :: IPIV(N), IPIV_rf(N), IPIV_mfi(N), i, j, info_rf, info_mfi
    real(REAL64) :: work(3*N)
    integer :: iwork(N)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Tridiagonal matrix; the zero diagonal entry forces pivoting
    DL = 1.0_wp
    D = [4.0_wp, 0.0_wp, 6.0_wp, 7.0_wp]
    DU = 1.0_wp
    B = 0.0_wp
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i + j, wp)
        end do
    end do

    ! Reference: f77 driver, fact = 'N'
    call dgtsvx('N', 'N', N, NRHS, DL, D, DU, DLF, DF, DUF, DU2, IPIV_rf, &
                 B, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 dgtsvx failed")
    call assert(any(IPIV_rf /= [(i, i = 1, N)]), "no pivoting exercised by dgtsvx")
    X_rf = X
    DLF_rf = DLF
    DF_rf = DF
    DUF_rf = DUF
    DU2_rf = DU2

    ! mfi short form
    X = 0.0_wp
    call mfi_dgtsvx(DL, D, DU, B, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_dgtsvx")

    ! mfi full form, fact = 'N'
    X = 0.0_wp
    DLF_mfi = 0.0_wp
    DF_mfi = 0.0_wp
    DUF_mfi = 0.0_wp
    DU2_mfi = 0.0_wp
    IPIV_mfi = 0
    FERR = 0.0_wp
    BERR = 0.0_wp
    call mfi_gtsvx(DL, D, DU, B, X, RCOND_mfi, fact='N', trans='N', df=DF_mfi, &
                 dlf=DLF_mfi, duf=DUF_mfi, du2=DU2_mfi, ipiv=IPIV_mfi, &
                 ferr=FERR, berr=BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(IPIV_mfi == IPIV_rf) .and. &
        all(abs(DLF_mfi - DLF_rf) <= tol * max(1.0_wp, maxval(abs(DLF_rf)))) .and. &
        all(abs(DF_mfi - DF_rf) <= tol * max(1.0_wp, maxval(abs(DF_rf)))) .and. &
        all(abs(DUF_mfi - DUF_rf) <= tol * max(1.0_wp, maxval(abs(DUF_rf)))) .and. &
        all(abs(DU2_mfi - DU2_rf) <= tol * max(1.0_wp, maxval(abs(DU2_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_gtsvx")

    ! Transposed solve
    call dgtsvx('N', 'T', N, NRHS, DL, D, DU, DLF_mfi, DF_mfi, DUF_mfi, DU2_mfi, &
                 IPIV_mfi, B, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 dgtsvx failed (trans)")
    X_rf = X
    X = 0.0_wp
    call mfi_dgtsvx(DL, D, DU, B, X, RCOND_mfi, trans='T', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_dgtsvx (trans)")

    ! Reuse the factorization, fact = 'F'
    call dgtsvx('F', 'N', N, NRHS, DL, D, DU, DLF_rf, DF_rf, DUF_rf, DU2_rf, &
                 IPIV_rf, B, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 dgtsvx failed (fact = 'F')")
    X_rf = X
    X = 0.0_wp
    call mfi_gtsvx(DL, D, DU, B, X, RCOND_mfi, fact='F', dlf=DLF_rf, df=DF_rf, &
                 duf=DUF_rf, du2=DU2_rf, ipiv=IPIV_rf, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_gtsvx (fact = 'F')")

    ! Error paths
    X = 0.0_wp
    call mfi_dgtsvx(0.0_wp*DL, 0.0_wp*D, 0.0_wp*DU, B, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi > 0 .and. RCOND_mfi == 0.0_wp, &
        "singular matrix not reported by mfi_dgtsvx")

    call mfi_gtsvx(DL, D, DU, B, X, RCOND_mfi, fact='F', info=info_mfi)
    call assert(info_mfi == -1001, "missing factors not rejected by mfi_gtsvx")

    call mfi_gtsvx(DL, D, DU, B, X, RCOND_mfi, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_gtsvx")

    call mfi_gtsvx(DL(1:1), D, DU, B, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short dl not rejected by mfi_gtsvx")

    call mfi_gtsvx(DL, D, DU(1:1), B, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short du not rejected by mfi_gtsvx")

    call mfi_gtsvx(DL, D, DU, B(1:N-1,:), X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short b not rejected by mfi_gtsvx")

    call mfi_gtsvx(DL, D, DU, B, X, RCOND_mfi, ferr=FERR(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_gtsvx")

    call mfi_gtsvx(DL, D, DU, B, X, RCOND_mfi, fact='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid fact not rejected by mfi_gtsvx")

    ! n = 1: dl, du and du2 are empty
    block
        real(REAL64) :: B1(1,1), X1(1,1)
        real(REAL64) :: rc1
        integer :: inf1
        B1 = 1.0_wp
        X1 = 0.0_wp
        call mfi_dgtsvx(DL(1:0), D(1:1), DU(1:0), B1, X1, rc1, info=inf1)
        call assert(inf1 == 0 .and. abs(X1(1,1) - B1(1,1)/D(1)) <= tol, &
            "n = 1 failed for mfi_dgtsvx")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_cgtsvx_gpu
    use f77_lapack, only: cgtsvx, f77_gtsvx
    use mfi_blas
    use mfi_lapack, only: mfi_gtsvx, mfi_cgtsvx

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2
    complex(REAL32) :: DL(N-1), D(N), DU(N-1)
    complex(REAL32) :: DLF(N-1), DF(N), DUF(N-1), DU2(N-2)
    complex(REAL32) :: DLF_rf(N-1), DF_rf(N), DUF_rf(N-1), DU2_rf(N-2)
    complex(REAL32) :: DLF_mfi(N-1), DF_mfi(N), DUF_mfi(N-1), DU2_mfi(N-2)
    complex(REAL32) :: B(N,NRHS), X(N,NRHS), X_rf(N,NRHS)
    real(REAL32) :: FERR(NRHS), BERR(NRHS), FERR_rf(NRHS), BERR_rf(NRHS)
    real(REAL32) :: RCOND_rf, RCOND_mfi, tol
    integer :: IPIV(N), IPIV_rf(N), IPIV_mfi(N), i, j, info_rf, info_mfi
    complex(REAL32) :: work(2*N)
    real(REAL32) :: rwork(N)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Tridiagonal matrix; the zero diagonal entry forces pivoting
    DL = 1.0_wp
    D = [4.0_wp, 0.0_wp, 6.0_wp, 7.0_wp]
    DU = 1.0_wp
    DL = cmplx(1.0_wp, 0.5_wp, wp)
    D = cmplx([4.0_wp, 0.0_wp, 6.0_wp, 7.0_wp], 0.5_wp, wp)
    DU = cmplx(1.0_wp, -0.5_wp, wp)
    B = 0.0_wp
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = cmplx(real(i + j, wp), real(i - j, wp), wp)
        end do
    end do

    ! Reference: f77 driver, fact = 'N'
    call cgtsvx('N', 'N', N, NRHS, DL, D, DU, DLF, DF, DUF, DU2, IPIV_rf, &
                 B, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 cgtsvx failed")
    call assert(any(IPIV_rf /= [(i, i = 1, N)]), "no pivoting exercised by cgtsvx")
    X_rf = X
    DLF_rf = DLF
    DF_rf = DF
    DUF_rf = DUF
    DU2_rf = DU2

    ! mfi short form
    X = 0.0_wp
    call mfi_cgtsvx(DL, D, DU, B, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_cgtsvx")

    ! mfi full form, fact = 'N'
    X = 0.0_wp
    DLF_mfi = 0.0_wp
    DF_mfi = 0.0_wp
    DUF_mfi = 0.0_wp
    DU2_mfi = 0.0_wp
    IPIV_mfi = 0
    FERR = 0.0_wp
    BERR = 0.0_wp
    call mfi_gtsvx(DL, D, DU, B, X, RCOND_mfi, fact='N', trans='N', df=DF_mfi, &
                 dlf=DLF_mfi, duf=DUF_mfi, du2=DU2_mfi, ipiv=IPIV_mfi, &
                 ferr=FERR, berr=BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(IPIV_mfi == IPIV_rf) .and. &
        all(abs(DLF_mfi - DLF_rf) <= tol * max(1.0_wp, maxval(abs(DLF_rf)))) .and. &
        all(abs(DF_mfi - DF_rf) <= tol * max(1.0_wp, maxval(abs(DF_rf)))) .and. &
        all(abs(DUF_mfi - DUF_rf) <= tol * max(1.0_wp, maxval(abs(DUF_rf)))) .and. &
        all(abs(DU2_mfi - DU2_rf) <= tol * max(1.0_wp, maxval(abs(DU2_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_gtsvx")

    ! Transposed solve
    call cgtsvx('N', 'C', N, NRHS, DL, D, DU, DLF_mfi, DF_mfi, DUF_mfi, DU2_mfi, &
                 IPIV_mfi, B, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 cgtsvx failed (trans)")
    X_rf = X
    X = 0.0_wp
    call mfi_cgtsvx(DL, D, DU, B, X, RCOND_mfi, trans='C', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_cgtsvx (trans)")

    ! Reuse the factorization, fact = 'F'
    call cgtsvx('F', 'N', N, NRHS, DL, D, DU, DLF_rf, DF_rf, DUF_rf, DU2_rf, &
                 IPIV_rf, B, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 cgtsvx failed (fact = 'F')")
    X_rf = X
    X = 0.0_wp
    call mfi_gtsvx(DL, D, DU, B, X, RCOND_mfi, fact='F', dlf=DLF_rf, df=DF_rf, &
                 duf=DUF_rf, du2=DU2_rf, ipiv=IPIV_rf, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_gtsvx (fact = 'F')")

    ! Error paths
    X = 0.0_wp
    call mfi_cgtsvx(0.0_wp*DL, 0.0_wp*D, 0.0_wp*DU, B, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi > 0 .and. RCOND_mfi == 0.0_wp, &
        "singular matrix not reported by mfi_cgtsvx")

    call mfi_gtsvx(DL, D, DU, B, X, RCOND_mfi, fact='F', info=info_mfi)
    call assert(info_mfi == -1001, "missing factors not rejected by mfi_gtsvx")

    call mfi_gtsvx(DL, D, DU, B, X, RCOND_mfi, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_gtsvx")

    call mfi_gtsvx(DL(1:1), D, DU, B, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short dl not rejected by mfi_gtsvx")

    call mfi_gtsvx(DL, D, DU(1:1), B, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short du not rejected by mfi_gtsvx")

    call mfi_gtsvx(DL, D, DU, B(1:N-1,:), X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short b not rejected by mfi_gtsvx")

    call mfi_gtsvx(DL, D, DU, B, X, RCOND_mfi, ferr=FERR(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_gtsvx")

    call mfi_gtsvx(DL, D, DU, B, X, RCOND_mfi, fact='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid fact not rejected by mfi_gtsvx")

    ! n = 1: dl, du and du2 are empty
    block
        complex(REAL32) :: B1(1,1), X1(1,1)
        real(REAL32) :: rc1
        integer :: inf1
        B1 = 1.0_wp
        X1 = 0.0_wp
        call mfi_cgtsvx(DL(1:0), D(1:1), DU(1:0), B1, X1, rc1, info=inf1)
        call assert(inf1 == 0 .and. abs(X1(1,1) - B1(1,1)/D(1)) <= tol, &
            "n = 1 failed for mfi_cgtsvx")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zgtsvx_gpu
    use f77_lapack, only: zgtsvx, f77_gtsvx
    use mfi_blas
    use mfi_lapack, only: mfi_gtsvx, mfi_zgtsvx

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2
    complex(REAL64) :: DL(N-1), D(N), DU(N-1)
    complex(REAL64) :: DLF(N-1), DF(N), DUF(N-1), DU2(N-2)
    complex(REAL64) :: DLF_rf(N-1), DF_rf(N), DUF_rf(N-1), DU2_rf(N-2)
    complex(REAL64) :: DLF_mfi(N-1), DF_mfi(N), DUF_mfi(N-1), DU2_mfi(N-2)
    complex(REAL64) :: B(N,NRHS), X(N,NRHS), X_rf(N,NRHS)
    real(REAL64) :: FERR(NRHS), BERR(NRHS), FERR_rf(NRHS), BERR_rf(NRHS)
    real(REAL64) :: RCOND_rf, RCOND_mfi, tol
    integer :: IPIV(N), IPIV_rf(N), IPIV_mfi(N), i, j, info_rf, info_mfi
    complex(REAL64) :: work(2*N)
    real(REAL64) :: rwork(N)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Tridiagonal matrix; the zero diagonal entry forces pivoting
    DL = 1.0_wp
    D = [4.0_wp, 0.0_wp, 6.0_wp, 7.0_wp]
    DU = 1.0_wp
    DL = cmplx(1.0_wp, 0.5_wp, wp)
    D = cmplx([4.0_wp, 0.0_wp, 6.0_wp, 7.0_wp], 0.5_wp, wp)
    DU = cmplx(1.0_wp, -0.5_wp, wp)
    B = 0.0_wp
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = cmplx(real(i + j, wp), real(i - j, wp), wp)
        end do
    end do

    ! Reference: f77 driver, fact = 'N'
    call zgtsvx('N', 'N', N, NRHS, DL, D, DU, DLF, DF, DUF, DU2, IPIV_rf, &
                 B, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 zgtsvx failed")
    call assert(any(IPIV_rf /= [(i, i = 1, N)]), "no pivoting exercised by zgtsvx")
    X_rf = X
    DLF_rf = DLF
    DF_rf = DF
    DUF_rf = DUF
    DU2_rf = DU2

    ! mfi short form
    X = 0.0_wp
    call mfi_zgtsvx(DL, D, DU, B, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_zgtsvx")

    ! mfi full form, fact = 'N'
    X = 0.0_wp
    DLF_mfi = 0.0_wp
    DF_mfi = 0.0_wp
    DUF_mfi = 0.0_wp
    DU2_mfi = 0.0_wp
    IPIV_mfi = 0
    FERR = 0.0_wp
    BERR = 0.0_wp
    call mfi_gtsvx(DL, D, DU, B, X, RCOND_mfi, fact='N', trans='N', df=DF_mfi, &
                 dlf=DLF_mfi, duf=DUF_mfi, du2=DU2_mfi, ipiv=IPIV_mfi, &
                 ferr=FERR, berr=BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(IPIV_mfi == IPIV_rf) .and. &
        all(abs(DLF_mfi - DLF_rf) <= tol * max(1.0_wp, maxval(abs(DLF_rf)))) .and. &
        all(abs(DF_mfi - DF_rf) <= tol * max(1.0_wp, maxval(abs(DF_rf)))) .and. &
        all(abs(DUF_mfi - DUF_rf) <= tol * max(1.0_wp, maxval(abs(DUF_rf)))) .and. &
        all(abs(DU2_mfi - DU2_rf) <= tol * max(1.0_wp, maxval(abs(DU2_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_gtsvx")

    ! Transposed solve
    call zgtsvx('N', 'C', N, NRHS, DL, D, DU, DLF_mfi, DF_mfi, DUF_mfi, DU2_mfi, &
                 IPIV_mfi, B, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 zgtsvx failed (trans)")
    X_rf = X
    X = 0.0_wp
    call mfi_zgtsvx(DL, D, DU, B, X, RCOND_mfi, trans='C', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_zgtsvx (trans)")

    ! Reuse the factorization, fact = 'F'
    call zgtsvx('F', 'N', N, NRHS, DL, D, DU, DLF_rf, DF_rf, DUF_rf, DU2_rf, &
                 IPIV_rf, B, N, X, N, RCOND_rf, FERR_rf, BERR_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 zgtsvx failed (fact = 'F')")
    X_rf = X
    X = 0.0_wp
    call mfi_gtsvx(DL, D, DU, B, X, RCOND_mfi, fact='F', dlf=DLF_rf, df=DF_rf, &
                 duf=DUF_rf, du2=DU2_rf, ipiv=IPIV_rf, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_gtsvx (fact = 'F')")

    ! Error paths
    X = 0.0_wp
    call mfi_zgtsvx(0.0_wp*DL, 0.0_wp*D, 0.0_wp*DU, B, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi > 0 .and. RCOND_mfi == 0.0_wp, &
        "singular matrix not reported by mfi_zgtsvx")

    call mfi_gtsvx(DL, D, DU, B, X, RCOND_mfi, fact='F', info=info_mfi)
    call assert(info_mfi == -1001, "missing factors not rejected by mfi_gtsvx")

    call mfi_gtsvx(DL, D, DU, B, X, RCOND_mfi, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_gtsvx")

    call mfi_gtsvx(DL(1:1), D, DU, B, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short dl not rejected by mfi_gtsvx")

    call mfi_gtsvx(DL, D, DU(1:1), B, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short du not rejected by mfi_gtsvx")

    call mfi_gtsvx(DL, D, DU, B(1:N-1,:), X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short b not rejected by mfi_gtsvx")

    call mfi_gtsvx(DL, D, DU, B, X, RCOND_mfi, ferr=FERR(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_gtsvx")

    call mfi_gtsvx(DL, D, DU, B, X, RCOND_mfi, fact='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid fact not rejected by mfi_gtsvx")

    ! n = 1: dl, du and du2 are empty
    block
        complex(REAL64) :: B1(1,1), X1(1,1)
        real(REAL64) :: rc1
        integer :: inf1
        B1 = 1.0_wp
        X1 = 0.0_wp
        call mfi_zgtsvx(DL(1:0), D(1:1), DU(1:0), B1, X1, rc1, info=inf1)
        call assert(inf1 == 0 .and. abs(X1(1,1) - B1(1,1)/D(1)) <= tol, &
            "n = 1 failed for mfi_zgtsvx")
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


