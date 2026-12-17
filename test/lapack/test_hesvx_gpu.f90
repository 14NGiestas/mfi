  program test_hesvx_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: chesvx, zhesvx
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
 call test_chesvx_gpu 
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
        "testing [34mc[0m mfi_hesvx ([32mGPU[0m) against [34mchesvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zhesvx_gpu 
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
        "testing [33mz[0m mfi_hesvx ([32mGPU[0m) against [33mzhesvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_chesvx_gpu
    use f77_lapack, only: chesvx, f77_hesvx
    use mfi_blas
    use mfi_lapack, only: mfi_hesvx, mfi_chesvx

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2
    complex(REAL32) :: A(N,N), A_in(N,N)
    complex(REAL32) :: AF(N,N), AF_rf(N,N), AF_mfi(N,N)
    complex(REAL32) :: B(N,NRHS), B_in(N,NRHS)
    complex(REAL32) :: X(N,NRHS), X_rf(N,NRHS)
    real(REAL32) :: FERR(NRHS), BERR(NRHS), FERR_rf(NRHS), BERR_rf(NRHS)
    real(REAL32) :: RCOND_rf, RCOND_mfi, tol
    integer :: ipiv(N), ipiv_rf(N), ipiv_mfi(N), info_rf, info_mfi, lwork
    complex(REAL32), allocatable :: work(:)
    real(REAL32) :: rwork(N)
    integer :: i, j
    logical :: af_ok

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Symmetric indefinite matrix: the zero diagonal entries force a 2x2 pivot
    A = 0.0_wp
    A(1,1) = 0.0_wp
    A(2,2) = 0.0_wp
    A(3,3) = 1.0_wp
    A(4,4) = 3.0_wp
    A(1,2) = 1.0_wp
    A(2,3) = 1.0_wp
    A(3,4) = 1.0_wp
    A(2,1) = A(1,2)
    A(3,2) = A(2,3)
    A(4,3) = A(3,4)
    B = 0.0_wp
    do i = 1, N
        B(i,1) = real(i, wp)
        B(i,2) = real(N + 1 - i, wp)
    end do

    ! Workspace query through the f77 interface
    allocate(work(1))
    lwork = -1
    call chesvx('N', 'U', N, NRHS, A, N, AF, N, ipiv_rf, B, N, X, N, RCOND_rf, &
                 FERR_rf, BERR_rf, work, lwork, rwork, info_rf)
    call assert(info_rf == 0, "workspace query failed for chesvx")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))

    ! Reference: f77 driver, fact = 'N', uplo = 'U'
    A_in = A
    B_in = B
    call chesvx('N', 'U', N, NRHS, A_in, N, AF, N, ipiv_rf, B_in, N, X, N, &
                 RCOND_rf, FERR_rf, BERR_rf, work, lwork, rwork, info_rf)
    call assert(info_rf == 0, "f77 chesvx failed")
    X_rf = X
    AF_rf = AF

    ! mfi short form
    A_in = A
    B_in = B
    X = 0.0_wp
    call mfi_chesvx(A_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_chesvx")

    ! mfi full form, fact = 'N'
    A_in = A
    B_in = B
    X = 0.0_wp
    ipiv_mfi = 0
    AF_mfi = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    call mfi_hesvx(A_in, B_in, X, RCOND_mfi, uplo='U', fact='N', af=AF_mfi, &
                 ipiv=ipiv_mfi, ferr=FERR, berr=BERR, info=info_mfi)
    ! Only the stored triangle of AF is meaningful (the rest is untouched)
    af_ok = .true.
    do j = 1, N
        do i = 1, j
            af_ok = af_ok .and. abs(AF_mfi(i,j) - AF_rf(i,j)) <= tol * max(1.0_wp, maxval(abs(A)))
        end do
    end do
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(ipiv_mfi == ipiv_rf) .and. af_ok .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_hesvx")

    ! Reuse the factorization, fact = 'F'
    A_in = A
    B_in = B
    call chesvx('F', 'U', N, NRHS, A_in, N, AF_rf, N, ipiv_rf, B_in, N, X, N, &
                 RCOND_rf, FERR_rf, BERR_rf, work, lwork, rwork, info_rf)
    call assert(info_rf == 0, "f77 chesvx failed (fact = 'F')")
    X_rf = X

    A_in = A
    B_in = B
    X = 0.0_wp
    call mfi_hesvx(A_in, B_in, X, RCOND_mfi, uplo='U', fact='F', af=AF_rf, &
                 ipiv=ipiv_rf, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_hesvx (fact = 'F')")

    ! Lower triangle
    A_in = A
    B_in = B
    call chesvx('N', 'L', N, NRHS, A_in, N, AF, N, ipiv_rf, B_in, N, X, N, &
                 RCOND_rf, FERR_rf, BERR_rf, work, lwork, rwork, info_rf)
    call assert(info_rf == 0, "f77 chesvx failed (uplo = 'L')")
    X_rf = X
    AF_rf = AF

    A_in = A
    B_in = B
    X = 0.0_wp
    call mfi_chesvx(A_in, B_in, X, RCOND_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_chesvx (uplo = 'L')")

    ! mfi full form, lower triangle
    A_in = A
    B_in = B
    X = 0.0_wp
    ipiv_mfi = 0
    AF_mfi = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    call mfi_hesvx(A_in, B_in, X, RCOND_mfi, uplo='L', fact='N', af=AF_mfi, &
                 ipiv=ipiv_mfi, ferr=FERR, berr=BERR, info=info_mfi)
    af_ok = .true.
    do j = 1, N
        do i = j, N
            af_ok = af_ok .and. abs(AF_mfi(i,j) - AF_rf(i,j)) <= tol * max(1.0_wp, maxval(abs(A)))
        end do
    end do
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(ipiv_mfi == ipiv_rf) .and. af_ok .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_hesvx (uplo = 'L')")

    ! Error paths
    A_in = 0.0_wp
    B_in = B
    X = 0.0_wp
    call mfi_chesvx(A_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi > 0 .and. RCOND_mfi == 0.0_wp, &
        "singular matrix not reported by mfi_chesvx")

    A_in = A
    B_in = B
    call mfi_hesvx(A_in, B_in, X, RCOND_mfi, fact='F', info=info_mfi)
    call assert(info_mfi == -1001, "missing af/ipiv not rejected by mfi_hesvx")

    deallocate(work)

    call mfi_force_cpu()
end subroutine
subroutine test_zhesvx_gpu
    use f77_lapack, only: zhesvx, f77_hesvx
    use mfi_blas
    use mfi_lapack, only: mfi_hesvx, mfi_zhesvx

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2
    complex(REAL64) :: A(N,N), A_in(N,N)
    complex(REAL64) :: AF(N,N), AF_rf(N,N), AF_mfi(N,N)
    complex(REAL64) :: B(N,NRHS), B_in(N,NRHS)
    complex(REAL64) :: X(N,NRHS), X_rf(N,NRHS)
    real(REAL64) :: FERR(NRHS), BERR(NRHS), FERR_rf(NRHS), BERR_rf(NRHS)
    real(REAL64) :: RCOND_rf, RCOND_mfi, tol
    integer :: ipiv(N), ipiv_rf(N), ipiv_mfi(N), info_rf, info_mfi, lwork
    complex(REAL64), allocatable :: work(:)
    real(REAL64) :: rwork(N)
    integer :: i, j
    logical :: af_ok

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Symmetric indefinite matrix: the zero diagonal entries force a 2x2 pivot
    A = 0.0_wp
    A(1,1) = 0.0_wp
    A(2,2) = 0.0_wp
    A(3,3) = 1.0_wp
    A(4,4) = 3.0_wp
    A(1,2) = 1.0_wp
    A(2,3) = 1.0_wp
    A(3,4) = 1.0_wp
    A(2,1) = A(1,2)
    A(3,2) = A(2,3)
    A(4,3) = A(3,4)
    B = 0.0_wp
    do i = 1, N
        B(i,1) = real(i, wp)
        B(i,2) = real(N + 1 - i, wp)
    end do

    ! Workspace query through the f77 interface
    allocate(work(1))
    lwork = -1
    call zhesvx('N', 'U', N, NRHS, A, N, AF, N, ipiv_rf, B, N, X, N, RCOND_rf, &
                 FERR_rf, BERR_rf, work, lwork, rwork, info_rf)
    call assert(info_rf == 0, "workspace query failed for zhesvx")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))

    ! Reference: f77 driver, fact = 'N', uplo = 'U'
    A_in = A
    B_in = B
    call zhesvx('N', 'U', N, NRHS, A_in, N, AF, N, ipiv_rf, B_in, N, X, N, &
                 RCOND_rf, FERR_rf, BERR_rf, work, lwork, rwork, info_rf)
    call assert(info_rf == 0, "f77 zhesvx failed")
    X_rf = X
    AF_rf = AF

    ! mfi short form
    A_in = A
    B_in = B
    X = 0.0_wp
    call mfi_zhesvx(A_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_zhesvx")

    ! mfi full form, fact = 'N'
    A_in = A
    B_in = B
    X = 0.0_wp
    ipiv_mfi = 0
    AF_mfi = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    call mfi_hesvx(A_in, B_in, X, RCOND_mfi, uplo='U', fact='N', af=AF_mfi, &
                 ipiv=ipiv_mfi, ferr=FERR, berr=BERR, info=info_mfi)
    ! Only the stored triangle of AF is meaningful (the rest is untouched)
    af_ok = .true.
    do j = 1, N
        do i = 1, j
            af_ok = af_ok .and. abs(AF_mfi(i,j) - AF_rf(i,j)) <= tol * max(1.0_wp, maxval(abs(A)))
        end do
    end do
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(ipiv_mfi == ipiv_rf) .and. af_ok .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_hesvx")

    ! Reuse the factorization, fact = 'F'
    A_in = A
    B_in = B
    call zhesvx('F', 'U', N, NRHS, A_in, N, AF_rf, N, ipiv_rf, B_in, N, X, N, &
                 RCOND_rf, FERR_rf, BERR_rf, work, lwork, rwork, info_rf)
    call assert(info_rf == 0, "f77 zhesvx failed (fact = 'F')")
    X_rf = X

    A_in = A
    B_in = B
    X = 0.0_wp
    call mfi_hesvx(A_in, B_in, X, RCOND_mfi, uplo='U', fact='F', af=AF_rf, &
                 ipiv=ipiv_rf, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_hesvx (fact = 'F')")

    ! Lower triangle
    A_in = A
    B_in = B
    call zhesvx('N', 'L', N, NRHS, A_in, N, AF, N, ipiv_rf, B_in, N, X, N, &
                 RCOND_rf, FERR_rf, BERR_rf, work, lwork, rwork, info_rf)
    call assert(info_rf == 0, "f77 zhesvx failed (uplo = 'L')")
    X_rf = X
    AF_rf = AF

    A_in = A
    B_in = B
    X = 0.0_wp
    call mfi_zhesvx(A_in, B_in, X, RCOND_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_zhesvx (uplo = 'L')")

    ! mfi full form, lower triangle
    A_in = A
    B_in = B
    X = 0.0_wp
    ipiv_mfi = 0
    AF_mfi = 0.0_wp
    FERR = 0.0_wp
    BERR = 0.0_wp
    call mfi_hesvx(A_in, B_in, X, RCOND_mfi, uplo='L', fact='N', af=AF_mfi, &
                 ipiv=ipiv_mfi, ferr=FERR, berr=BERR, info=info_mfi)
    af_ok = .true.
    do j = 1, N
        do i = j, N
            af_ok = af_ok .and. abs(AF_mfi(i,j) - AF_rf(i,j)) <= tol * max(1.0_wp, maxval(abs(A)))
        end do
    end do
    call assert(info_mfi == info_rf .and. abs(RCOND_mfi - RCOND_rf) <= tol .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(ipiv_mfi == ipiv_rf) .and. af_ok .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_hesvx (uplo = 'L')")

    ! Error paths
    A_in = 0.0_wp
    B_in = B
    X = 0.0_wp
    call mfi_zhesvx(A_in, B_in, X, RCOND_mfi, info=info_mfi)
    call assert(info_mfi > 0 .and. RCOND_mfi == 0.0_wp, &
        "singular matrix not reported by mfi_zhesvx")

    A_in = A
    B_in = B
    call mfi_hesvx(A_in, B_in, X, RCOND_mfi, fact='F', info=info_mfi)
    call assert(info_mfi == -1001, "missing af/ipiv not rejected by mfi_hesvx")

    deallocate(work)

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


