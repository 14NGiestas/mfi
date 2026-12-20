  program test_herfs_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: cherfs, zherfs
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
 call test_cherfs_gpu 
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
        "testing [34mc[0m mfi_herfs ([32mGPU[0m) against [34mcherfs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zherfs_gpu 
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
        "testing [33mz[0m mfi_herfs ([32mGPU[0m) against [33mzherfs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_cherfs_gpu
    use f77_lapack, only: cherfs, f77_herfs, chetrf, chetrs
    use mfi_blas
    use mfi_lapack, only: mfi_herfs

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2
    complex(REAL32) :: A(N,N), AF(N,N), B(N,NRHS)
    complex(REAL32) :: X(N,NRHS), X_rf(N,NRHS), X_mfi(N,NRHS)
    complex(REAL32) :: work2(64)
    real(REAL32) :: FERR_rf(NRHS), BERR_rf(NRHS), FERR(NRHS), BERR(NRHS)
    complex(REAL32) :: work_rf(3*N)
    real(REAL32) :: rwork_rf(N)
    integer :: IPIV(N), IPIV0(N)
    complex(REAL32) :: A0(N,N), AF0(N,N), B0(N,NRHS)
    real(REAL32) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Hermitian (symmetric) indefinite matrix
    A = 0.0_wp
    A(1,1) = 4.0_wp
    A(2,2) = -2.0_wp
    A(3,3) = 3.0_wp
    A(4,4) = 1.0_wp
    do i = 1, N-1
        A(i,i+1) = 1.0_wp
        A(i+1,i) = 1.0_wp
    end do
    do i = 1, N-1
        A(i,i+1) = cmplx(1.0_wp, 0.5_wp, wp)
        A(i+1,i) = cmplx(1.0_wp, -0.5_wp, wp)
    end do
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i - j, wp) + 0.5_wp
        end do
    end do

    ! Factorization with pivoting and a perturbed initial solution
    AF = A
    call chetrf('U', N, AF, N, IPIV, work2, size(work2), info)
    call assert(info == 0, "chetrf failed")
    X = B
    call chetrs('U', N, NRHS, AF, N, IPIV, X, N, info)
    call assert(info == 0, "chetrs failed")
    X = X + 0.01_wp * B

    ! Reference
    X_rf = X
    call cherfs('U', N, NRHS, A, N, AF, N, IPIV, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 cherfs failed")

    ! mfi
    X_mfi = X
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_herfs(A, AF, B, X_mfi, IPIV, FERR, BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X_mfi - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_herfs")

    ! Lower triangle
    AF = A
    call chetrf('L', N, AF, N, IPIV, work2, size(work2), info)
    call assert(info == 0, "chetrf failed (lower)")
    X = B
    call chetrs('L', N, NRHS, AF, N, IPIV, X, N, info)
    call assert(info == 0, "chetrs failed (lower)")
    X = X + 0.01_wp * B
    X_rf = X
    call cherfs('L', N, NRHS, A, N, AF, N, IPIV, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, rwork_rf, info)
    call assert(info == 0, "f77 cherfs failed (lower)")
    X_mfi = X
    call mfi_herfs(A, AF, B, X_mfi, IPIV, FERR, BERR, uplo='L', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(X_mfi - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_herfs (lower)")

    ! Lowercase uplo selects the same triangle
    X_mfi = X
    call mfi_herfs(A, AF, B, X_mfi, IPIV, FERR, BERR, uplo='l', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(X_mfi - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_herfs (uplo = 'l')")

    ! Error paths
    A0 = A
    AF0 = AF
    B0 = B
    IPIV0 = IPIV
    X_mfi = X
    call mfi_herfs(A, AF, B, X_mfi, IPIV(1:N-1), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_herfs")
    call mfi_herfs(A, AF(1:N-1,:), B, X_mfi, IPIV, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short af not rejected by mfi_herfs")
    call mfi_herfs(A, AF, B, X_mfi, IPIV, FERR, BERR(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short berr not rejected by mfi_herfs")
    call mfi_herfs(A, AF, B, X_mfi, IPIV, FERR, BERR, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_herfs")
    call mfi_herfs(A(1:N-1,:), AF, B, X_mfi, IPIV, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short a not rejected by mfi_herfs")
    call mfi_herfs(A, AF(:,1:N-1), B, X_mfi, IPIV, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short af (columns) not rejected by mfi_herfs")
    call mfi_herfs(A, AF, B(1:N-1,:), X_mfi, IPIV, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short b not rejected by mfi_herfs")
    call mfi_herfs(A, AF, B, X_mfi(:,1:1), IPIV, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_herfs")
    call mfi_herfs(A, AF, B, X_mfi, IPIV, FERR(1:1), BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_herfs")

    call assert(all(A == A0) .and. all(AF == AF0) .and. all(B == B0) .and. &
        all(IPIV == IPIV0), "a, af, b or ipiv modified by mfi_herfs")

    call mfi_force_cpu()
end subroutine
subroutine test_zherfs_gpu
    use f77_lapack, only: zherfs, f77_herfs, zhetrf, zhetrs
    use mfi_blas
    use mfi_lapack, only: mfi_herfs

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2
    complex(REAL64) :: A(N,N), AF(N,N), B(N,NRHS)
    complex(REAL64) :: X(N,NRHS), X_rf(N,NRHS), X_mfi(N,NRHS)
    complex(REAL64) :: work2(64)
    real(REAL64) :: FERR_rf(NRHS), BERR_rf(NRHS), FERR(NRHS), BERR(NRHS)
    complex(REAL64) :: work_rf(3*N)
    real(REAL64) :: rwork_rf(N)
    integer :: IPIV(N), IPIV0(N)
    complex(REAL64) :: A0(N,N), AF0(N,N), B0(N,NRHS)
    real(REAL64) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Hermitian (symmetric) indefinite matrix
    A = 0.0_wp
    A(1,1) = 4.0_wp
    A(2,2) = -2.0_wp
    A(3,3) = 3.0_wp
    A(4,4) = 1.0_wp
    do i = 1, N-1
        A(i,i+1) = 1.0_wp
        A(i+1,i) = 1.0_wp
    end do
    do i = 1, N-1
        A(i,i+1) = cmplx(1.0_wp, 0.5_wp, wp)
        A(i+1,i) = cmplx(1.0_wp, -0.5_wp, wp)
    end do
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i - j, wp) + 0.5_wp
        end do
    end do

    ! Factorization with pivoting and a perturbed initial solution
    AF = A
    call zhetrf('U', N, AF, N, IPIV, work2, size(work2), info)
    call assert(info == 0, "zhetrf failed")
    X = B
    call zhetrs('U', N, NRHS, AF, N, IPIV, X, N, info)
    call assert(info == 0, "zhetrs failed")
    X = X + 0.01_wp * B

    ! Reference
    X_rf = X
    call zherfs('U', N, NRHS, A, N, AF, N, IPIV, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 zherfs failed")

    ! mfi
    X_mfi = X
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_herfs(A, AF, B, X_mfi, IPIV, FERR, BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X_mfi - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_herfs")

    ! Lower triangle
    AF = A
    call zhetrf('L', N, AF, N, IPIV, work2, size(work2), info)
    call assert(info == 0, "zhetrf failed (lower)")
    X = B
    call zhetrs('L', N, NRHS, AF, N, IPIV, X, N, info)
    call assert(info == 0, "zhetrs failed (lower)")
    X = X + 0.01_wp * B
    X_rf = X
    call zherfs('L', N, NRHS, A, N, AF, N, IPIV, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, rwork_rf, info)
    call assert(info == 0, "f77 zherfs failed (lower)")
    X_mfi = X
    call mfi_herfs(A, AF, B, X_mfi, IPIV, FERR, BERR, uplo='L', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(X_mfi - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(maxval(abs(FERR_rf)), epsilon(1.0_wp))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(maxval(abs(BERR_rf)), epsilon(1.0_wp))), &
        "different results for mfi_herfs (lower)")

    ! Lowercase uplo selects the same triangle
    X_mfi = X
    call mfi_herfs(A, AF, B, X_mfi, IPIV, FERR, BERR, uplo='l', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(X_mfi - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_herfs (uplo = 'l')")

    ! Error paths
    A0 = A
    AF0 = AF
    B0 = B
    IPIV0 = IPIV
    X_mfi = X
    call mfi_herfs(A, AF, B, X_mfi, IPIV(1:N-1), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_herfs")
    call mfi_herfs(A, AF(1:N-1,:), B, X_mfi, IPIV, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short af not rejected by mfi_herfs")
    call mfi_herfs(A, AF, B, X_mfi, IPIV, FERR, BERR(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short berr not rejected by mfi_herfs")
    call mfi_herfs(A, AF, B, X_mfi, IPIV, FERR, BERR, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_herfs")
    call mfi_herfs(A(1:N-1,:), AF, B, X_mfi, IPIV, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short a not rejected by mfi_herfs")
    call mfi_herfs(A, AF(:,1:N-1), B, X_mfi, IPIV, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short af (columns) not rejected by mfi_herfs")
    call mfi_herfs(A, AF, B(1:N-1,:), X_mfi, IPIV, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short b not rejected by mfi_herfs")
    call mfi_herfs(A, AF, B, X_mfi(:,1:1), IPIV, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short x not rejected by mfi_herfs")
    call mfi_herfs(A, AF, B, X_mfi, IPIV, FERR(1:1), BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ferr not rejected by mfi_herfs")

    call assert(all(A == A0) .and. all(AF == AF0) .and. all(B == B0) .and. &
        all(IPIV == IPIV0), "a, af, b or ipiv modified by mfi_herfs")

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


