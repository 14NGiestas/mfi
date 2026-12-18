  program test_sygvx_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: ssygvx, dsygvx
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
 call test_ssygvx_gpu 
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
        "testing [31ms[0m mfi_sygvx ([32mGPU[0m) against [31mssygvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dsygvx_gpu 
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
        "testing [32md[0m mfi_sygvx ([32mGPU[0m) against [32mdsygvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_ssygvx_gpu
    use f77_lapack, only: ssygvx, f77_sygvx
    use mfi_blas
    use mfi_lapack, only: mfi_sygvx, mfi_ssygvx

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 5
    real(REAL32) :: A(N,N), A0(N,N), B(N,N), B0(N,N)
    real(REAL32) :: W(N), W_rf(N), tol
    real(REAL32) :: Z(N,N), Z_rf(N,N)
    integer :: iwork(5*N), IFAIL(N), IFAIL_rf(N)
    integer :: M_rf, M_mfi, info_rf, info_mfi, lwork, i
    real(REAL32), allocatable :: work(:)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Symmetric/Hermitian A and positive definite B
    A = 0.0_wp
    B = 0.0_wp
    do i = 1, N
        A(i,i) = 2.0_wp + i
        B(i,i) = 10.0_wp + i
        if (i < N) then
            A(i,i+1) = 1.0_wp
            A(i+1,i) = 1.0_wp
            B(i,i+1) = 1.0_wp
            B(i+1,i) = 1.0_wp
        end if
    end do
    A0 = A
    B0 = B

    ! Workspace query through the f77 interface
    allocate(work(1))
    lwork = -1
    call ssygvx(1, 'V', 'A', 'U', N, A, N, B, N, 0.0_wp, 0.0_wp, 0, 0, 0.0_wp, &
                 M_rf, W_rf, Z_rf, N, work, lwork, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0, "workspace query failed for ssygvx")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))

    ! Reference: all eigenvalues and eigenvectors, itype = 1
    A = A0
    B = B0
    Z_rf = 0.0_wp
    call ssygvx(1, 'V', 'A', 'U', N, A, N, B, N, 0.0_wp, 0.0_wp, 0, 0, 0.0_wp, &
                 M_rf, W_rf, Z_rf, N, work, lwork, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0 .and. M_rf == N, "f77 ssygvx failed")

    ! mfi short form (eigenvalues only)
    A = A0
    B = B0
    W = 0.0_wp
    call mfi_ssygvx(A, B, W, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))), &
        "different results for mfi_ssygvx")

    ! mfi full form: all eigenvalues and eigenvectors
    A = A0
    B = B0
    W = 0.0_wp
    Z = 0.0_wp
    IFAIL = -1
    call mfi_sygvx(A, B, W, z=Z, m=M_mfi, ifail=IFAIL, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(abs(Z) - abs(Z_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))) .and. &
        all(IFAIL(1:M_rf) == 0), "different results for mfi_sygvx (z)")

    ! itype = 2 (A*B*x = lambda*x)
    A = A0
    B = B0
    Z_rf = 0.0_wp
    call ssygvx(2, 'V', 'A', 'U', N, A, N, B, N, 0.0_wp, 0.0_wp, 0, 0, 0.0_wp, &
                 M_rf, W_rf, Z_rf, N, work, lwork, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0, "f77 ssygvx failed (itype = 2)")
    A = A0
    B = B0
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_sygvx(A, B, W, itype=2, z=Z, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(abs(Z) - abs(Z_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_sygvx (itype = 2)")

    ! range = 'I': eigenvalues 2 through 4
    A = A0
    B = B0
    Z_rf = 0.0_wp
    call ssygvx(1, 'V', 'I', 'U', N, A, N, B, N, 0.0_wp, 0.0_wp, 2, 4, 0.0_wp, &
                 M_rf, W_rf, Z_rf, N, work, lwork, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0 .and. M_rf == 3, "f77 ssygvx failed (range = 'I')")
    A = A0
    B = B0
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_sygvx(A, B, W, il=2, iu=4, z=Z, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W(1:M_rf) - W_rf(1:M_rf)) <= tol * max(1.0_wp, maxval(abs(W_rf(1:M_rf))))) .and. &
        all(abs(abs(Z(:,1:M_rf)) - abs(Z_rf(:,1:M_rf))) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_sygvx (range = 'I')")

    ! Lower triangle
    A = A0
    B = B0
    Z_rf = 0.0_wp
    call ssygvx(1, 'V', 'A', 'L', N, A, N, B, N, 0.0_wp, 0.0_wp, 0, 0, 0.0_wp, &
                 M_rf, W_rf, Z_rf, N, work, lwork, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0, "f77 ssygvx failed (uplo = 'L')")
    A = A0
    B = B0
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_sygvx(A, B, W, uplo='L', z=Z, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(abs(Z) - abs(Z_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_sygvx (uplo = 'L')")

    ! range = 'V': interval (-1.0, 1.0] (all eigenvalues)
    A = A0
    B = B0
    Z_rf = 0.0_wp
    call ssygvx(1, 'V', 'V', 'U', N, A, N, B, N, -1.0_wp, 1.0_wp, 0, 0, 0.0_wp, &
                 M_rf, W_rf, Z_rf, N, work, lwork, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0 .and. M_rf >= 1, "f77 ssygvx failed (range = 'V')")
    A = A0
    B = B0
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_sygvx(A, B, W, vl=-1.0_wp, vu=1.0_wp, z=Z, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W(1:M_rf) - W_rf(1:M_rf)) <= tol * max(1.0_wp, maxval(abs(W_rf(1:M_rf))))) .and. &
        all(abs(abs(Z(:,1:M_rf)) - abs(Z_rf(:,1:M_rf))) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_sygvx (range = 'V')")

    ! n = 0 quick return
    block
        real(REAL32) :: A0b(0,0), B0b(0,0), Z0(1,1)
        real(REAL32) :: W0(1)
        integer :: inf0
        A0b = 0.0_wp
        B0b = 0.0_wp
        Z0 = 0.0_wp
        W0 = 0.0_wp
        call mfi_sygvx(A0b, B0b, W0, z=Z0, info=inf0)
        call assert(inf0 == 0, "n = 0 failed for mfi_sygvx")
    end block

    ! Error paths
    A = A0
    B = B0
    call mfi_sygvx(A, B, W, vl=0.5_wp, il=1, info=info_mfi)
    call assert(info_mfi == -1001, "mixed range bounds not rejected by mfi_sygvx")

    call mfi_sygvx(A, B, W, itype=0, info=info_mfi)
    call assert(info_mfi == -1001, "invalid itype not rejected by mfi_sygvx")

    call mfi_sygvx(A, B(1:1,1:1), W, info=info_mfi)
    call assert(info_mfi == -1001, "short b not rejected by mfi_sygvx")

    call mfi_sygvx(A, B, W, z=Z(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short z not rejected by mfi_sygvx")

    M_mfi = -1
    call mfi_sygvx(A, B, W, il=0, iu=N, m=M_mfi, info=info_mfi)
    call assert(info_mfi < 0 .and. M_mfi == 0, &
        "m not reset for LAPACK argument error in mfi_sygvx")

    deallocate(work)

    call mfi_force_cpu()
end subroutine
subroutine test_dsygvx_gpu
    use f77_lapack, only: dsygvx, f77_sygvx
    use mfi_blas
    use mfi_lapack, only: mfi_sygvx, mfi_dsygvx

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 5
    real(REAL64) :: A(N,N), A0(N,N), B(N,N), B0(N,N)
    real(REAL64) :: W(N), W_rf(N), tol
    real(REAL64) :: Z(N,N), Z_rf(N,N)
    integer :: iwork(5*N), IFAIL(N), IFAIL_rf(N)
    integer :: M_rf, M_mfi, info_rf, info_mfi, lwork, i
    real(REAL64), allocatable :: work(:)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Symmetric/Hermitian A and positive definite B
    A = 0.0_wp
    B = 0.0_wp
    do i = 1, N
        A(i,i) = 2.0_wp + i
        B(i,i) = 10.0_wp + i
        if (i < N) then
            A(i,i+1) = 1.0_wp
            A(i+1,i) = 1.0_wp
            B(i,i+1) = 1.0_wp
            B(i+1,i) = 1.0_wp
        end if
    end do
    A0 = A
    B0 = B

    ! Workspace query through the f77 interface
    allocate(work(1))
    lwork = -1
    call dsygvx(1, 'V', 'A', 'U', N, A, N, B, N, 0.0_wp, 0.0_wp, 0, 0, 0.0_wp, &
                 M_rf, W_rf, Z_rf, N, work, lwork, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0, "workspace query failed for dsygvx")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))

    ! Reference: all eigenvalues and eigenvectors, itype = 1
    A = A0
    B = B0
    Z_rf = 0.0_wp
    call dsygvx(1, 'V', 'A', 'U', N, A, N, B, N, 0.0_wp, 0.0_wp, 0, 0, 0.0_wp, &
                 M_rf, W_rf, Z_rf, N, work, lwork, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0 .and. M_rf == N, "f77 dsygvx failed")

    ! mfi short form (eigenvalues only)
    A = A0
    B = B0
    W = 0.0_wp
    call mfi_dsygvx(A, B, W, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))), &
        "different results for mfi_dsygvx")

    ! mfi full form: all eigenvalues and eigenvectors
    A = A0
    B = B0
    W = 0.0_wp
    Z = 0.0_wp
    IFAIL = -1
    call mfi_sygvx(A, B, W, z=Z, m=M_mfi, ifail=IFAIL, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(abs(Z) - abs(Z_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))) .and. &
        all(IFAIL(1:M_rf) == 0), "different results for mfi_sygvx (z)")

    ! itype = 2 (A*B*x = lambda*x)
    A = A0
    B = B0
    Z_rf = 0.0_wp
    call dsygvx(2, 'V', 'A', 'U', N, A, N, B, N, 0.0_wp, 0.0_wp, 0, 0, 0.0_wp, &
                 M_rf, W_rf, Z_rf, N, work, lwork, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0, "f77 dsygvx failed (itype = 2)")
    A = A0
    B = B0
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_sygvx(A, B, W, itype=2, z=Z, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(abs(Z) - abs(Z_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_sygvx (itype = 2)")

    ! range = 'I': eigenvalues 2 through 4
    A = A0
    B = B0
    Z_rf = 0.0_wp
    call dsygvx(1, 'V', 'I', 'U', N, A, N, B, N, 0.0_wp, 0.0_wp, 2, 4, 0.0_wp, &
                 M_rf, W_rf, Z_rf, N, work, lwork, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0 .and. M_rf == 3, "f77 dsygvx failed (range = 'I')")
    A = A0
    B = B0
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_sygvx(A, B, W, il=2, iu=4, z=Z, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W(1:M_rf) - W_rf(1:M_rf)) <= tol * max(1.0_wp, maxval(abs(W_rf(1:M_rf))))) .and. &
        all(abs(abs(Z(:,1:M_rf)) - abs(Z_rf(:,1:M_rf))) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_sygvx (range = 'I')")

    ! Lower triangle
    A = A0
    B = B0
    Z_rf = 0.0_wp
    call dsygvx(1, 'V', 'A', 'L', N, A, N, B, N, 0.0_wp, 0.0_wp, 0, 0, 0.0_wp, &
                 M_rf, W_rf, Z_rf, N, work, lwork, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0, "f77 dsygvx failed (uplo = 'L')")
    A = A0
    B = B0
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_sygvx(A, B, W, uplo='L', z=Z, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(abs(Z) - abs(Z_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_sygvx (uplo = 'L')")

    ! range = 'V': interval (-1.0, 1.0] (all eigenvalues)
    A = A0
    B = B0
    Z_rf = 0.0_wp
    call dsygvx(1, 'V', 'V', 'U', N, A, N, B, N, -1.0_wp, 1.0_wp, 0, 0, 0.0_wp, &
                 M_rf, W_rf, Z_rf, N, work, lwork, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0 .and. M_rf >= 1, "f77 dsygvx failed (range = 'V')")
    A = A0
    B = B0
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_sygvx(A, B, W, vl=-1.0_wp, vu=1.0_wp, z=Z, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W(1:M_rf) - W_rf(1:M_rf)) <= tol * max(1.0_wp, maxval(abs(W_rf(1:M_rf))))) .and. &
        all(abs(abs(Z(:,1:M_rf)) - abs(Z_rf(:,1:M_rf))) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_sygvx (range = 'V')")

    ! n = 0 quick return
    block
        real(REAL64) :: A0b(0,0), B0b(0,0), Z0(1,1)
        real(REAL64) :: W0(1)
        integer :: inf0
        A0b = 0.0_wp
        B0b = 0.0_wp
        Z0 = 0.0_wp
        W0 = 0.0_wp
        call mfi_sygvx(A0b, B0b, W0, z=Z0, info=inf0)
        call assert(inf0 == 0, "n = 0 failed for mfi_sygvx")
    end block

    ! Error paths
    A = A0
    B = B0
    call mfi_sygvx(A, B, W, vl=0.5_wp, il=1, info=info_mfi)
    call assert(info_mfi == -1001, "mixed range bounds not rejected by mfi_sygvx")

    call mfi_sygvx(A, B, W, itype=0, info=info_mfi)
    call assert(info_mfi == -1001, "invalid itype not rejected by mfi_sygvx")

    call mfi_sygvx(A, B(1:1,1:1), W, info=info_mfi)
    call assert(info_mfi == -1001, "short b not rejected by mfi_sygvx")

    call mfi_sygvx(A, B, W, z=Z(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short z not rejected by mfi_sygvx")

    M_mfi = -1
    call mfi_sygvx(A, B, W, il=0, iu=N, m=M_mfi, info=info_mfi)
    call assert(info_mfi < 0 .and. M_mfi == 0, &
        "m not reset for LAPACK argument error in mfi_sygvx")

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


