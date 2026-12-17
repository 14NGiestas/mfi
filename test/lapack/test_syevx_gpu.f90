  program test_syevx_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: ssyevx, dsyevx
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
 call test_ssyevx_gpu 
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
        "testing [31ms[0m mfi_syevx ([32mGPU[0m) against [31mssyevx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dsyevx_gpu 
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
        "testing [32md[0m mfi_syevx ([32mGPU[0m) against [32mdsyevx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_ssyevx_gpu
    use f77_lapack, only: ssyevx, f77_syevx
    use mfi_blas
    use mfi_lapack, only: mfi_syevx, mfi_ssyevx

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 5
    real(REAL32) :: A(N,N), A_in(N,N)
    real(REAL32) :: W(N), W_rf(N), Z(N,N), Z_rf(N,N)
    real(REAL32) :: tol
    real(REAL32), allocatable :: work(:)
    integer :: iwork(5*N), IFAIL(N), IFAIL_rf(N)
    integer :: M_rf, M_mfi, info_rf, info_mfi, lwork, i

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    do i = 1, N
        A(i,i) = 2.0_wp + i
        if (i < N) A(i,i+1) = 1.0_wp
        if (i < N) A(i+1,i) = 1.0_wp
    end do
    A(1,N) = 0.5_wp
    A(N,1) = 0.5_wp

    ! Workspace query through the f77 interface
    allocate(work(1))
    lwork = -1
    call ssyevx('V', 'A', 'U', N, A, N, 0.0_wp, 0.0_wp, 0, 0, 0.0_wp, &
                 M_rf, W_rf, Z, N, work, lwork, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0, "workspace query failed for ssyevx")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))

    ! Reference: all eigenvalues and eigenvectors
    A_in = A
    Z_rf = 0.0_wp
    call ssyevx('V', 'A', 'U', N, A_in, N, 0.0_wp, 0.0_wp, 0, 0, 0.0_wp, &
                 M_rf, W_rf, Z_rf, N, work, lwork, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0 .and. M_rf == N, "f77 ssyevx failed")

    ! mfi short form (eigenvalues only)
    A_in = A
    W = 0.0_wp
    call mfi_ssyevx(A_in, W, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))), &
        "different results for mfi_ssyevx")

    ! mfi full form: all eigenvalues and eigenvectors
    A_in = A
    W = 0.0_wp
    Z = 0.0_wp
    IFAIL = -1
    call mfi_syevx(A_in, W, z=Z, m=M_mfi, ifail=IFAIL, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(Z - Z_rf) <= tol * max(1.0_wp, maxval(abs(Z_rf)))) .and. &
        all(IFAIL == 0), "different results for mfi_syevx (z)")

    ! range = 'I': eigenvalues 2 through 4
    A_in = A
    Z_rf = 0.0_wp
    call ssyevx('V', 'I', 'U', N, A_in, N, 0.0_wp, 0.0_wp, 2, 4, 0.0_wp, &
                 M_rf, W_rf, Z_rf, N, work, lwork, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0 .and. M_rf == 3, "f77 ssyevx failed (range = 'I')")
    A_in = A
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_syevx(A_in, W, il=2, iu=4, z=Z, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W(1:M_rf) - W_rf(1:M_rf)) <= tol * max(1.0_wp, maxval(abs(W_rf(1:M_rf))))) .and. &
        all(abs(Z(:,1:M_rf) - Z_rf(:,1:M_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_syevx (range = 'I')")

    ! range = 'V': interval (1.0, 6.0]
    A_in = A
    Z_rf = 0.0_wp
    call ssyevx('V', 'V', 'U', N, A_in, N, 1.0_wp, 6.0_wp, 0, 0, 0.0_wp, &
                 M_rf, W_rf, Z_rf, N, work, lwork, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0 .and. M_rf >= 1, "f77 ssyevx failed (range = 'V')")
    A_in = A
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_syevx(A_in, W, vl=1.0_wp, vu=6.0_wp, z=Z, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W(1:M_rf) - W_rf(1:M_rf)) <= tol * max(1.0_wp, maxval(abs(W_rf(1:M_rf))))) .and. &
        all(abs(Z(:,1:M_rf) - Z_rf(:,1:M_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_syevx (range = 'V')")

    ! Lower triangle
    A_in = A
    Z_rf = 0.0_wp
    call ssyevx('V', 'A', 'L', N, A_in, N, 0.0_wp, 0.0_wp, 0, 0, 0.0_wp, &
                 M_rf, W_rf, Z_rf, N, work, lwork, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0 .and. M_rf == N, "f77 ssyevx failed (uplo = 'L')")
    A_in = A
    W = 0.0_wp
    Z = 0.0_wp
    M_mfi = -1
    call mfi_ssyevx(A_in, W, uplo='L', z=Z, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(Z - Z_rf) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_ssyevx (uplo = 'L')")

    ! Error paths
    A_in = A
    call mfi_syevx(A_in, W, vl=0.5_wp, il=1, info=info_mfi)
    call assert(info_mfi == -1001, "mixed range bounds not rejected by mfi_syevx")

    A_in = A
    M_mfi = -1
    call mfi_syevx(A_in, W, z=Z(1:1,1:1), m=M_mfi, info=info_mfi)
    call assert(info_mfi == -1001 .and. M_mfi == 0, "short z not rejected by mfi_syevx")

    A_in = A
    M_mfi = -1
    call mfi_syevx(A_in, W(1:1), m=M_mfi, info=info_mfi)
    call assert(info_mfi == -1001 .and. M_mfi == 0, "short w not rejected by mfi_syevx")

    A_in = A
    call mfi_syevx(A_in, W, ifail=IFAIL(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ifail not rejected by mfi_syevx")

    ! LAPACK's own argument check: m must not be garbage when info < 0
    A_in = A
    M_mfi = -1
    call mfi_syevx(A_in, W, il=0, iu=N, m=M_mfi, info=info_mfi)
    call assert(info_mfi < 0 .and. M_mfi == 0, &
        "m not reset for LAPACK argument error in mfi_syevx")

    ! n = 0 quick return
    block
        real(REAL32) :: A0(0,0), W0(0)
        integer :: inf0
        call mfi_ssyevx(A0, W0, info=inf0)
        call assert(inf0 == 0, "n = 0 failed for mfi_ssyevx")
    end block

    deallocate(work)

    call mfi_force_cpu()
end subroutine
subroutine test_dsyevx_gpu
    use f77_lapack, only: dsyevx, f77_syevx
    use mfi_blas
    use mfi_lapack, only: mfi_syevx, mfi_dsyevx

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 5
    real(REAL64) :: A(N,N), A_in(N,N)
    real(REAL64) :: W(N), W_rf(N), Z(N,N), Z_rf(N,N)
    real(REAL64) :: tol
    real(REAL64), allocatable :: work(:)
    integer :: iwork(5*N), IFAIL(N), IFAIL_rf(N)
    integer :: M_rf, M_mfi, info_rf, info_mfi, lwork, i

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    do i = 1, N
        A(i,i) = 2.0_wp + i
        if (i < N) A(i,i+1) = 1.0_wp
        if (i < N) A(i+1,i) = 1.0_wp
    end do
    A(1,N) = 0.5_wp
    A(N,1) = 0.5_wp

    ! Workspace query through the f77 interface
    allocate(work(1))
    lwork = -1
    call dsyevx('V', 'A', 'U', N, A, N, 0.0_wp, 0.0_wp, 0, 0, 0.0_wp, &
                 M_rf, W_rf, Z, N, work, lwork, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0, "workspace query failed for dsyevx")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))

    ! Reference: all eigenvalues and eigenvectors
    A_in = A
    Z_rf = 0.0_wp
    call dsyevx('V', 'A', 'U', N, A_in, N, 0.0_wp, 0.0_wp, 0, 0, 0.0_wp, &
                 M_rf, W_rf, Z_rf, N, work, lwork, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0 .and. M_rf == N, "f77 dsyevx failed")

    ! mfi short form (eigenvalues only)
    A_in = A
    W = 0.0_wp
    call mfi_dsyevx(A_in, W, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))), &
        "different results for mfi_dsyevx")

    ! mfi full form: all eigenvalues and eigenvectors
    A_in = A
    W = 0.0_wp
    Z = 0.0_wp
    IFAIL = -1
    call mfi_syevx(A_in, W, z=Z, m=M_mfi, ifail=IFAIL, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(Z - Z_rf) <= tol * max(1.0_wp, maxval(abs(Z_rf)))) .and. &
        all(IFAIL == 0), "different results for mfi_syevx (z)")

    ! range = 'I': eigenvalues 2 through 4
    A_in = A
    Z_rf = 0.0_wp
    call dsyevx('V', 'I', 'U', N, A_in, N, 0.0_wp, 0.0_wp, 2, 4, 0.0_wp, &
                 M_rf, W_rf, Z_rf, N, work, lwork, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0 .and. M_rf == 3, "f77 dsyevx failed (range = 'I')")
    A_in = A
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_syevx(A_in, W, il=2, iu=4, z=Z, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W(1:M_rf) - W_rf(1:M_rf)) <= tol * max(1.0_wp, maxval(abs(W_rf(1:M_rf))))) .and. &
        all(abs(Z(:,1:M_rf) - Z_rf(:,1:M_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_syevx (range = 'I')")

    ! range = 'V': interval (1.0, 6.0]
    A_in = A
    Z_rf = 0.0_wp
    call dsyevx('V', 'V', 'U', N, A_in, N, 1.0_wp, 6.0_wp, 0, 0, 0.0_wp, &
                 M_rf, W_rf, Z_rf, N, work, lwork, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0 .and. M_rf >= 1, "f77 dsyevx failed (range = 'V')")
    A_in = A
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_syevx(A_in, W, vl=1.0_wp, vu=6.0_wp, z=Z, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W(1:M_rf) - W_rf(1:M_rf)) <= tol * max(1.0_wp, maxval(abs(W_rf(1:M_rf))))) .and. &
        all(abs(Z(:,1:M_rf) - Z_rf(:,1:M_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_syevx (range = 'V')")

    ! Lower triangle
    A_in = A
    Z_rf = 0.0_wp
    call dsyevx('V', 'A', 'L', N, A_in, N, 0.0_wp, 0.0_wp, 0, 0, 0.0_wp, &
                 M_rf, W_rf, Z_rf, N, work, lwork, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0 .and. M_rf == N, "f77 dsyevx failed (uplo = 'L')")
    A_in = A
    W = 0.0_wp
    Z = 0.0_wp
    M_mfi = -1
    call mfi_dsyevx(A_in, W, uplo='L', z=Z, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(Z - Z_rf) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_dsyevx (uplo = 'L')")

    ! Error paths
    A_in = A
    call mfi_syevx(A_in, W, vl=0.5_wp, il=1, info=info_mfi)
    call assert(info_mfi == -1001, "mixed range bounds not rejected by mfi_syevx")

    A_in = A
    M_mfi = -1
    call mfi_syevx(A_in, W, z=Z(1:1,1:1), m=M_mfi, info=info_mfi)
    call assert(info_mfi == -1001 .and. M_mfi == 0, "short z not rejected by mfi_syevx")

    A_in = A
    M_mfi = -1
    call mfi_syevx(A_in, W(1:1), m=M_mfi, info=info_mfi)
    call assert(info_mfi == -1001 .and. M_mfi == 0, "short w not rejected by mfi_syevx")

    A_in = A
    call mfi_syevx(A_in, W, ifail=IFAIL(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ifail not rejected by mfi_syevx")

    ! LAPACK's own argument check: m must not be garbage when info < 0
    A_in = A
    M_mfi = -1
    call mfi_syevx(A_in, W, il=0, iu=N, m=M_mfi, info=info_mfi)
    call assert(info_mfi < 0 .and. M_mfi == 0, &
        "m not reset for LAPACK argument error in mfi_syevx")

    ! n = 0 quick return
    block
        real(REAL64) :: A0(0,0), W0(0)
        integer :: inf0
        call mfi_dsyevx(A0, W0, info=inf0)
        call assert(inf0 == 0, "n = 0 failed for mfi_dsyevx")
    end block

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


