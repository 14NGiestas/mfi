  program test_stevr_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sstevr, dstevr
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
 call test_sstevr_gpu 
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
        "testing [31ms[0m mfi_stevr ([32mGPU[0m) against [31msstevr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dstevr_gpu 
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
        "testing [32md[0m mfi_stevr ([32mGPU[0m) against [32mdstevr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sstevr_gpu
    use f77_lapack, only: sstevr, f77_stevr
    use mfi_blas
    use mfi_lapack, only: mfi_stevr, mfi_sstevr

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 5
    real(REAL32) :: D(N), E(N-1), D_in(N), E_in(N-1)
    real(REAL32) :: W(N), W_rf(N), Z(N,N), Z_rf(N,N), tol
    integer :: ISUPPZ(2*N), ISUPPZ_rf(2*N)
    real(REAL32), allocatable :: work(:)
    integer, allocatable :: iwork(:)
    integer :: M_rf, M_mfi, info_rf, info_mfi, lwork, liwork

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    D = 2.0_wp
    E = 1.0_wp

    ! Workspace queries through the f77 interface
    allocate(work(1))
    allocate(iwork(1))
    lwork = -1
    liwork = -1
    call sstevr('V', 'A', N, D, E, 0.0_wp, 0.0_wp, 0, 0, 0.0_wp, M_rf, W_rf, &
                 Z_rf, N, ISUPPZ_rf, work, lwork, iwork, liwork, info_rf)
    call assert(info_rf == 0, "workspace query failed for sstevr")
    lwork = int(real(work(1), wp))
    liwork = iwork(1)


    ! n = 0 quick return
    block
        real(REAL32) :: D0(0), E0(0), W0(0)
        integer :: inf0
        call mfi_sstevr(D0, E0, W0, info=inf0)
        call assert(inf0 == 0, "n = 0 failed for mfi_sstevr")
    end block

    deallocate(work)
    deallocate(iwork)
    allocate(work(max(1, lwork)))
    allocate(iwork(max(1, liwork)))

    ! Reference: all eigenvalues and eigenvectors
    D_in = D
    E_in = E
    Z_rf = 0.0_wp
    ISUPPZ_rf = 0
    call sstevr('V', 'A', N, D_in, E_in, 0.0_wp, 0.0_wp, 0, 0, 0.0_wp, M_rf, &
                 W_rf, Z_rf, N, ISUPPZ_rf, work, lwork, iwork, liwork, info_rf)
    call assert(info_rf == 0 .and. M_rf == N, "f77 sstevr failed")

    ! mfi short form (eigenvalues only)
    D_in = D
    E_in = E
    W = 0.0_wp
    call mfi_sstevr(D_in, E_in, W, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))), &
        "different results for mfi_sstevr")

    ! mfi full form: all eigenvalues and eigenvectors
    D_in = D
    E_in = E
    W = 0.0_wp
    Z = 0.0_wp
    ISUPPZ = 0
    call mfi_stevr(D_in, E_in, W, z=Z, m=M_mfi, isuppz=ISUPPZ, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(abs(Z) - abs(Z_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))) .and. &
        all(ISUPPZ == ISUPPZ_rf), "different results for mfi_stevr (z)")

    ! range = 'I': eigenvalues 2 through 4
    D_in = D
    E_in = E
    Z_rf = 0.0_wp
    call sstevr('V', 'I', N, D_in, E_in, 0.0_wp, 0.0_wp, 2, 4, 0.0_wp, M_rf, &
                 W_rf, Z_rf, N, ISUPPZ_rf, work, lwork, iwork, liwork, info_rf)
    call assert(info_rf == 0 .and. M_rf == 3, "f77 sstevr failed (range = 'I')")
    D_in = D
    E_in = E
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_stevr(D_in, E_in, W, il=2, iu=4, z=Z, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W(1:M_rf) - W_rf(1:M_rf)) <= tol * max(1.0_wp, maxval(abs(W_rf(1:M_rf))))) .and. &
        all(abs(abs(Z(:,1:M_rf)) - abs(Z_rf(:,1:M_rf))) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_stevr (range = 'I')")

    ! Error paths
    D_in = D
    E_in = E
    call mfi_stevr(D_in, E_in, W, vl=0.5_wp, il=1, info=info_mfi)
    call assert(info_mfi == -1001, "mixed range bounds not rejected by mfi_stevr")

    call mfi_stevr(D_in, E_in, W, z=Z, isuppz=ISUPPZ(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short isuppz not rejected by mfi_stevr")

    call mfi_stevr(D_in, E_in(1:1), W, info=info_mfi)
    call assert(info_mfi == -1001, "short e not rejected by mfi_stevr")

    M_mfi = -1
    call mfi_stevr(D_in, E_in, W, il=0, iu=N, m=M_mfi, info=info_mfi)
    call assert(info_mfi < 0 .and. M_mfi == 0, &
        "m not reset for LAPACK argument error in mfi_stevr")

    deallocate(work)
    deallocate(iwork)

    call mfi_force_cpu()
end subroutine
subroutine test_dstevr_gpu
    use f77_lapack, only: dstevr, f77_stevr
    use mfi_blas
    use mfi_lapack, only: mfi_stevr, mfi_dstevr

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 5
    real(REAL64) :: D(N), E(N-1), D_in(N), E_in(N-1)
    real(REAL64) :: W(N), W_rf(N), Z(N,N), Z_rf(N,N), tol
    integer :: ISUPPZ(2*N), ISUPPZ_rf(2*N)
    real(REAL64), allocatable :: work(:)
    integer, allocatable :: iwork(:)
    integer :: M_rf, M_mfi, info_rf, info_mfi, lwork, liwork

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    D = 2.0_wp
    E = 1.0_wp

    ! Workspace queries through the f77 interface
    allocate(work(1))
    allocate(iwork(1))
    lwork = -1
    liwork = -1
    call dstevr('V', 'A', N, D, E, 0.0_wp, 0.0_wp, 0, 0, 0.0_wp, M_rf, W_rf, &
                 Z_rf, N, ISUPPZ_rf, work, lwork, iwork, liwork, info_rf)
    call assert(info_rf == 0, "workspace query failed for dstevr")
    lwork = int(real(work(1), wp))
    liwork = iwork(1)


    ! n = 0 quick return
    block
        real(REAL64) :: D0(0), E0(0), W0(0)
        integer :: inf0
        call mfi_dstevr(D0, E0, W0, info=inf0)
        call assert(inf0 == 0, "n = 0 failed for mfi_dstevr")
    end block

    deallocate(work)
    deallocate(iwork)
    allocate(work(max(1, lwork)))
    allocate(iwork(max(1, liwork)))

    ! Reference: all eigenvalues and eigenvectors
    D_in = D
    E_in = E
    Z_rf = 0.0_wp
    ISUPPZ_rf = 0
    call dstevr('V', 'A', N, D_in, E_in, 0.0_wp, 0.0_wp, 0, 0, 0.0_wp, M_rf, &
                 W_rf, Z_rf, N, ISUPPZ_rf, work, lwork, iwork, liwork, info_rf)
    call assert(info_rf == 0 .and. M_rf == N, "f77 dstevr failed")

    ! mfi short form (eigenvalues only)
    D_in = D
    E_in = E
    W = 0.0_wp
    call mfi_dstevr(D_in, E_in, W, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))), &
        "different results for mfi_dstevr")

    ! mfi full form: all eigenvalues and eigenvectors
    D_in = D
    E_in = E
    W = 0.0_wp
    Z = 0.0_wp
    ISUPPZ = 0
    call mfi_stevr(D_in, E_in, W, z=Z, m=M_mfi, isuppz=ISUPPZ, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(abs(Z) - abs(Z_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))) .and. &
        all(ISUPPZ == ISUPPZ_rf), "different results for mfi_stevr (z)")

    ! range = 'I': eigenvalues 2 through 4
    D_in = D
    E_in = E
    Z_rf = 0.0_wp
    call dstevr('V', 'I', N, D_in, E_in, 0.0_wp, 0.0_wp, 2, 4, 0.0_wp, M_rf, &
                 W_rf, Z_rf, N, ISUPPZ_rf, work, lwork, iwork, liwork, info_rf)
    call assert(info_rf == 0 .and. M_rf == 3, "f77 dstevr failed (range = 'I')")
    D_in = D
    E_in = E
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_stevr(D_in, E_in, W, il=2, iu=4, z=Z, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W(1:M_rf) - W_rf(1:M_rf)) <= tol * max(1.0_wp, maxval(abs(W_rf(1:M_rf))))) .and. &
        all(abs(abs(Z(:,1:M_rf)) - abs(Z_rf(:,1:M_rf))) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_stevr (range = 'I')")

    ! Error paths
    D_in = D
    E_in = E
    call mfi_stevr(D_in, E_in, W, vl=0.5_wp, il=1, info=info_mfi)
    call assert(info_mfi == -1001, "mixed range bounds not rejected by mfi_stevr")

    call mfi_stevr(D_in, E_in, W, z=Z, isuppz=ISUPPZ(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short isuppz not rejected by mfi_stevr")

    call mfi_stevr(D_in, E_in(1:1), W, info=info_mfi)
    call assert(info_mfi == -1001, "short e not rejected by mfi_stevr")

    M_mfi = -1
    call mfi_stevr(D_in, E_in, W, il=0, iu=N, m=M_mfi, info=info_mfi)
    call assert(info_mfi < 0 .and. M_mfi == 0, &
        "m not reset for LAPACK argument error in mfi_stevr")

    deallocate(work)
    deallocate(iwork)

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


