  program test_stevx_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sstevx, dstevx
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
 call test_sstevx_gpu 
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
        "testing [31ms[0m mfi_stevx ([32mGPU[0m) against [31msstevx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dstevx_gpu 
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
        "testing [32md[0m mfi_stevx ([32mGPU[0m) against [32mdstevx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sstevx_gpu
    use f77_lapack, only: sstevx, f77_stevx
    use mfi_blas
    use mfi_lapack, only: mfi_stevx, mfi_sstevx

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 5
    real(REAL32) :: D(N), E(N-1), D_in(N), E_in(N-1)
    real(REAL32) :: W(N), W_rf(N), Z(N,N), Z_rf(N,N)
    real(REAL32) :: work(5*N), tol
    integer :: iwork(5*N), IFAIL(N), IFAIL_rf(N)
    integer :: M_rf, M_mfi, info_rf, info_mfi

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    D = 2.0_wp
    E = 1.0_wp

    ! Reference: all eigenvalues and eigenvectors
    D_in = D
    E_in = E
    Z_rf = 0.0_wp
    call sstevx('V', 'A', N, D_in, E_in, 0.0_wp, 0.0_wp, 0, 0, 0.0_wp, &
                 M_rf, W_rf, Z_rf, N, work, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0 .and. M_rf == N, "f77 sstevx failed")

    ! mfi short form (eigenvalues only)
    D_in = D
    E_in = E
    W = 0.0_wp
    call mfi_sstevx(D_in, E_in, W, m=M_mfi, info=info_mfi)
    call assert(M_mfi == M_rf .and. info_mfi == info_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))), &
        "different results for mfi_sstevx")

    ! mfi full form: all eigenvalues and eigenvectors
    D_in = D
    E_in = E
    W = 0.0_wp
    Z = 0.0_wp
    IFAIL = -1
    call mfi_stevx(D_in, E_in, W, z=Z, m=M_mfi, ifail=IFAIL, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(Z - Z_rf) <= tol * max(1.0_wp, maxval(abs(Z_rf)))) .and. &
        all(IFAIL == 0), "different results for mfi_stevx (z)")

    ! range = 'I': eigenvalues 2 through 4
    D_in = D
    E_in = E
    Z_rf = 0.0_wp
    call sstevx('V', 'I', N, D_in, E_in, 0.0_wp, 0.0_wp, 2, 4, 0.0_wp, &
                 M_rf, W_rf, Z_rf, N, work, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0 .and. M_rf == 3, "f77 sstevx failed (range = 'I')")
    D_in = D
    E_in = E
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_stevx(D_in, E_in, W, il=2, iu=4, z=Z, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W(1:M_rf) - W_rf(1:M_rf)) <= tol * max(1.0_wp, maxval(abs(W_rf(1:M_rf))))) .and. &
        all(abs(Z(:,1:M_rf) - Z_rf(:,1:M_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_stevx (range = 'I')")

    ! range = 'V': interval (0.5, 3.5]
    D_in = D
    E_in = E
    Z_rf = 0.0_wp
    call sstevx('V', 'V', N, D_in, E_in, 0.5_wp, 3.5_wp, 0, 0, 0.0_wp, &
                 M_rf, W_rf, Z_rf, N, work, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0 .and. M_rf == 3, "f77 sstevx failed (range = 'V')")
    D_in = D
    E_in = E
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_stevx(D_in, E_in, W, vl=0.5_wp, vu=3.5_wp, z=Z, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W(1:M_rf) - W_rf(1:M_rf)) <= tol * max(1.0_wp, maxval(abs(W_rf(1:M_rf))))) .and. &
        all(abs(Z(:,1:M_rf) - Z_rf(:,1:M_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_stevx (range = 'V')")

    ! Error paths
    D_in = D
    E_in = E
    call mfi_stevx(D_in, E_in, W, vl=0.5_wp, il=1, info=info_mfi)
    call assert(info_mfi == -1001, "mixed range bounds not rejected by mfi_stevx")

    ! LAPACK's own argument check: m must not be garbage when info < 0
    D_in = D
    E_in = E
    M_mfi = -1
    call mfi_stevx(D_in, E_in, W, il=0, iu=N, m=M_mfi, info=info_mfi)
    call assert(info_mfi < 0 .and. M_mfi == 0, &
        "m not reset for LAPACK argument error in mfi_stevx")

    ! n = 0 quick return
    block
        real(REAL32) :: D0(0), E0(0), W0(0)
        integer :: inf0
        call mfi_sstevx(D0, E0, W0, info=inf0)
        call assert(inf0 == 0, "n = 0 failed for mfi_sstevx")
    end block

    call mfi_stevx(D_in, E_in, W, z=Z(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short z not rejected by mfi_stevx")

    call mfi_stevx(D_in, E_in(1:1), W, info=info_mfi)
    call assert(info_mfi == -1001, "short e not rejected by mfi_stevx")

    call mfi_stevx(D_in, E_in, W, ifail=IFAIL(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ifail not rejected by mfi_stevx")

    call mfi_force_cpu()
end subroutine
subroutine test_dstevx_gpu
    use f77_lapack, only: dstevx, f77_stevx
    use mfi_blas
    use mfi_lapack, only: mfi_stevx, mfi_dstevx

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 5
    real(REAL64) :: D(N), E(N-1), D_in(N), E_in(N-1)
    real(REAL64) :: W(N), W_rf(N), Z(N,N), Z_rf(N,N)
    real(REAL64) :: work(5*N), tol
    integer :: iwork(5*N), IFAIL(N), IFAIL_rf(N)
    integer :: M_rf, M_mfi, info_rf, info_mfi

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    D = 2.0_wp
    E = 1.0_wp

    ! Reference: all eigenvalues and eigenvectors
    D_in = D
    E_in = E
    Z_rf = 0.0_wp
    call dstevx('V', 'A', N, D_in, E_in, 0.0_wp, 0.0_wp, 0, 0, 0.0_wp, &
                 M_rf, W_rf, Z_rf, N, work, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0 .and. M_rf == N, "f77 dstevx failed")

    ! mfi short form (eigenvalues only)
    D_in = D
    E_in = E
    W = 0.0_wp
    call mfi_dstevx(D_in, E_in, W, m=M_mfi, info=info_mfi)
    call assert(M_mfi == M_rf .and. info_mfi == info_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))), &
        "different results for mfi_dstevx")

    ! mfi full form: all eigenvalues and eigenvectors
    D_in = D
    E_in = E
    W = 0.0_wp
    Z = 0.0_wp
    IFAIL = -1
    call mfi_stevx(D_in, E_in, W, z=Z, m=M_mfi, ifail=IFAIL, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(Z - Z_rf) <= tol * max(1.0_wp, maxval(abs(Z_rf)))) .and. &
        all(IFAIL == 0), "different results for mfi_stevx (z)")

    ! range = 'I': eigenvalues 2 through 4
    D_in = D
    E_in = E
    Z_rf = 0.0_wp
    call dstevx('V', 'I', N, D_in, E_in, 0.0_wp, 0.0_wp, 2, 4, 0.0_wp, &
                 M_rf, W_rf, Z_rf, N, work, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0 .and. M_rf == 3, "f77 dstevx failed (range = 'I')")
    D_in = D
    E_in = E
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_stevx(D_in, E_in, W, il=2, iu=4, z=Z, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W(1:M_rf) - W_rf(1:M_rf)) <= tol * max(1.0_wp, maxval(abs(W_rf(1:M_rf))))) .and. &
        all(abs(Z(:,1:M_rf) - Z_rf(:,1:M_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_stevx (range = 'I')")

    ! range = 'V': interval (0.5, 3.5]
    D_in = D
    E_in = E
    Z_rf = 0.0_wp
    call dstevx('V', 'V', N, D_in, E_in, 0.5_wp, 3.5_wp, 0, 0, 0.0_wp, &
                 M_rf, W_rf, Z_rf, N, work, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0 .and. M_rf == 3, "f77 dstevx failed (range = 'V')")
    D_in = D
    E_in = E
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_stevx(D_in, E_in, W, vl=0.5_wp, vu=3.5_wp, z=Z, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W(1:M_rf) - W_rf(1:M_rf)) <= tol * max(1.0_wp, maxval(abs(W_rf(1:M_rf))))) .and. &
        all(abs(Z(:,1:M_rf) - Z_rf(:,1:M_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_stevx (range = 'V')")

    ! Error paths
    D_in = D
    E_in = E
    call mfi_stevx(D_in, E_in, W, vl=0.5_wp, il=1, info=info_mfi)
    call assert(info_mfi == -1001, "mixed range bounds not rejected by mfi_stevx")

    ! LAPACK's own argument check: m must not be garbage when info < 0
    D_in = D
    E_in = E
    M_mfi = -1
    call mfi_stevx(D_in, E_in, W, il=0, iu=N, m=M_mfi, info=info_mfi)
    call assert(info_mfi < 0 .and. M_mfi == 0, &
        "m not reset for LAPACK argument error in mfi_stevx")

    ! n = 0 quick return
    block
        real(REAL64) :: D0(0), E0(0), W0(0)
        integer :: inf0
        call mfi_dstevx(D0, E0, W0, info=inf0)
        call assert(inf0 == 0, "n = 0 failed for mfi_dstevx")
    end block

    call mfi_stevx(D_in, E_in, W, z=Z(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short z not rejected by mfi_stevx")

    call mfi_stevx(D_in, E_in(1:1), W, info=info_mfi)
    call assert(info_mfi == -1001, "short e not rejected by mfi_stevx")

    call mfi_stevx(D_in, E_in, W, ifail=IFAIL(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ifail not rejected by mfi_stevx")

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


