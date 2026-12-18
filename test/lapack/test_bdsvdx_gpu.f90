  program test_bdsvdx_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sbdsvdx, dbdsvdx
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
 call test_sbdsvdx_gpu 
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
        "testing [31ms[0m mfi_bdsvdx ([32mGPU[0m) against [31msbdsvdx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dbdsvdx_gpu 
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
        "testing [32md[0m mfi_bdsvdx ([32mGPU[0m) against [32mdbdsvdx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sbdsvdx_gpu
    use f77_lapack, only: sbdsvdx, f77_bdsvdx
    use mfi_blas
    use mfi_lapack, only: mfi_bdsvdx, mfi_sbdsvdx

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 5
    real(REAL32) :: D(N), E(N-1), D0(N), E0(N-1), S(N), S_rf(N), Z(2*N,N+1), Z_rf(2*N,N+1), tol
    real(REAL32) :: work(14*N)
    integer :: iwork(12*N)
    integer :: NS_rf, NS_mfi, info_rf, info_mfi

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    D = 2.0_wp
    E = 1.0_wp
    D0 = D
    E0 = E

    ! Reference: all singular values and vectors
    Z_rf = 0.0_wp
    call sbdsvdx('U', 'V', 'A', N, D, E, 0.0_wp, 0.0_wp, 0, 0, NS_rf, S_rf, &
                 Z_rf, 2*N, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 sbdsvdx failed")

    ! mfi short form (singular values only)
    S = 0.0_wp
    D = D0
    E = E0
    call mfi_sbdsvdx(D, E, S, ns=NS_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. NS_mfi == NS_rf .and. &
        all(abs(S - S_rf) <= tol * max(1.0_wp, maxval(abs(S_rf)))), &
        "different results for mfi_sbdsvdx")

    ! mfi full form: all singular values and vectors
    S = 0.0_wp
    Z = 0.0_wp
    D = D0
    E = E0
    call mfi_bdsvdx(D, E, S, z=Z, ns=NS_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. NS_mfi == NS_rf .and. &
        all(abs(S - S_rf) <= tol * max(1.0_wp, maxval(abs(S_rf)))) .and. &
        all(abs(abs(Z(:,1:NS_rf)) - abs(Z_rf(:,1:NS_rf))) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_bdsvdx (z)")

    ! range = 'I': singular values 2 through 4
    Z_rf = 0.0_wp
    call sbdsvdx('U', 'V', 'I', N, D, E, 0.0_wp, 0.0_wp, 2, 4, NS_rf, S_rf, &
                 Z_rf, 2*N, work, iwork, info_rf)
    call assert(info_rf == 0 .and. NS_rf == 3, "f77 sbdsvdx failed (range = 'I')")
    S = 0.0_wp
    Z = 0.0_wp
    D = D0
    E = E0
    call mfi_bdsvdx(D, E, S, il=2, iu=4, z=Z, ns=NS_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. NS_mfi == NS_rf .and. &
        all(abs(S(1:NS_rf) - S_rf(1:NS_rf)) <= tol * max(1.0_wp, maxval(abs(S_rf(1:NS_rf))))) .and. &
        all(abs(abs(Z(:,1:NS_rf)) - abs(Z_rf(:,1:NS_rf))) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_bdsvdx (range = 'I')")

    ! range = 'V': interval (1.0, 3.0]
    Z_rf = 0.0_wp
    call sbdsvdx('U', 'V', 'V', N, D, E, 1.0_wp, 3.0_wp, 0, 0, NS_rf, S_rf, &
                 Z_rf, 2*N, work, iwork, info_rf)
    call assert(info_rf == 0 .and. NS_rf > 0, "f77 sbdsvdx failed (range = 'V')")
    S = 0.0_wp
    Z = 0.0_wp
    D = D0
    E = E0
    call mfi_bdsvdx(D, E, S, vl=1.0_wp, vu=3.0_wp, z=Z, ns=NS_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. NS_mfi == NS_rf .and. &
        all(abs(S(1:NS_rf) - S_rf(1:NS_rf)) <= tol * max(1.0_wp, maxval(abs(S_rf(1:NS_rf))))) .and. &
        all(abs(abs(Z(:,1:NS_rf)) - abs(Z_rf(:,1:NS_rf))) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_bdsvdx (range = 'V')")

    ! Error paths
    call mfi_bdsvdx(D, E(1:1), S, info=info_mfi)
    call assert(info_mfi == -1001, "short e not rejected by mfi_bdsvdx")

    D = D0
    E = E0
    call mfi_bdsvdx(D, E, S(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short s not rejected by mfi_bdsvdx")

    D = D0
    E = E0
    call mfi_bdsvdx(D, E, S, z=Z(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short z not rejected by mfi_bdsvdx")

    D = D0
    E = E0
    call mfi_bdsvdx(D, E, S, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_bdsvdx")

    D = D0
    E = E0
    call mfi_bdsvdx(D, E, S, vl=0.5_wp, il=1, info=info_mfi)
    call assert(info_mfi == -1001, "mixed range bounds not rejected by mfi_bdsvdx")

    D = D0
    E = E0
    NS_mfi = -1
    call mfi_bdsvdx(D, E, S(1:1), ns=NS_mfi, info=info_mfi)
    call assert(info_mfi == -1001 .and. NS_mfi == 0, &
        "short s not rejected by mfi_bdsvdx (or ns not reset)")
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_bdsvdx")

    NS_mfi = -1
    D = D0
    E = E0
    call mfi_bdsvdx(D, E, S, il=0, iu=N, ns=NS_mfi, info=info_mfi)
    call assert(info_mfi < 0 .and. NS_mfi == 0, &
        "ns not reset for LAPACK argument error in mfi_bdsvdx")

    call mfi_force_cpu()
end subroutine
subroutine test_dbdsvdx_gpu
    use f77_lapack, only: dbdsvdx, f77_bdsvdx
    use mfi_blas
    use mfi_lapack, only: mfi_bdsvdx, mfi_dbdsvdx

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 5
    real(REAL64) :: D(N), E(N-1), D0(N), E0(N-1), S(N), S_rf(N), Z(2*N,N+1), Z_rf(2*N,N+1), tol
    real(REAL64) :: work(14*N)
    integer :: iwork(12*N)
    integer :: NS_rf, NS_mfi, info_rf, info_mfi

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    D = 2.0_wp
    E = 1.0_wp
    D0 = D
    E0 = E

    ! Reference: all singular values and vectors
    Z_rf = 0.0_wp
    call dbdsvdx('U', 'V', 'A', N, D, E, 0.0_wp, 0.0_wp, 0, 0, NS_rf, S_rf, &
                 Z_rf, 2*N, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 dbdsvdx failed")

    ! mfi short form (singular values only)
    S = 0.0_wp
    D = D0
    E = E0
    call mfi_dbdsvdx(D, E, S, ns=NS_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. NS_mfi == NS_rf .and. &
        all(abs(S - S_rf) <= tol * max(1.0_wp, maxval(abs(S_rf)))), &
        "different results for mfi_dbdsvdx")

    ! mfi full form: all singular values and vectors
    S = 0.0_wp
    Z = 0.0_wp
    D = D0
    E = E0
    call mfi_bdsvdx(D, E, S, z=Z, ns=NS_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. NS_mfi == NS_rf .and. &
        all(abs(S - S_rf) <= tol * max(1.0_wp, maxval(abs(S_rf)))) .and. &
        all(abs(abs(Z(:,1:NS_rf)) - abs(Z_rf(:,1:NS_rf))) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_bdsvdx (z)")

    ! range = 'I': singular values 2 through 4
    Z_rf = 0.0_wp
    call dbdsvdx('U', 'V', 'I', N, D, E, 0.0_wp, 0.0_wp, 2, 4, NS_rf, S_rf, &
                 Z_rf, 2*N, work, iwork, info_rf)
    call assert(info_rf == 0 .and. NS_rf == 3, "f77 dbdsvdx failed (range = 'I')")
    S = 0.0_wp
    Z = 0.0_wp
    D = D0
    E = E0
    call mfi_bdsvdx(D, E, S, il=2, iu=4, z=Z, ns=NS_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. NS_mfi == NS_rf .and. &
        all(abs(S(1:NS_rf) - S_rf(1:NS_rf)) <= tol * max(1.0_wp, maxval(abs(S_rf(1:NS_rf))))) .and. &
        all(abs(abs(Z(:,1:NS_rf)) - abs(Z_rf(:,1:NS_rf))) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_bdsvdx (range = 'I')")

    ! range = 'V': interval (1.0, 3.0]
    Z_rf = 0.0_wp
    call dbdsvdx('U', 'V', 'V', N, D, E, 1.0_wp, 3.0_wp, 0, 0, NS_rf, S_rf, &
                 Z_rf, 2*N, work, iwork, info_rf)
    call assert(info_rf == 0 .and. NS_rf > 0, "f77 dbdsvdx failed (range = 'V')")
    S = 0.0_wp
    Z = 0.0_wp
    D = D0
    E = E0
    call mfi_bdsvdx(D, E, S, vl=1.0_wp, vu=3.0_wp, z=Z, ns=NS_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. NS_mfi == NS_rf .and. &
        all(abs(S(1:NS_rf) - S_rf(1:NS_rf)) <= tol * max(1.0_wp, maxval(abs(S_rf(1:NS_rf))))) .and. &
        all(abs(abs(Z(:,1:NS_rf)) - abs(Z_rf(:,1:NS_rf))) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_bdsvdx (range = 'V')")

    ! Error paths
    call mfi_bdsvdx(D, E(1:1), S, info=info_mfi)
    call assert(info_mfi == -1001, "short e not rejected by mfi_bdsvdx")

    D = D0
    E = E0
    call mfi_bdsvdx(D, E, S(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short s not rejected by mfi_bdsvdx")

    D = D0
    E = E0
    call mfi_bdsvdx(D, E, S, z=Z(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short z not rejected by mfi_bdsvdx")

    D = D0
    E = E0
    call mfi_bdsvdx(D, E, S, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_bdsvdx")

    D = D0
    E = E0
    call mfi_bdsvdx(D, E, S, vl=0.5_wp, il=1, info=info_mfi)
    call assert(info_mfi == -1001, "mixed range bounds not rejected by mfi_bdsvdx")

    D = D0
    E = E0
    NS_mfi = -1
    call mfi_bdsvdx(D, E, S(1:1), ns=NS_mfi, info=info_mfi)
    call assert(info_mfi == -1001 .and. NS_mfi == 0, &
        "short s not rejected by mfi_bdsvdx (or ns not reset)")
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_bdsvdx")

    NS_mfi = -1
    D = D0
    E = E0
    call mfi_bdsvdx(D, E, S, il=0, iu=N, ns=NS_mfi, info=info_mfi)
    call assert(info_mfi < 0 .and. NS_mfi == 0, &
        "ns not reset for LAPACK argument error in mfi_bdsvdx")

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


