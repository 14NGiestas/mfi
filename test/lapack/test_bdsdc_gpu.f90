  program test_bdsdc_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sbdsdc, dbdsdc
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
 call test_sbdsdc_gpu 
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
        "testing [31ms[0m mfi_bdsdc ([32mGPU[0m) against [31msbdsdc[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dbdsdc_gpu 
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
        "testing [32md[0m mfi_bdsdc ([32mGPU[0m) against [32mdbdsdc[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sbdsdc_gpu
    use f77_lapack, only: sbdsdc, f77_bdsdc
    use mfi_blas
    use mfi_lapack, only: mfi_bdsdc, mfi_sbdsdc

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 5
    real(REAL32) :: D(N), E(N-1), D0(N), E0(N-1), D_rf(N)
    real(REAL32) :: U(N,N), U_rf(N,N), VT(N,N), VT_rf(N,N), tol
    real(REAL32) :: q(1), work(3*N*N+4*N)
    integer :: iq(1), iwork(8*N), info_rf, info_mfi

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    D0 = 2.0_wp
    E0 = 1.0_wp

    ! Reference with singular vectors
    D = D0
    E = E0
    U_rf = 0.0_wp
    VT_rf = 0.0_wp
    call sbdsdc('U', 'I', N, D, E, U_rf, N, VT_rf, N, q, iq, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 sbdsdc failed")
    D_rf = D

    ! mfi full form
    D = D0
    E = E0
    U = 0.0_wp
    VT = 0.0_wp
    call mfi_bdsdc(D, E, u=U, vt=VT, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(D - D_rf) <= tol * max(1.0_wp, maxval(abs(D_rf)))) .and. &
        all(abs(abs(U) - abs(U_rf)) <= tol * max(1.0_wp, maxval(abs(U_rf)))) .and. &
        all(abs(abs(VT) - abs(VT_rf)) <= tol * max(1.0_wp, maxval(abs(VT_rf)))), &
        "different results for mfi_bdsdc")

    ! Reference for singular values only
    D = D0
    E = E0
    call sbdsdc('U', 'N', N, D, E, q, 1, q, 1, q, iq, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 sbdsdc failed (compq = 'N')")
    D_rf = D

    ! mfi short form
    D = D0
    E = E0
    call mfi_sbdsdc(D, E, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(D - D_rf) <= tol * max(1.0_wp, maxval(abs(D_rf)))), &
        "different results for mfi_sbdsdc (compq = 'N')")

    ! Lower triangle
    D = D0
    E = E0
    U_rf = 0.0_wp
    VT_rf = 0.0_wp
    call sbdsdc('L', 'I', N, D, E, U_rf, N, VT_rf, N, q, iq, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 sbdsdc failed (uplo = 'L')")
    D_rf = D
    D = D0
    E = E0
    U = 0.0_wp
    VT = 0.0_wp
    call mfi_bdsdc(D, E, u=U, vt=VT, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(D - D_rf) <= tol * max(1.0_wp, maxval(abs(D_rf)))) .and. &
        all(abs(abs(U) - abs(U_rf)) <= tol * max(1.0_wp, maxval(abs(U_rf)))) .and. &
        all(abs(abs(VT) - abs(VT_rf)) <= tol * max(1.0_wp, maxval(abs(VT_rf)))), &
        "different results for mfi_bdsdc (uplo = 'L')")

    ! U only: VT is computed internally and discarded
    D = D0
    E = E0
    call mfi_bdsdc(D, E, u=U, info=info_mfi)
    call assert(info_mfi == 0, "mfi_bdsdc failed with u only")

    ! Error paths
    D = D0
    call mfi_bdsdc(D, E(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short e not rejected by mfi_bdsdc")

    call mfi_bdsdc(D, E, u=U(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short u not rejected by mfi_bdsdc")

    call mfi_bdsdc(D, E, vt=VT(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short vt not rejected by mfi_bdsdc")

    ! n = 0 quick return
    block
        real(REAL32) :: Dn(0), En(0), Un(1,1)
        integer :: inf0
        Un = 0.0_wp
        call mfi_bdsdc(Dn, En, u=Un, info=inf0)
        call assert(inf0 == 0, "n = 0 failed for mfi_bdsdc")
    end block

    call mfi_bdsdc(D, E, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_bdsdc")

    call mfi_force_cpu()
end subroutine
subroutine test_dbdsdc_gpu
    use f77_lapack, only: dbdsdc, f77_bdsdc
    use mfi_blas
    use mfi_lapack, only: mfi_bdsdc, mfi_dbdsdc

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 5
    real(REAL64) :: D(N), E(N-1), D0(N), E0(N-1), D_rf(N)
    real(REAL64) :: U(N,N), U_rf(N,N), VT(N,N), VT_rf(N,N), tol
    real(REAL64) :: q(1), work(3*N*N+4*N)
    integer :: iq(1), iwork(8*N), info_rf, info_mfi

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    D0 = 2.0_wp
    E0 = 1.0_wp

    ! Reference with singular vectors
    D = D0
    E = E0
    U_rf = 0.0_wp
    VT_rf = 0.0_wp
    call dbdsdc('U', 'I', N, D, E, U_rf, N, VT_rf, N, q, iq, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 dbdsdc failed")
    D_rf = D

    ! mfi full form
    D = D0
    E = E0
    U = 0.0_wp
    VT = 0.0_wp
    call mfi_bdsdc(D, E, u=U, vt=VT, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(D - D_rf) <= tol * max(1.0_wp, maxval(abs(D_rf)))) .and. &
        all(abs(abs(U) - abs(U_rf)) <= tol * max(1.0_wp, maxval(abs(U_rf)))) .and. &
        all(abs(abs(VT) - abs(VT_rf)) <= tol * max(1.0_wp, maxval(abs(VT_rf)))), &
        "different results for mfi_bdsdc")

    ! Reference for singular values only
    D = D0
    E = E0
    call dbdsdc('U', 'N', N, D, E, q, 1, q, 1, q, iq, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 dbdsdc failed (compq = 'N')")
    D_rf = D

    ! mfi short form
    D = D0
    E = E0
    call mfi_dbdsdc(D, E, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(D - D_rf) <= tol * max(1.0_wp, maxval(abs(D_rf)))), &
        "different results for mfi_dbdsdc (compq = 'N')")

    ! Lower triangle
    D = D0
    E = E0
    U_rf = 0.0_wp
    VT_rf = 0.0_wp
    call dbdsdc('L', 'I', N, D, E, U_rf, N, VT_rf, N, q, iq, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 dbdsdc failed (uplo = 'L')")
    D_rf = D
    D = D0
    E = E0
    U = 0.0_wp
    VT = 0.0_wp
    call mfi_bdsdc(D, E, u=U, vt=VT, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(D - D_rf) <= tol * max(1.0_wp, maxval(abs(D_rf)))) .and. &
        all(abs(abs(U) - abs(U_rf)) <= tol * max(1.0_wp, maxval(abs(U_rf)))) .and. &
        all(abs(abs(VT) - abs(VT_rf)) <= tol * max(1.0_wp, maxval(abs(VT_rf)))), &
        "different results for mfi_bdsdc (uplo = 'L')")

    ! U only: VT is computed internally and discarded
    D = D0
    E = E0
    call mfi_bdsdc(D, E, u=U, info=info_mfi)
    call assert(info_mfi == 0, "mfi_bdsdc failed with u only")

    ! Error paths
    D = D0
    call mfi_bdsdc(D, E(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short e not rejected by mfi_bdsdc")

    call mfi_bdsdc(D, E, u=U(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short u not rejected by mfi_bdsdc")

    call mfi_bdsdc(D, E, vt=VT(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short vt not rejected by mfi_bdsdc")

    ! n = 0 quick return
    block
        real(REAL64) :: Dn(0), En(0), Un(1,1)
        integer :: inf0
        Un = 0.0_wp
        call mfi_bdsdc(Dn, En, u=Un, info=inf0)
        call assert(inf0 == 0, "n = 0 failed for mfi_bdsdc")
    end block

    call mfi_bdsdc(D, E, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_bdsdc")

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


