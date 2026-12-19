  program test_bdsqr_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sbdsqr, dbdsqr, cbdsqr, zbdsqr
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
 call test_sbdsqr_gpu 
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
        "testing [31ms[0m mfi_bdsqr ([32mGPU[0m) against [31msbdsqr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dbdsqr_gpu 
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
        "testing [32md[0m mfi_bdsqr ([32mGPU[0m) against [32mdbdsqr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cbdsqr_gpu 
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
        "testing [34mc[0m mfi_bdsqr ([32mGPU[0m) against [34mcbdsqr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zbdsqr_gpu 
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
        "testing [33mz[0m mfi_bdsqr ([32mGPU[0m) against [33mzbdsqr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sbdsqr_gpu
    use f77_lapack, only: sbdsqr, f77_bdsqr
    use mfi_blas
    use mfi_lapack, only: mfi_bdsqr, mfi_sbdsqr

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NCVT = 2, NRU = 3, NCC = 2
    real(REAL32) :: D(N), E(N-1), D0(N), E0(N-1), D_rf(N), E_rf(N-1)
    real(REAL32) :: VT(N,NCVT), VT0(N,NCVT), VT_rf(N,NCVT)
    real(REAL32) :: U(NRU,N), U0(NRU,N), U_rf(NRU,N)
    real(REAL32) :: C(N,NCC), C0(N,NCC), C_rf(N,NCC)
    real(REAL32) :: work(4*N), tol
    integer :: info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    D0 = [4.0_wp, 3.0_wp, 2.0_wp, 1.0_wp]
    E0 = 1.0_wp
    do j = 1, NCVT
        do i = 1, N
            VT0(i,j) = real(i + 2*j, wp)
        end do
    end do
    do j = 1, N
        do i = 1, NRU
            U0(i,j) = real(i - j, wp)
        end do
    end do
    do j = 1, NCC
        do i = 1, N
            C0(i,j) = real(3*i - j, wp)
        end do
    end do

    ! Reference
    D = D0
    E = E0
    VT = VT0
    U = U0
    C = C0
    call sbdsqr('U', N, NCVT, NRU, NCC, D, E, VT, N, U, NRU, C, N, work, info_rf)
    call assert(info_rf == 0, "f77 sbdsqr failed")
    D_rf = D
    E_rf = E
    VT_rf = VT
    U_rf = U
    C_rf = C

    ! mfi wrapper
    D = D0
    E = E0
    VT = VT0
    U = U0
    C = C0
    call mfi_bdsqr(D, E, VT, u=U, c=C, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(D - D_rf) <= tol * max(1.0_wp, maxval(abs(D_rf)))) .and. &
        all(abs(E - E_rf) <= tol * max(1.0_wp, maxval(abs(E_rf)))) .and. &
        all(abs(VT - VT_rf) <= tol * max(1.0_wp, maxval(abs(VT_rf)))) .and. &
        all(abs(U - U_rf) <= tol * max(1.0_wp, maxval(abs(U_rf)))) .and. &
        all(abs(C - C_rf) <= tol * max(1.0_wp, maxval(abs(C_rf)))), &
        "different results for mfi_bdsqr")

    ! mfi short form: singular values only
    D = D0
    E = E0
    call mfi_sbdsqr(D, E, VT(:,1:0), info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(D - D_rf) <= tol * max(1.0_wp, maxval(abs(D_rf)))), &
        "different results for mfi_sbdsqr (no vectors)")

    ! Lower triangle
    D = D0
    E = E0
    VT = VT0
    U = U0
    C = C0
    call sbdsqr('L', N, NCVT, NRU, NCC, D, E, VT, N, U, NRU, C, N, work, info_rf)
    call assert(info_rf == 0, "f77 sbdsqr failed (uplo = 'L')")
    D_rf = D
    VT_rf = VT
    D = D0
    E = E0
    VT = VT0
    U = U0
    C = C0
    call mfi_bdsqr(D, E, VT, uplo='L', u=U, c=C, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(D - D_rf) <= tol * max(1.0_wp, maxval(abs(D_rf)))) .and. &
        all(abs(VT - VT_rf) <= tol * max(1.0_wp, maxval(abs(VT_rf)))), &
        "different results for mfi_bdsqr (uplo = 'L')")

    ! Error paths
    D = D0
    call mfi_bdsqr(D, E(1:1), VT, info=info_mfi)
    call assert(info_mfi == -1001, "short e not rejected by mfi_bdsqr")

    call mfi_bdsqr(D, E, VT(1:1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short vt not rejected by mfi_bdsqr")

    call mfi_bdsqr(D, E, VT, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_bdsqr")

    call mfi_bdsqr(D, E, VT, u=U(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short u not rejected by mfi_bdsqr")

    call mfi_bdsqr(D, E, VT, c=C(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short c not rejected by mfi_bdsqr")

    ! n = 0 quick return
    block
        real(wp) :: Dn(0), En(0), VTn(1,1)
        integer :: inf0
        VTn = 0.0_wp
        call mfi_bdsqr(Dn, En, VTn, info=inf0)
        call assert(inf0 == 0, "n = 0 failed for mfi_bdsqr")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dbdsqr_gpu
    use f77_lapack, only: dbdsqr, f77_bdsqr
    use mfi_blas
    use mfi_lapack, only: mfi_bdsqr, mfi_dbdsqr

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NCVT = 2, NRU = 3, NCC = 2
    real(REAL64) :: D(N), E(N-1), D0(N), E0(N-1), D_rf(N), E_rf(N-1)
    real(REAL64) :: VT(N,NCVT), VT0(N,NCVT), VT_rf(N,NCVT)
    real(REAL64) :: U(NRU,N), U0(NRU,N), U_rf(NRU,N)
    real(REAL64) :: C(N,NCC), C0(N,NCC), C_rf(N,NCC)
    real(REAL64) :: work(4*N), tol
    integer :: info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    D0 = [4.0_wp, 3.0_wp, 2.0_wp, 1.0_wp]
    E0 = 1.0_wp
    do j = 1, NCVT
        do i = 1, N
            VT0(i,j) = real(i + 2*j, wp)
        end do
    end do
    do j = 1, N
        do i = 1, NRU
            U0(i,j) = real(i - j, wp)
        end do
    end do
    do j = 1, NCC
        do i = 1, N
            C0(i,j) = real(3*i - j, wp)
        end do
    end do

    ! Reference
    D = D0
    E = E0
    VT = VT0
    U = U0
    C = C0
    call dbdsqr('U', N, NCVT, NRU, NCC, D, E, VT, N, U, NRU, C, N, work, info_rf)
    call assert(info_rf == 0, "f77 dbdsqr failed")
    D_rf = D
    E_rf = E
    VT_rf = VT
    U_rf = U
    C_rf = C

    ! mfi wrapper
    D = D0
    E = E0
    VT = VT0
    U = U0
    C = C0
    call mfi_bdsqr(D, E, VT, u=U, c=C, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(D - D_rf) <= tol * max(1.0_wp, maxval(abs(D_rf)))) .and. &
        all(abs(E - E_rf) <= tol * max(1.0_wp, maxval(abs(E_rf)))) .and. &
        all(abs(VT - VT_rf) <= tol * max(1.0_wp, maxval(abs(VT_rf)))) .and. &
        all(abs(U - U_rf) <= tol * max(1.0_wp, maxval(abs(U_rf)))) .and. &
        all(abs(C - C_rf) <= tol * max(1.0_wp, maxval(abs(C_rf)))), &
        "different results for mfi_bdsqr")

    ! mfi short form: singular values only
    D = D0
    E = E0
    call mfi_dbdsqr(D, E, VT(:,1:0), info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(D - D_rf) <= tol * max(1.0_wp, maxval(abs(D_rf)))), &
        "different results for mfi_dbdsqr (no vectors)")

    ! Lower triangle
    D = D0
    E = E0
    VT = VT0
    U = U0
    C = C0
    call dbdsqr('L', N, NCVT, NRU, NCC, D, E, VT, N, U, NRU, C, N, work, info_rf)
    call assert(info_rf == 0, "f77 dbdsqr failed (uplo = 'L')")
    D_rf = D
    VT_rf = VT
    D = D0
    E = E0
    VT = VT0
    U = U0
    C = C0
    call mfi_bdsqr(D, E, VT, uplo='L', u=U, c=C, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(D - D_rf) <= tol * max(1.0_wp, maxval(abs(D_rf)))) .and. &
        all(abs(VT - VT_rf) <= tol * max(1.0_wp, maxval(abs(VT_rf)))), &
        "different results for mfi_bdsqr (uplo = 'L')")

    ! Error paths
    D = D0
    call mfi_bdsqr(D, E(1:1), VT, info=info_mfi)
    call assert(info_mfi == -1001, "short e not rejected by mfi_bdsqr")

    call mfi_bdsqr(D, E, VT(1:1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short vt not rejected by mfi_bdsqr")

    call mfi_bdsqr(D, E, VT, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_bdsqr")

    call mfi_bdsqr(D, E, VT, u=U(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short u not rejected by mfi_bdsqr")

    call mfi_bdsqr(D, E, VT, c=C(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short c not rejected by mfi_bdsqr")

    ! n = 0 quick return
    block
        real(wp) :: Dn(0), En(0), VTn(1,1)
        integer :: inf0
        VTn = 0.0_wp
        call mfi_bdsqr(Dn, En, VTn, info=inf0)
        call assert(inf0 == 0, "n = 0 failed for mfi_bdsqr")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_cbdsqr_gpu
    use f77_lapack, only: cbdsqr, f77_bdsqr
    use mfi_blas
    use mfi_lapack, only: mfi_bdsqr, mfi_cbdsqr

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NCVT = 2, NRU = 3, NCC = 2
    real(REAL32) :: D(N), E(N-1), D0(N), E0(N-1), D_rf(N), E_rf(N-1)
    complex(REAL32) :: VT(N,NCVT), VT0(N,NCVT), VT_rf(N,NCVT)
    complex(REAL32) :: U(NRU,N), U0(NRU,N), U_rf(NRU,N)
    complex(REAL32) :: C(N,NCC), C0(N,NCC), C_rf(N,NCC)
    real(REAL32) :: work(4*N), tol
    integer :: info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    D0 = [4.0_wp, 3.0_wp, 2.0_wp, 1.0_wp]
    E0 = 1.0_wp
    do j = 1, NCVT
        do i = 1, N
            VT0(i,j) = real(i + 2*j, wp)
        end do
    end do
    do j = 1, N
        do i = 1, NRU
            U0(i,j) = real(i - j, wp)
        end do
    end do
    do j = 1, NCC
        do i = 1, N
            C0(i,j) = real(3*i - j, wp)
        end do
    end do

    ! Reference
    D = D0
    E = E0
    VT = VT0
    U = U0
    C = C0
    call cbdsqr('U', N, NCVT, NRU, NCC, D, E, VT, N, U, NRU, C, N, work, info_rf)
    call assert(info_rf == 0, "f77 cbdsqr failed")
    D_rf = D
    E_rf = E
    VT_rf = VT
    U_rf = U
    C_rf = C

    ! mfi wrapper
    D = D0
    E = E0
    VT = VT0
    U = U0
    C = C0
    call mfi_bdsqr(D, E, VT, u=U, c=C, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(D - D_rf) <= tol * max(1.0_wp, maxval(abs(D_rf)))) .and. &
        all(abs(E - E_rf) <= tol * max(1.0_wp, maxval(abs(E_rf)))) .and. &
        all(abs(VT - VT_rf) <= tol * max(1.0_wp, maxval(abs(VT_rf)))) .and. &
        all(abs(U - U_rf) <= tol * max(1.0_wp, maxval(abs(U_rf)))) .and. &
        all(abs(C - C_rf) <= tol * max(1.0_wp, maxval(abs(C_rf)))), &
        "different results for mfi_bdsqr")

    ! mfi short form: singular values only
    D = D0
    E = E0
    call mfi_cbdsqr(D, E, VT(:,1:0), info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(D - D_rf) <= tol * max(1.0_wp, maxval(abs(D_rf)))), &
        "different results for mfi_cbdsqr (no vectors)")

    ! Lower triangle
    D = D0
    E = E0
    VT = VT0
    U = U0
    C = C0
    call cbdsqr('L', N, NCVT, NRU, NCC, D, E, VT, N, U, NRU, C, N, work, info_rf)
    call assert(info_rf == 0, "f77 cbdsqr failed (uplo = 'L')")
    D_rf = D
    VT_rf = VT
    D = D0
    E = E0
    VT = VT0
    U = U0
    C = C0
    call mfi_bdsqr(D, E, VT, uplo='L', u=U, c=C, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(D - D_rf) <= tol * max(1.0_wp, maxval(abs(D_rf)))) .and. &
        all(abs(VT - VT_rf) <= tol * max(1.0_wp, maxval(abs(VT_rf)))), &
        "different results for mfi_bdsqr (uplo = 'L')")

    ! Error paths
    D = D0
    call mfi_bdsqr(D, E(1:1), VT, info=info_mfi)
    call assert(info_mfi == -1001, "short e not rejected by mfi_bdsqr")

    call mfi_bdsqr(D, E, VT(1:1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short vt not rejected by mfi_bdsqr")

    call mfi_bdsqr(D, E, VT, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_bdsqr")

    call mfi_bdsqr(D, E, VT, u=U(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short u not rejected by mfi_bdsqr")

    call mfi_bdsqr(D, E, VT, c=C(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short c not rejected by mfi_bdsqr")

    ! n = 0 quick return
    block
        real(wp) :: Dn(0), En(0), VTn(1,1)
        integer :: inf0
        VTn = 0.0_wp
        call mfi_bdsqr(Dn, En, VTn, info=inf0)
        call assert(inf0 == 0, "n = 0 failed for mfi_bdsqr")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zbdsqr_gpu
    use f77_lapack, only: zbdsqr, f77_bdsqr
    use mfi_blas
    use mfi_lapack, only: mfi_bdsqr, mfi_zbdsqr

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NCVT = 2, NRU = 3, NCC = 2
    real(REAL64) :: D(N), E(N-1), D0(N), E0(N-1), D_rf(N), E_rf(N-1)
    complex(REAL64) :: VT(N,NCVT), VT0(N,NCVT), VT_rf(N,NCVT)
    complex(REAL64) :: U(NRU,N), U0(NRU,N), U_rf(NRU,N)
    complex(REAL64) :: C(N,NCC), C0(N,NCC), C_rf(N,NCC)
    real(REAL64) :: work(4*N), tol
    integer :: info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    D0 = [4.0_wp, 3.0_wp, 2.0_wp, 1.0_wp]
    E0 = 1.0_wp
    do j = 1, NCVT
        do i = 1, N
            VT0(i,j) = real(i + 2*j, wp)
        end do
    end do
    do j = 1, N
        do i = 1, NRU
            U0(i,j) = real(i - j, wp)
        end do
    end do
    do j = 1, NCC
        do i = 1, N
            C0(i,j) = real(3*i - j, wp)
        end do
    end do

    ! Reference
    D = D0
    E = E0
    VT = VT0
    U = U0
    C = C0
    call zbdsqr('U', N, NCVT, NRU, NCC, D, E, VT, N, U, NRU, C, N, work, info_rf)
    call assert(info_rf == 0, "f77 zbdsqr failed")
    D_rf = D
    E_rf = E
    VT_rf = VT
    U_rf = U
    C_rf = C

    ! mfi wrapper
    D = D0
    E = E0
    VT = VT0
    U = U0
    C = C0
    call mfi_bdsqr(D, E, VT, u=U, c=C, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(D - D_rf) <= tol * max(1.0_wp, maxval(abs(D_rf)))) .and. &
        all(abs(E - E_rf) <= tol * max(1.0_wp, maxval(abs(E_rf)))) .and. &
        all(abs(VT - VT_rf) <= tol * max(1.0_wp, maxval(abs(VT_rf)))) .and. &
        all(abs(U - U_rf) <= tol * max(1.0_wp, maxval(abs(U_rf)))) .and. &
        all(abs(C - C_rf) <= tol * max(1.0_wp, maxval(abs(C_rf)))), &
        "different results for mfi_bdsqr")

    ! mfi short form: singular values only
    D = D0
    E = E0
    call mfi_zbdsqr(D, E, VT(:,1:0), info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(D - D_rf) <= tol * max(1.0_wp, maxval(abs(D_rf)))), &
        "different results for mfi_zbdsqr (no vectors)")

    ! Lower triangle
    D = D0
    E = E0
    VT = VT0
    U = U0
    C = C0
    call zbdsqr('L', N, NCVT, NRU, NCC, D, E, VT, N, U, NRU, C, N, work, info_rf)
    call assert(info_rf == 0, "f77 zbdsqr failed (uplo = 'L')")
    D_rf = D
    VT_rf = VT
    D = D0
    E = E0
    VT = VT0
    U = U0
    C = C0
    call mfi_bdsqr(D, E, VT, uplo='L', u=U, c=C, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(D - D_rf) <= tol * max(1.0_wp, maxval(abs(D_rf)))) .and. &
        all(abs(VT - VT_rf) <= tol * max(1.0_wp, maxval(abs(VT_rf)))), &
        "different results for mfi_bdsqr (uplo = 'L')")

    ! Error paths
    D = D0
    call mfi_bdsqr(D, E(1:1), VT, info=info_mfi)
    call assert(info_mfi == -1001, "short e not rejected by mfi_bdsqr")

    call mfi_bdsqr(D, E, VT(1:1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short vt not rejected by mfi_bdsqr")

    call mfi_bdsqr(D, E, VT, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_bdsqr")

    call mfi_bdsqr(D, E, VT, u=U(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short u not rejected by mfi_bdsqr")

    call mfi_bdsqr(D, E, VT, c=C(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short c not rejected by mfi_bdsqr")

    ! n = 0 quick return
    block
        real(wp) :: Dn(0), En(0), VTn(1,1)
        integer :: inf0
        VTn = 0.0_wp
        call mfi_bdsqr(Dn, En, VTn, info=inf0)
        call assert(inf0 == 0, "n = 0 failed for mfi_bdsqr")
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


