  program test_gesvdx_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sgesvdx, dgesvdx, cgesvdx, zgesvdx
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
 call test_sgesvdx_gpu 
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
        "testing [31ms[0m mfi_gesvdx ([32mGPU[0m) against [31msgesvdx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dgesvdx_gpu 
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
        "testing [32md[0m mfi_gesvdx ([32mGPU[0m) against [32mdgesvdx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cgesvdx_gpu 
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
        "testing [34mc[0m mfi_gesvdx ([32mGPU[0m) against [34mcgesvdx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zgesvdx_gpu 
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
        "testing [33mz[0m mfi_gesvdx ([32mGPU[0m) against [33mzgesvdx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sgesvdx_gpu
    use f77_lapack, only: sgesvdx, f77_gesvdx
    use mfi_blas
    use mfi_lapack, only: mfi_gesvdx, mfi_sgesvdx

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 5, N = 3, MINMN = 3
    real(REAL32) :: A(M,N), A0(M,N)
    real(REAL32) :: U(M,M), U_rf(M,M), VT(N,N), VT_rf(N,N)
    real(REAL32) :: S(MINMN), S_rf(MINMN), tol
    real(REAL32), allocatable :: work(:)
    real(REAL32), allocatable :: rwork(:)
    integer, allocatable :: iwork(:)
    integer :: NS_rf, NS_mfi, info_rf, info_mfi, lwork, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! General diagonally dominant 5x3 matrix
    A = 0.0_wp
    do i = 1, MINMN
        A(i,i) = 10.0_wp + i
        if (i < N) A(i,i+1) = 1.0_wp
        if (i < M) A(i+1,i) = 2.0_wp
    end do
    A0 = A

    ! Workspace query
    allocate(work(1))
    allocate(rwork(17*MINMN*MINMN))
    allocate(iwork(12*MINMN))
    lwork = -1
    call sgesvdx('V', 'V', 'A', M, N, A, M, 0.0_wp, 0.0_wp, 0, 0, NS_rf, S_rf, &
                 U_rf, M, VT_rf, N, work, lwork, iwork, info_rf)
    call assert(info_rf == 0, "workspace query failed for sgesvdx")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))

    ! Reference: all singular values and vectors
    A = A0
    U_rf = 0.0_wp
    VT_rf = 0.0_wp
    call sgesvdx('V', 'V', 'A', M, N, A, M, 0.0_wp, 0.0_wp, 0, 0, NS_rf, S_rf, &
                 U_rf, M, VT_rf, N, work, lwork, iwork, info_rf)
    call assert(info_rf == 0 .and. NS_rf == MINMN, "f77 sgesvdx failed")

    ! mfi short form (singular values only)
    A = A0
    S = 0.0_wp
    call mfi_sgesvdx(A, S, ns=NS_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. NS_mfi == NS_rf .and. &
        all(abs(S - S_rf) <= tol * max(1.0_wp, maxval(abs(S_rf)))), &
        "different results for mfi_sgesvdx")

    ! mfi full form: singular values and both vector sets
    A = A0
    S = 0.0_wp
    U = 0.0_wp
    VT = 0.0_wp
    call mfi_gesvdx(A, S, u=U, vt=VT, ns=NS_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. NS_mfi == NS_rf .and. &
        all(abs(S - S_rf) <= tol * max(1.0_wp, maxval(abs(S_rf)))) .and. &
        all(abs(abs(U) - abs(U_rf)) <= tol * max(1.0_wp, maxval(abs(U_rf)))) .and. &
        all(abs(abs(VT) - abs(VT_rf)) <= tol * max(1.0_wp, maxval(abs(VT_rf)))), &
        "different results for mfi_gesvdx (u, vt)")

    ! range = 'I': singular values 2 through 3
    A = A0
    U_rf = 0.0_wp
    VT_rf = 0.0_wp
    call sgesvdx('V', 'V', 'I', M, N, A, M, 0.0_wp, 0.0_wp, 2, 3, NS_rf, S_rf, &
                 U_rf, M, VT_rf, N, work, lwork, iwork, info_rf)
    call assert(info_rf == 0 .and. NS_rf == 2, "f77 sgesvdx failed (range = 'I')")
    A = A0
    S = 0.0_wp
    U = 0.0_wp
    VT = 0.0_wp
    call mfi_gesvdx(A, S, u=U, vt=VT, il=2, iu=3, ns=NS_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. NS_mfi == NS_rf .and. &
        all(abs(S(1:NS_rf) - S_rf(1:NS_rf)) <= tol * max(1.0_wp, maxval(abs(S_rf(1:NS_rf))))) .and. &
        all(abs(abs(U(:,1:NS_rf)) - abs(U_rf(:,1:NS_rf))) <= tol * max(1.0_wp, maxval(abs(U_rf)))) .and. &
        all(abs(abs(VT(1:NS_rf,:)) - abs(VT_rf(1:NS_rf,:))) <= tol * max(1.0_wp, maxval(abs(VT_rf)))), &
        "different results for mfi_gesvdx (range = 'I')")

    ! range = 'V': interval (0.0, 20.0]
    A = A0
    U_rf = 0.0_wp
    VT_rf = 0.0_wp
    call sgesvdx('V', 'V', 'V', M, N, A, M, 0.0_wp, 20.0_wp, 0, 0, NS_rf, S_rf, &
                 U_rf, M, VT_rf, N, work, lwork, iwork, info_rf)
    call assert(info_rf == 0 .and. NS_rf > 0, "f77 sgesvdx failed (range = 'V')")
    A = A0
    S = 0.0_wp
    U = 0.0_wp
    VT = 0.0_wp
    call mfi_gesvdx(A, S, vl=0.0_wp, vu=20.0_wp, u=U, vt=VT, ns=NS_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. NS_mfi == NS_rf .and. &
        all(abs(S(1:NS_rf) - S_rf(1:NS_rf)) <= tol * max(1.0_wp, maxval(abs(S_rf(1:NS_rf))))) .and. &
        all(abs(abs(U(:,1:NS_rf)) - abs(U_rf(:,1:NS_rf))) <= tol * max(1.0_wp, maxval(abs(U_rf)))) .and. &
        all(abs(abs(VT(1:NS_rf,:)) - abs(VT_rf(1:NS_rf,:))) <= tol * max(1.0_wp, maxval(abs(VT_rf)))), &
        "different results for mfi_gesvdx (range = 'V')")

    ! Error paths
    A = A0
    call mfi_gesvdx(A, S, vl=0.5_wp, il=1, info=info_mfi)
    call assert(info_mfi == -1001, "mixed range bounds not rejected by mfi_gesvdx")

    call mfi_gesvdx(A, S(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short s not rejected by mfi_gesvdx")

    call mfi_gesvdx(A, S, u=U(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short u not rejected by mfi_gesvdx")

    call mfi_gesvdx(A, S, u=U, vt=VT(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short vt not rejected by mfi_gesvdx")

    NS_mfi = -1
    call mfi_gesvdx(A, S, il=0, iu=MINMN, ns=NS_mfi, info=info_mfi)
    call assert(info_mfi < 0 .and. NS_mfi == 0, &
        "ns not reset for LAPACK argument error in mfi_gesvdx")

    deallocate(work)
    deallocate(rwork)
    deallocate(iwork)

    call mfi_force_cpu()
end subroutine
subroutine test_dgesvdx_gpu
    use f77_lapack, only: dgesvdx, f77_gesvdx
    use mfi_blas
    use mfi_lapack, only: mfi_gesvdx, mfi_dgesvdx

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 5, N = 3, MINMN = 3
    real(REAL64) :: A(M,N), A0(M,N)
    real(REAL64) :: U(M,M), U_rf(M,M), VT(N,N), VT_rf(N,N)
    real(REAL64) :: S(MINMN), S_rf(MINMN), tol
    real(REAL64), allocatable :: work(:)
    real(REAL64), allocatable :: rwork(:)
    integer, allocatable :: iwork(:)
    integer :: NS_rf, NS_mfi, info_rf, info_mfi, lwork, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! General diagonally dominant 5x3 matrix
    A = 0.0_wp
    do i = 1, MINMN
        A(i,i) = 10.0_wp + i
        if (i < N) A(i,i+1) = 1.0_wp
        if (i < M) A(i+1,i) = 2.0_wp
    end do
    A0 = A

    ! Workspace query
    allocate(work(1))
    allocate(rwork(17*MINMN*MINMN))
    allocate(iwork(12*MINMN))
    lwork = -1
    call dgesvdx('V', 'V', 'A', M, N, A, M, 0.0_wp, 0.0_wp, 0, 0, NS_rf, S_rf, &
                 U_rf, M, VT_rf, N, work, lwork, iwork, info_rf)
    call assert(info_rf == 0, "workspace query failed for dgesvdx")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))

    ! Reference: all singular values and vectors
    A = A0
    U_rf = 0.0_wp
    VT_rf = 0.0_wp
    call dgesvdx('V', 'V', 'A', M, N, A, M, 0.0_wp, 0.0_wp, 0, 0, NS_rf, S_rf, &
                 U_rf, M, VT_rf, N, work, lwork, iwork, info_rf)
    call assert(info_rf == 0 .and. NS_rf == MINMN, "f77 dgesvdx failed")

    ! mfi short form (singular values only)
    A = A0
    S = 0.0_wp
    call mfi_dgesvdx(A, S, ns=NS_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. NS_mfi == NS_rf .and. &
        all(abs(S - S_rf) <= tol * max(1.0_wp, maxval(abs(S_rf)))), &
        "different results for mfi_dgesvdx")

    ! mfi full form: singular values and both vector sets
    A = A0
    S = 0.0_wp
    U = 0.0_wp
    VT = 0.0_wp
    call mfi_gesvdx(A, S, u=U, vt=VT, ns=NS_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. NS_mfi == NS_rf .and. &
        all(abs(S - S_rf) <= tol * max(1.0_wp, maxval(abs(S_rf)))) .and. &
        all(abs(abs(U) - abs(U_rf)) <= tol * max(1.0_wp, maxval(abs(U_rf)))) .and. &
        all(abs(abs(VT) - abs(VT_rf)) <= tol * max(1.0_wp, maxval(abs(VT_rf)))), &
        "different results for mfi_gesvdx (u, vt)")

    ! range = 'I': singular values 2 through 3
    A = A0
    U_rf = 0.0_wp
    VT_rf = 0.0_wp
    call dgesvdx('V', 'V', 'I', M, N, A, M, 0.0_wp, 0.0_wp, 2, 3, NS_rf, S_rf, &
                 U_rf, M, VT_rf, N, work, lwork, iwork, info_rf)
    call assert(info_rf == 0 .and. NS_rf == 2, "f77 dgesvdx failed (range = 'I')")
    A = A0
    S = 0.0_wp
    U = 0.0_wp
    VT = 0.0_wp
    call mfi_gesvdx(A, S, u=U, vt=VT, il=2, iu=3, ns=NS_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. NS_mfi == NS_rf .and. &
        all(abs(S(1:NS_rf) - S_rf(1:NS_rf)) <= tol * max(1.0_wp, maxval(abs(S_rf(1:NS_rf))))) .and. &
        all(abs(abs(U(:,1:NS_rf)) - abs(U_rf(:,1:NS_rf))) <= tol * max(1.0_wp, maxval(abs(U_rf)))) .and. &
        all(abs(abs(VT(1:NS_rf,:)) - abs(VT_rf(1:NS_rf,:))) <= tol * max(1.0_wp, maxval(abs(VT_rf)))), &
        "different results for mfi_gesvdx (range = 'I')")

    ! range = 'V': interval (0.0, 20.0]
    A = A0
    U_rf = 0.0_wp
    VT_rf = 0.0_wp
    call dgesvdx('V', 'V', 'V', M, N, A, M, 0.0_wp, 20.0_wp, 0, 0, NS_rf, S_rf, &
                 U_rf, M, VT_rf, N, work, lwork, iwork, info_rf)
    call assert(info_rf == 0 .and. NS_rf > 0, "f77 dgesvdx failed (range = 'V')")
    A = A0
    S = 0.0_wp
    U = 0.0_wp
    VT = 0.0_wp
    call mfi_gesvdx(A, S, vl=0.0_wp, vu=20.0_wp, u=U, vt=VT, ns=NS_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. NS_mfi == NS_rf .and. &
        all(abs(S(1:NS_rf) - S_rf(1:NS_rf)) <= tol * max(1.0_wp, maxval(abs(S_rf(1:NS_rf))))) .and. &
        all(abs(abs(U(:,1:NS_rf)) - abs(U_rf(:,1:NS_rf))) <= tol * max(1.0_wp, maxval(abs(U_rf)))) .and. &
        all(abs(abs(VT(1:NS_rf,:)) - abs(VT_rf(1:NS_rf,:))) <= tol * max(1.0_wp, maxval(abs(VT_rf)))), &
        "different results for mfi_gesvdx (range = 'V')")

    ! Error paths
    A = A0
    call mfi_gesvdx(A, S, vl=0.5_wp, il=1, info=info_mfi)
    call assert(info_mfi == -1001, "mixed range bounds not rejected by mfi_gesvdx")

    call mfi_gesvdx(A, S(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short s not rejected by mfi_gesvdx")

    call mfi_gesvdx(A, S, u=U(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short u not rejected by mfi_gesvdx")

    call mfi_gesvdx(A, S, u=U, vt=VT(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short vt not rejected by mfi_gesvdx")

    NS_mfi = -1
    call mfi_gesvdx(A, S, il=0, iu=MINMN, ns=NS_mfi, info=info_mfi)
    call assert(info_mfi < 0 .and. NS_mfi == 0, &
        "ns not reset for LAPACK argument error in mfi_gesvdx")

    deallocate(work)
    deallocate(rwork)
    deallocate(iwork)

    call mfi_force_cpu()
end subroutine
subroutine test_cgesvdx_gpu
    use f77_lapack, only: cgesvdx, f77_gesvdx
    use mfi_blas
    use mfi_lapack, only: mfi_gesvdx, mfi_cgesvdx

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 5, N = 3, MINMN = 3
    complex(REAL32) :: A(M,N), A0(M,N)
    complex(REAL32) :: U(M,M), U_rf(M,M), VT(N,N), VT_rf(N,N)
    real(REAL32) :: S(MINMN), S_rf(MINMN), tol
    complex(REAL32), allocatable :: work(:)
    real(REAL32), allocatable :: rwork(:)
    integer, allocatable :: iwork(:)
    integer :: NS_rf, NS_mfi, info_rf, info_mfi, lwork, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! General diagonally dominant 5x3 matrix
    A = 0.0_wp
    do i = 1, MINMN
        A(i,i) = 10.0_wp + i
        if (i < N) A(i,i+1) = 1.0_wp
        if (i < M) A(i+1,i) = 2.0_wp
    end do
    A(1,2) = cmplx(1.0_wp, 0.5_wp, wp)
    A0 = A

    ! Workspace query
    allocate(work(1))
    allocate(rwork(17*MINMN*MINMN))
    allocate(iwork(12*MINMN))
    lwork = -1
    call cgesvdx('V', 'V', 'A', M, N, A, M, 0.0_wp, 0.0_wp, 0, 0, NS_rf, S_rf, &
                 U_rf, M, VT_rf, N, work, lwork, rwork, iwork, info_rf)
    call assert(info_rf == 0, "workspace query failed for cgesvdx")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))

    ! Reference: all singular values and vectors
    A = A0
    U_rf = 0.0_wp
    VT_rf = 0.0_wp
    call cgesvdx('V', 'V', 'A', M, N, A, M, 0.0_wp, 0.0_wp, 0, 0, NS_rf, S_rf, &
                 U_rf, M, VT_rf, N, work, lwork, rwork, iwork, info_rf)
    call assert(info_rf == 0 .and. NS_rf == MINMN, "f77 cgesvdx failed")

    ! mfi short form (singular values only)
    A = A0
    S = 0.0_wp
    call mfi_cgesvdx(A, S, ns=NS_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. NS_mfi == NS_rf .and. &
        all(abs(S - S_rf) <= tol * max(1.0_wp, maxval(abs(S_rf)))), &
        "different results for mfi_cgesvdx")

    ! mfi full form: singular values and both vector sets
    A = A0
    S = 0.0_wp
    U = 0.0_wp
    VT = 0.0_wp
    call mfi_gesvdx(A, S, u=U, vt=VT, ns=NS_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. NS_mfi == NS_rf .and. &
        all(abs(S - S_rf) <= tol * max(1.0_wp, maxval(abs(S_rf)))) .and. &
        all(abs(abs(U) - abs(U_rf)) <= tol * max(1.0_wp, maxval(abs(U_rf)))) .and. &
        all(abs(abs(VT) - abs(VT_rf)) <= tol * max(1.0_wp, maxval(abs(VT_rf)))), &
        "different results for mfi_gesvdx (u, vt)")

    ! range = 'I': singular values 2 through 3
    A = A0
    U_rf = 0.0_wp
    VT_rf = 0.0_wp
    call cgesvdx('V', 'V', 'I', M, N, A, M, 0.0_wp, 0.0_wp, 2, 3, NS_rf, S_rf, &
                 U_rf, M, VT_rf, N, work, lwork, rwork, iwork, info_rf)
    call assert(info_rf == 0 .and. NS_rf == 2, "f77 cgesvdx failed (range = 'I')")
    A = A0
    S = 0.0_wp
    U = 0.0_wp
    VT = 0.0_wp
    call mfi_gesvdx(A, S, u=U, vt=VT, il=2, iu=3, ns=NS_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. NS_mfi == NS_rf .and. &
        all(abs(S(1:NS_rf) - S_rf(1:NS_rf)) <= tol * max(1.0_wp, maxval(abs(S_rf(1:NS_rf))))) .and. &
        all(abs(abs(U(:,1:NS_rf)) - abs(U_rf(:,1:NS_rf))) <= tol * max(1.0_wp, maxval(abs(U_rf)))) .and. &
        all(abs(abs(VT(1:NS_rf,:)) - abs(VT_rf(1:NS_rf,:))) <= tol * max(1.0_wp, maxval(abs(VT_rf)))), &
        "different results for mfi_gesvdx (range = 'I')")

    ! range = 'V': interval (0.0, 20.0]
    A = A0
    U_rf = 0.0_wp
    VT_rf = 0.0_wp
    call cgesvdx('V', 'V', 'V', M, N, A, M, 0.0_wp, 20.0_wp, 0, 0, NS_rf, S_rf, &
                 U_rf, M, VT_rf, N, work, lwork, rwork, iwork, info_rf)
    call assert(info_rf == 0 .and. NS_rf > 0, "f77 cgesvdx failed (range = 'V')")
    A = A0
    S = 0.0_wp
    U = 0.0_wp
    VT = 0.0_wp
    call mfi_gesvdx(A, S, vl=0.0_wp, vu=20.0_wp, u=U, vt=VT, ns=NS_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. NS_mfi == NS_rf .and. &
        all(abs(S(1:NS_rf) - S_rf(1:NS_rf)) <= tol * max(1.0_wp, maxval(abs(S_rf(1:NS_rf))))) .and. &
        all(abs(abs(U(:,1:NS_rf)) - abs(U_rf(:,1:NS_rf))) <= tol * max(1.0_wp, maxval(abs(U_rf)))) .and. &
        all(abs(abs(VT(1:NS_rf,:)) - abs(VT_rf(1:NS_rf,:))) <= tol * max(1.0_wp, maxval(abs(VT_rf)))), &
        "different results for mfi_gesvdx (range = 'V')")

    ! Error paths
    A = A0
    call mfi_gesvdx(A, S, vl=0.5_wp, il=1, info=info_mfi)
    call assert(info_mfi == -1001, "mixed range bounds not rejected by mfi_gesvdx")

    call mfi_gesvdx(A, S(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short s not rejected by mfi_gesvdx")

    call mfi_gesvdx(A, S, u=U(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short u not rejected by mfi_gesvdx")

    call mfi_gesvdx(A, S, u=U, vt=VT(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short vt not rejected by mfi_gesvdx")

    NS_mfi = -1
    call mfi_gesvdx(A, S, il=0, iu=MINMN, ns=NS_mfi, info=info_mfi)
    call assert(info_mfi < 0 .and. NS_mfi == 0, &
        "ns not reset for LAPACK argument error in mfi_gesvdx")

    deallocate(work)
    deallocate(rwork)
    deallocate(iwork)

    call mfi_force_cpu()
end subroutine
subroutine test_zgesvdx_gpu
    use f77_lapack, only: zgesvdx, f77_gesvdx
    use mfi_blas
    use mfi_lapack, only: mfi_gesvdx, mfi_zgesvdx

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 5, N = 3, MINMN = 3
    complex(REAL64) :: A(M,N), A0(M,N)
    complex(REAL64) :: U(M,M), U_rf(M,M), VT(N,N), VT_rf(N,N)
    real(REAL64) :: S(MINMN), S_rf(MINMN), tol
    complex(REAL64), allocatable :: work(:)
    real(REAL64), allocatable :: rwork(:)
    integer, allocatable :: iwork(:)
    integer :: NS_rf, NS_mfi, info_rf, info_mfi, lwork, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! General diagonally dominant 5x3 matrix
    A = 0.0_wp
    do i = 1, MINMN
        A(i,i) = 10.0_wp + i
        if (i < N) A(i,i+1) = 1.0_wp
        if (i < M) A(i+1,i) = 2.0_wp
    end do
    A(1,2) = cmplx(1.0_wp, 0.5_wp, wp)
    A0 = A

    ! Workspace query
    allocate(work(1))
    allocate(rwork(17*MINMN*MINMN))
    allocate(iwork(12*MINMN))
    lwork = -1
    call zgesvdx('V', 'V', 'A', M, N, A, M, 0.0_wp, 0.0_wp, 0, 0, NS_rf, S_rf, &
                 U_rf, M, VT_rf, N, work, lwork, rwork, iwork, info_rf)
    call assert(info_rf == 0, "workspace query failed for zgesvdx")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))

    ! Reference: all singular values and vectors
    A = A0
    U_rf = 0.0_wp
    VT_rf = 0.0_wp
    call zgesvdx('V', 'V', 'A', M, N, A, M, 0.0_wp, 0.0_wp, 0, 0, NS_rf, S_rf, &
                 U_rf, M, VT_rf, N, work, lwork, rwork, iwork, info_rf)
    call assert(info_rf == 0 .and. NS_rf == MINMN, "f77 zgesvdx failed")

    ! mfi short form (singular values only)
    A = A0
    S = 0.0_wp
    call mfi_zgesvdx(A, S, ns=NS_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. NS_mfi == NS_rf .and. &
        all(abs(S - S_rf) <= tol * max(1.0_wp, maxval(abs(S_rf)))), &
        "different results for mfi_zgesvdx")

    ! mfi full form: singular values and both vector sets
    A = A0
    S = 0.0_wp
    U = 0.0_wp
    VT = 0.0_wp
    call mfi_gesvdx(A, S, u=U, vt=VT, ns=NS_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. NS_mfi == NS_rf .and. &
        all(abs(S - S_rf) <= tol * max(1.0_wp, maxval(abs(S_rf)))) .and. &
        all(abs(abs(U) - abs(U_rf)) <= tol * max(1.0_wp, maxval(abs(U_rf)))) .and. &
        all(abs(abs(VT) - abs(VT_rf)) <= tol * max(1.0_wp, maxval(abs(VT_rf)))), &
        "different results for mfi_gesvdx (u, vt)")

    ! range = 'I': singular values 2 through 3
    A = A0
    U_rf = 0.0_wp
    VT_rf = 0.0_wp
    call zgesvdx('V', 'V', 'I', M, N, A, M, 0.0_wp, 0.0_wp, 2, 3, NS_rf, S_rf, &
                 U_rf, M, VT_rf, N, work, lwork, rwork, iwork, info_rf)
    call assert(info_rf == 0 .and. NS_rf == 2, "f77 zgesvdx failed (range = 'I')")
    A = A0
    S = 0.0_wp
    U = 0.0_wp
    VT = 0.0_wp
    call mfi_gesvdx(A, S, u=U, vt=VT, il=2, iu=3, ns=NS_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. NS_mfi == NS_rf .and. &
        all(abs(S(1:NS_rf) - S_rf(1:NS_rf)) <= tol * max(1.0_wp, maxval(abs(S_rf(1:NS_rf))))) .and. &
        all(abs(abs(U(:,1:NS_rf)) - abs(U_rf(:,1:NS_rf))) <= tol * max(1.0_wp, maxval(abs(U_rf)))) .and. &
        all(abs(abs(VT(1:NS_rf,:)) - abs(VT_rf(1:NS_rf,:))) <= tol * max(1.0_wp, maxval(abs(VT_rf)))), &
        "different results for mfi_gesvdx (range = 'I')")

    ! range = 'V': interval (0.0, 20.0]
    A = A0
    U_rf = 0.0_wp
    VT_rf = 0.0_wp
    call zgesvdx('V', 'V', 'V', M, N, A, M, 0.0_wp, 20.0_wp, 0, 0, NS_rf, S_rf, &
                 U_rf, M, VT_rf, N, work, lwork, rwork, iwork, info_rf)
    call assert(info_rf == 0 .and. NS_rf > 0, "f77 zgesvdx failed (range = 'V')")
    A = A0
    S = 0.0_wp
    U = 0.0_wp
    VT = 0.0_wp
    call mfi_gesvdx(A, S, vl=0.0_wp, vu=20.0_wp, u=U, vt=VT, ns=NS_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. NS_mfi == NS_rf .and. &
        all(abs(S(1:NS_rf) - S_rf(1:NS_rf)) <= tol * max(1.0_wp, maxval(abs(S_rf(1:NS_rf))))) .and. &
        all(abs(abs(U(:,1:NS_rf)) - abs(U_rf(:,1:NS_rf))) <= tol * max(1.0_wp, maxval(abs(U_rf)))) .and. &
        all(abs(abs(VT(1:NS_rf,:)) - abs(VT_rf(1:NS_rf,:))) <= tol * max(1.0_wp, maxval(abs(VT_rf)))), &
        "different results for mfi_gesvdx (range = 'V')")

    ! Error paths
    A = A0
    call mfi_gesvdx(A, S, vl=0.5_wp, il=1, info=info_mfi)
    call assert(info_mfi == -1001, "mixed range bounds not rejected by mfi_gesvdx")

    call mfi_gesvdx(A, S(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short s not rejected by mfi_gesvdx")

    call mfi_gesvdx(A, S, u=U(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short u not rejected by mfi_gesvdx")

    call mfi_gesvdx(A, S, u=U, vt=VT(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short vt not rejected by mfi_gesvdx")

    NS_mfi = -1
    call mfi_gesvdx(A, S, il=0, iu=MINMN, ns=NS_mfi, info=info_mfi)
    call assert(info_mfi < 0 .and. NS_mfi == 0, &
        "ns not reset for LAPACK argument error in mfi_gesvdx")

    deallocate(work)
    deallocate(rwork)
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


