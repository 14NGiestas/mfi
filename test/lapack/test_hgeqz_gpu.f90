  program test_hgeqz_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: shgeqz, dhgeqz, chgeqz, zhgeqz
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
 call test_shgeqz_gpu 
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
        "testing [31ms[0m mfi_hgeqz ([32mGPU[0m) against [31mshgeqz[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dhgeqz_gpu 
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
        "testing [32md[0m mfi_hgeqz ([32mGPU[0m) against [32mdhgeqz[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_chgeqz_gpu 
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
        "testing [34mc[0m mfi_hgeqz ([32mGPU[0m) against [34mchgeqz[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zhgeqz_gpu 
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
        "testing [33mz[0m mfi_hgeqz ([32mGPU[0m) against [33mzhgeqz[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_shgeqz_gpu
    use f77_lapack, only: shgeqz, f77_hgeqz
    use mfi_blas
    use mfi_lapack, only: mfi_hgeqz

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    real(REAL32) :: H(N,N), H_in(N,N), H_rf(N,N), T(N,N), T_in(N,N), T_rf(N,N)
    real(REAL32) :: Q(N,N), Q_rf(N,N), Z(N,N), Z_rf(N,N), Q0(N,N), Z0(N,N)
    real(REAL32) :: ALPHAR(N), ALPHAR_rf(N), ALPHAI(N), ALPHAI_rf(N), BETA(N), BETA_rf(N)
    real(REAL32) :: tol
    real(REAL32), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork, i

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Upper Hessenberg H and upper triangular T
    H = 0.0_wp
    H(1,1) = 1.0_wp
    H(1,2) = 2.0_wp
    H(1,3) = -0.5_wp
    H(1,4) = 0.25_wp
    H(2,1) = 3.0_wp
    H(2,2) = 0.5_wp
    H(2,3) = 1.0_wp
    H(2,4) = -1.0_wp
    H(3,2) = 0.75_wp
    H(3,3) = 2.0_wp
    H(3,4) = 0.5_wp
    H(4,3) = -0.25_wp
    H(4,4) = 1.5_wp
    T = 0.0_wp
    T(1,1) = 1.0_wp
    T(1,2) = 0.5_wp
    T(1,3) = 0.25_wp
    T(1,4) = -0.5_wp
    T(2,2) = 2.0_wp
    T(2,3) = 1.0_wp
    T(2,4) = 0.5_wp
    T(3,3) = 1.5_wp
    T(3,4) = -0.25_wp
    T(4,4) = 0.75_wp

    ! Non-trivial orthogonal bases so COMPQ='V' can be told apart from 'I'
    Q0 = 0.0_wp
    Z0 = 0.0_wp
    do i = 1, N
        Q0(i,i) = 1.0_wp
        Z0(i,i) = 1.0_wp
    end do
    Q0(1,2) = 1.0_wp
    Q0(2,1) = -1.0_wp
    Z0(3,4) = 1.0_wp
    Z0(4,3) = -1.0_wp

    ! Reference: Schur form with both Schur-vector sets
    allocate(work(1))
    H_in = H
    T_in = T
    Q_rf = Q0
    Z_rf = Z0
    lwork = -1
    call shgeqz('S', 'V', 'V', N, 1, N, H_in, N, T_in, N, ALPHAR_rf, ALPHAI_rf, BETA_rf, &
                 Q_rf, N, Z_rf, N, work, lwork, info)
    call assert(info == 0, "workspace query failed for shgeqz")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    H_in = H
    T_in = T
    Q_rf = Q0
    Z_rf = Z0
    call shgeqz('S', 'V', 'V', N, 1, N, H_in, N, T_in, N, ALPHAR_rf, ALPHAI_rf, BETA_rf, &
                 Q_rf, N, Z_rf, N, work, lwork, info)
    info_rf = info
    call assert(info_rf == 0, "f77 shgeqz failed")
    H_rf = H_in
    T_rf = T_in

    ! mfi: Schur form with both Schur-vector sets
    H_in = H
    T_in = T
    Q = Q0
    Z = Z0
    call mfi_hgeqz(H_in, T_in, ALPHAR, ALPHAI, BETA, q=Q, z=Z, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ALPHAR - ALPHAR_rf) <= tol * max(1.0_wp, maxval(abs(ALPHAR_rf)))) .and. &
        all(abs(ALPHAI - ALPHAI_rf) <= tol * max(1.0_wp, maxval(abs(ALPHAI_rf)))) .and. &
        all(abs(BETA - BETA_rf) <= tol * max(1.0_wp, maxval(abs(BETA_rf)))) .and. &
        all(abs(H_in - H_rf) <= tol * max(1.0_wp, maxval(abs(H_rf)))) .and. &
        all(abs(T_in - T_rf) <= tol * max(1.0_wp, maxval(abs(T_rf)))) .and. &
        all(abs(abs(Q) - abs(Q_rf)) <= tol * max(1.0_wp, maxval(abs(Q_rf)))) .and. &
        all(abs(abs(Z) - abs(Z_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_hgeqz")

    ! mfi: eigenvalues only
    H_in = H
    T_in = T
    call mfi_hgeqz(H_in, T_in, ALPHAR, ALPHAI, BETA, job='E', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ALPHAR - ALPHAR_rf) <= tol * max(1.0_wp, maxval(abs(ALPHAR_rf)))) .and. &
        all(abs(ALPHAI - ALPHAI_rf) <= tol * max(1.0_wp, maxval(abs(ALPHAI_rf)))) .and. &
        all(abs(BETA - BETA_rf) <= tol * max(1.0_wp, maxval(abs(BETA_rf)))), &
        "different eigenvalues for mfi_hgeqz (job = 'E')")

    ! Error paths
    H_in = H
    T_in = T
    call mfi_hgeqz(H_in, T_in, ALPHAR(1:N-1), ALPHAI, BETA, info=info_mfi)
    call assert(info_mfi == -1001, "short eigenvalue array not rejected by mfi_hgeqz")

    call mfi_hgeqz(H_in(1:N-1,:), T_in, ALPHAR, ALPHAI, BETA, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(H_in == H) .and. all(T_in == T), &
        "short h not rejected by mfi_hgeqz or matrices modified")

    call mfi_hgeqz(H_in, T_in, ALPHAR, ALPHAI, BETA, q=Q(1:N-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short q not rejected by mfi_hgeqz")

    call mfi_hgeqz(H_in, T_in, ALPHAR, ALPHAI, BETA, z=Z(1:N-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short z not rejected by mfi_hgeqz")

    call mfi_hgeqz(H_in, T_in, ALPHAR, ALPHAI, BETA, ilo=0, info=info_mfi)
    call assert(info_mfi == -1001, "ilo = 0 not rejected by mfi_hgeqz")

    call mfi_hgeqz(H_in, T_in, ALPHAR, ALPHAI, BETA, ihi=N+1, info=info_mfi)
    call assert(info_mfi == -1001, "ihi > n not rejected by mfi_hgeqz")

    call mfi_hgeqz(H_in, T_in, ALPHAR, ALPHAI, BETA, ilo=3, ihi=2, info=info_mfi)
    call assert(info_mfi == -1001, "ilo > ihi not rejected by mfi_hgeqz")

    ! Valid partial range (ilo = 2, ihi = 3) with an isolated 2x2 block
    H = 0.0_wp
    T = 0.0_wp
    H(1,1) = 2.0_wp
    H(1,2) = 0.5_wp
    H(1,3) = -0.25_wp
    H(1,4) = 1.0_wp
    H(2,2) = 1.0_wp
    H(2,3) = 0.75_wp
    H(3,2) = 1.5_wp
    H(3,3) = 0.5_wp
    H(3,4) = -0.5_wp
    H(4,4) = 1.25_wp
    T(1,1) = 1.0_wp
    T(1,2) = 0.25_wp
    T(1,3) = 0.5_wp
    T(1,4) = -0.75_wp
    T(2,2) = 2.0_wp
    T(2,3) = 0.5_wp
    T(3,3) = 1.5_wp
    T(3,4) = 0.25_wp
    T(4,4) = 0.5_wp
    H_in = H
    T_in = T
    Q_rf = Q0
    Z_rf = Z0
    call shgeqz('S', 'V', 'V', N, 2, 3, H_in, N, T_in, N, ALPHAR_rf, ALPHAI_rf, BETA_rf, &
                 Q_rf, N, Z_rf, N, work, lwork, info)
    call assert(info == 0, "f77 shgeqz failed (ilo = 2, ihi = 3)")
    H_rf = H_in
    T_rf = T_in
    H_in = H
    T_in = T
    Q = Q0
    Z = Z0
    call mfi_hgeqz(H_in, T_in, ALPHAR, ALPHAI, BETA, q=Q, z=Z, ilo=2, ihi=3, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(H_in - H_rf) <= tol * max(1.0_wp, maxval(abs(H_rf)))) .and. &
        all(abs(T_in - T_rf) <= tol * max(1.0_wp, maxval(abs(T_rf)))), &
        "different results for mfi_hgeqz (ilo = 2, ihi = 3)")

    call mfi_hgeqz(H(1:0,1:0), T(1:0,1:0), ALPHAR(1:0), ALPHAI(1:0), BETA(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_hgeqz")

    deallocate(work)

    call mfi_force_cpu()
end subroutine
subroutine test_dhgeqz_gpu
    use f77_lapack, only: dhgeqz, f77_hgeqz
    use mfi_blas
    use mfi_lapack, only: mfi_hgeqz

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    real(REAL64) :: H(N,N), H_in(N,N), H_rf(N,N), T(N,N), T_in(N,N), T_rf(N,N)
    real(REAL64) :: Q(N,N), Q_rf(N,N), Z(N,N), Z_rf(N,N), Q0(N,N), Z0(N,N)
    real(REAL64) :: ALPHAR(N), ALPHAR_rf(N), ALPHAI(N), ALPHAI_rf(N), BETA(N), BETA_rf(N)
    real(REAL64) :: tol
    real(REAL64), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork, i

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Upper Hessenberg H and upper triangular T
    H = 0.0_wp
    H(1,1) = 1.0_wp
    H(1,2) = 2.0_wp
    H(1,3) = -0.5_wp
    H(1,4) = 0.25_wp
    H(2,1) = 3.0_wp
    H(2,2) = 0.5_wp
    H(2,3) = 1.0_wp
    H(2,4) = -1.0_wp
    H(3,2) = 0.75_wp
    H(3,3) = 2.0_wp
    H(3,4) = 0.5_wp
    H(4,3) = -0.25_wp
    H(4,4) = 1.5_wp
    T = 0.0_wp
    T(1,1) = 1.0_wp
    T(1,2) = 0.5_wp
    T(1,3) = 0.25_wp
    T(1,4) = -0.5_wp
    T(2,2) = 2.0_wp
    T(2,3) = 1.0_wp
    T(2,4) = 0.5_wp
    T(3,3) = 1.5_wp
    T(3,4) = -0.25_wp
    T(4,4) = 0.75_wp

    ! Non-trivial orthogonal bases so COMPQ='V' can be told apart from 'I'
    Q0 = 0.0_wp
    Z0 = 0.0_wp
    do i = 1, N
        Q0(i,i) = 1.0_wp
        Z0(i,i) = 1.0_wp
    end do
    Q0(1,2) = 1.0_wp
    Q0(2,1) = -1.0_wp
    Z0(3,4) = 1.0_wp
    Z0(4,3) = -1.0_wp

    ! Reference: Schur form with both Schur-vector sets
    allocate(work(1))
    H_in = H
    T_in = T
    Q_rf = Q0
    Z_rf = Z0
    lwork = -1
    call dhgeqz('S', 'V', 'V', N, 1, N, H_in, N, T_in, N, ALPHAR_rf, ALPHAI_rf, BETA_rf, &
                 Q_rf, N, Z_rf, N, work, lwork, info)
    call assert(info == 0, "workspace query failed for dhgeqz")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    H_in = H
    T_in = T
    Q_rf = Q0
    Z_rf = Z0
    call dhgeqz('S', 'V', 'V', N, 1, N, H_in, N, T_in, N, ALPHAR_rf, ALPHAI_rf, BETA_rf, &
                 Q_rf, N, Z_rf, N, work, lwork, info)
    info_rf = info
    call assert(info_rf == 0, "f77 dhgeqz failed")
    H_rf = H_in
    T_rf = T_in

    ! mfi: Schur form with both Schur-vector sets
    H_in = H
    T_in = T
    Q = Q0
    Z = Z0
    call mfi_hgeqz(H_in, T_in, ALPHAR, ALPHAI, BETA, q=Q, z=Z, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ALPHAR - ALPHAR_rf) <= tol * max(1.0_wp, maxval(abs(ALPHAR_rf)))) .and. &
        all(abs(ALPHAI - ALPHAI_rf) <= tol * max(1.0_wp, maxval(abs(ALPHAI_rf)))) .and. &
        all(abs(BETA - BETA_rf) <= tol * max(1.0_wp, maxval(abs(BETA_rf)))) .and. &
        all(abs(H_in - H_rf) <= tol * max(1.0_wp, maxval(abs(H_rf)))) .and. &
        all(abs(T_in - T_rf) <= tol * max(1.0_wp, maxval(abs(T_rf)))) .and. &
        all(abs(abs(Q) - abs(Q_rf)) <= tol * max(1.0_wp, maxval(abs(Q_rf)))) .and. &
        all(abs(abs(Z) - abs(Z_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_hgeqz")

    ! mfi: eigenvalues only
    H_in = H
    T_in = T
    call mfi_hgeqz(H_in, T_in, ALPHAR, ALPHAI, BETA, job='E', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ALPHAR - ALPHAR_rf) <= tol * max(1.0_wp, maxval(abs(ALPHAR_rf)))) .and. &
        all(abs(ALPHAI - ALPHAI_rf) <= tol * max(1.0_wp, maxval(abs(ALPHAI_rf)))) .and. &
        all(abs(BETA - BETA_rf) <= tol * max(1.0_wp, maxval(abs(BETA_rf)))), &
        "different eigenvalues for mfi_hgeqz (job = 'E')")

    ! Error paths
    H_in = H
    T_in = T
    call mfi_hgeqz(H_in, T_in, ALPHAR(1:N-1), ALPHAI, BETA, info=info_mfi)
    call assert(info_mfi == -1001, "short eigenvalue array not rejected by mfi_hgeqz")

    call mfi_hgeqz(H_in(1:N-1,:), T_in, ALPHAR, ALPHAI, BETA, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(H_in == H) .and. all(T_in == T), &
        "short h not rejected by mfi_hgeqz or matrices modified")

    call mfi_hgeqz(H_in, T_in, ALPHAR, ALPHAI, BETA, q=Q(1:N-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short q not rejected by mfi_hgeqz")

    call mfi_hgeqz(H_in, T_in, ALPHAR, ALPHAI, BETA, z=Z(1:N-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short z not rejected by mfi_hgeqz")

    call mfi_hgeqz(H_in, T_in, ALPHAR, ALPHAI, BETA, ilo=0, info=info_mfi)
    call assert(info_mfi == -1001, "ilo = 0 not rejected by mfi_hgeqz")

    call mfi_hgeqz(H_in, T_in, ALPHAR, ALPHAI, BETA, ihi=N+1, info=info_mfi)
    call assert(info_mfi == -1001, "ihi > n not rejected by mfi_hgeqz")

    call mfi_hgeqz(H_in, T_in, ALPHAR, ALPHAI, BETA, ilo=3, ihi=2, info=info_mfi)
    call assert(info_mfi == -1001, "ilo > ihi not rejected by mfi_hgeqz")

    ! Valid partial range (ilo = 2, ihi = 3) with an isolated 2x2 block
    H = 0.0_wp
    T = 0.0_wp
    H(1,1) = 2.0_wp
    H(1,2) = 0.5_wp
    H(1,3) = -0.25_wp
    H(1,4) = 1.0_wp
    H(2,2) = 1.0_wp
    H(2,3) = 0.75_wp
    H(3,2) = 1.5_wp
    H(3,3) = 0.5_wp
    H(3,4) = -0.5_wp
    H(4,4) = 1.25_wp
    T(1,1) = 1.0_wp
    T(1,2) = 0.25_wp
    T(1,3) = 0.5_wp
    T(1,4) = -0.75_wp
    T(2,2) = 2.0_wp
    T(2,3) = 0.5_wp
    T(3,3) = 1.5_wp
    T(3,4) = 0.25_wp
    T(4,4) = 0.5_wp
    H_in = H
    T_in = T
    Q_rf = Q0
    Z_rf = Z0
    call dhgeqz('S', 'V', 'V', N, 2, 3, H_in, N, T_in, N, ALPHAR_rf, ALPHAI_rf, BETA_rf, &
                 Q_rf, N, Z_rf, N, work, lwork, info)
    call assert(info == 0, "f77 dhgeqz failed (ilo = 2, ihi = 3)")
    H_rf = H_in
    T_rf = T_in
    H_in = H
    T_in = T
    Q = Q0
    Z = Z0
    call mfi_hgeqz(H_in, T_in, ALPHAR, ALPHAI, BETA, q=Q, z=Z, ilo=2, ihi=3, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(H_in - H_rf) <= tol * max(1.0_wp, maxval(abs(H_rf)))) .and. &
        all(abs(T_in - T_rf) <= tol * max(1.0_wp, maxval(abs(T_rf)))), &
        "different results for mfi_hgeqz (ilo = 2, ihi = 3)")

    call mfi_hgeqz(H(1:0,1:0), T(1:0,1:0), ALPHAR(1:0), ALPHAI(1:0), BETA(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_hgeqz")

    deallocate(work)

    call mfi_force_cpu()
end subroutine
subroutine test_chgeqz_gpu
    use f77_lapack, only: chgeqz, f77_hgeqz
    use mfi_blas
    use mfi_lapack, only: mfi_hgeqz

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    complex(REAL32) :: H(N,N), H_in(N,N), H_rf(N,N), T(N,N), T_in(N,N), T_rf(N,N)
    complex(REAL32) :: Q(N,N), Q_rf(N,N), Z(N,N), Z_rf(N,N), Q0(N,N), Z0(N,N)
    complex(REAL32) :: ALPHA(N), ALPHA_rf(N), BETA(N), BETA_rf(N)
    real(REAL32) :: tol
    complex(REAL32), allocatable :: work(:)
    real(REAL32), allocatable :: rwork(:)
    integer :: info, info_rf, info_mfi, lwork, i

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Upper Hessenberg H and upper triangular T
    H = 0.0_wp
    H(1,1) = 1.0_wp
    H(1,2) = 2.0_wp
    H(1,3) = -0.5_wp
    H(1,4) = 0.25_wp
    H(2,1) = 3.0_wp
    H(2,2) = 0.5_wp
    H(2,3) = 1.0_wp
    H(2,4) = -1.0_wp
    H(3,2) = 0.75_wp
    H(3,3) = 2.0_wp
    H(3,4) = 0.5_wp
    H(4,3) = -0.25_wp
    H(4,4) = 1.5_wp
    T = 0.0_wp
    T(1,1) = 1.0_wp
    T(1,2) = 0.5_wp
    T(1,3) = 0.25_wp
    T(1,4) = -0.5_wp
    T(2,2) = 2.0_wp
    T(2,3) = 1.0_wp
    T(2,4) = 0.5_wp
    T(3,3) = 1.5_wp
    T(3,4) = -0.25_wp
    T(4,4) = 0.75_wp
    H(2,1) = cmplx(3.0_wp, 0.5_wp, wp)
    H(3,2) = cmplx(0.75_wp, -0.25_wp, wp)
    T(2,2) = cmplx(2.0_wp, 0.5_wp, wp)
    T(1,4) = cmplx(-0.5_wp, 0.25_wp, wp)

    ! Non-trivial orthogonal bases so COMPQ='V' can be told apart from 'I'
    Q0 = 0.0_wp
    Z0 = 0.0_wp
    do i = 1, N
        Q0(i,i) = 1.0_wp
        Z0(i,i) = 1.0_wp
    end do
    Q0(1,2) = 1.0_wp
    Q0(2,1) = -1.0_wp
    Z0(3,4) = 1.0_wp
    Z0(4,3) = -1.0_wp

    ! Reference: Schur form with both Schur-vector sets
    allocate(work(1))
    allocate(rwork(N))
    H_in = H
    T_in = T
    Q_rf = Q0
    Z_rf = Z0
    lwork = -1
    call chgeqz('S', 'V', 'V', N, 1, N, H_in, N, T_in, N, ALPHA_rf, BETA_rf, Q_rf, N, &
                 Z_rf, N, work, lwork, rwork, info)
    call assert(info == 0, "workspace query failed for chgeqz")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    H_in = H
    T_in = T
    Q_rf = Q0
    Z_rf = Z0
    call chgeqz('S', 'V', 'V', N, 1, N, H_in, N, T_in, N, ALPHA_rf, BETA_rf, Q_rf, N, &
                 Z_rf, N, work, lwork, rwork, info)
    info_rf = info
    call assert(info_rf == 0, "f77 chgeqz failed")
    H_rf = H_in
    T_rf = T_in

    ! mfi: Schur form with both Schur-vector sets
    H_in = H
    T_in = T
    Q = Q0
    Z = Z0
    call mfi_hgeqz(H_in, T_in, ALPHA, BETA, q=Q, z=Z, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ALPHA - ALPHA_rf) <= tol * max(1.0_wp, maxval(abs(ALPHA_rf)))) .and. &
        all(abs(BETA - BETA_rf) <= tol * max(1.0_wp, maxval(abs(BETA_rf)))) .and. &
        all(abs(H_in - H_rf) <= tol * max(1.0_wp, maxval(abs(H_rf)))) .and. &
        all(abs(T_in - T_rf) <= tol * max(1.0_wp, maxval(abs(T_rf)))) .and. &
        all(abs(abs(Q) - abs(Q_rf)) <= tol * max(1.0_wp, maxval(abs(Q_rf)))) .and. &
        all(abs(abs(Z) - abs(Z_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_hgeqz")

    ! mfi: eigenvalues only
    H_in = H
    T_in = T
    call mfi_hgeqz(H_in, T_in, ALPHA, BETA, job='E', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ALPHA - ALPHA_rf) <= tol * max(1.0_wp, maxval(abs(ALPHA_rf)))) .and. &
        all(abs(BETA - BETA_rf) <= tol * max(1.0_wp, maxval(abs(BETA_rf)))), &
        "different eigenvalues for mfi_hgeqz (job = 'E')")

    ! Error paths
    H_in = H
    T_in = T
    call mfi_hgeqz(H_in, T_in, ALPHA(1:N-1), BETA, info=info_mfi)
    call assert(info_mfi == -1001, "short eigenvalue array not rejected by mfi_hgeqz")

    call mfi_hgeqz(H_in(1:N-1,:), T_in, ALPHA, BETA, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(H_in == H) .and. all(T_in == T), &
        "short h not rejected by mfi_hgeqz or matrices modified")

    call mfi_hgeqz(H_in, T_in, ALPHA, BETA, q=Q(1:N-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short q not rejected by mfi_hgeqz")

    call mfi_hgeqz(H_in, T_in, ALPHA, BETA, z=Z(1:N-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short z not rejected by mfi_hgeqz")

    call mfi_hgeqz(H_in, T_in, ALPHA, BETA, ilo=0, info=info_mfi)
    call assert(info_mfi == -1001, "ilo = 0 not rejected by mfi_hgeqz")

    call mfi_hgeqz(H_in, T_in, ALPHA, BETA, ihi=N+1, info=info_mfi)
    call assert(info_mfi == -1001, "ihi > n not rejected by mfi_hgeqz")

    call mfi_hgeqz(H_in, T_in, ALPHA, BETA, ilo=3, ihi=2, info=info_mfi)
    call assert(info_mfi == -1001, "ilo > ihi not rejected by mfi_hgeqz")

    ! Valid partial range (ilo = 2, ihi = 3) with an isolated 2x2 block
    H = 0.0_wp
    T = 0.0_wp
    H(1,1) = 2.0_wp
    H(1,2) = 0.5_wp
    H(1,3) = -0.25_wp
    H(1,4) = 1.0_wp
    H(2,2) = 1.0_wp
    H(2,3) = 0.75_wp
    H(3,2) = 1.5_wp
    H(3,3) = 0.5_wp
    H(3,4) = -0.5_wp
    H(4,4) = 1.25_wp
    T(1,1) = 1.0_wp
    T(1,2) = 0.25_wp
    T(1,3) = 0.5_wp
    T(1,4) = -0.75_wp
    T(2,2) = 2.0_wp
    T(2,3) = 0.5_wp
    T(3,3) = 1.5_wp
    T(3,4) = 0.25_wp
    T(4,4) = 0.5_wp
    H_in = H
    T_in = T
    Q_rf = Q0
    Z_rf = Z0
    call chgeqz('S', 'V', 'V', N, 2, 3, H_in, N, T_in, N, ALPHA_rf, BETA_rf, Q_rf, N, &
                 Z_rf, N, work, lwork, rwork, info)
    call assert(info == 0, "f77 chgeqz failed (ilo = 2, ihi = 3)")
    H_rf = H_in
    T_rf = T_in
    H_in = H
    T_in = T
    Q = Q0
    Z = Z0
    call mfi_hgeqz(H_in, T_in, ALPHA, BETA, q=Q, z=Z, ilo=2, ihi=3, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(H_in - H_rf) <= tol * max(1.0_wp, maxval(abs(H_rf)))) .and. &
        all(abs(T_in - T_rf) <= tol * max(1.0_wp, maxval(abs(T_rf)))), &
        "different results for mfi_hgeqz (ilo = 2, ihi = 3)")

    call mfi_hgeqz(H(1:0,1:0), T(1:0,1:0), ALPHA(1:0), BETA(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_hgeqz")

    deallocate(work)
    deallocate(rwork)

    call mfi_force_cpu()
end subroutine
subroutine test_zhgeqz_gpu
    use f77_lapack, only: zhgeqz, f77_hgeqz
    use mfi_blas
    use mfi_lapack, only: mfi_hgeqz

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    complex(REAL64) :: H(N,N), H_in(N,N), H_rf(N,N), T(N,N), T_in(N,N), T_rf(N,N)
    complex(REAL64) :: Q(N,N), Q_rf(N,N), Z(N,N), Z_rf(N,N), Q0(N,N), Z0(N,N)
    complex(REAL64) :: ALPHA(N), ALPHA_rf(N), BETA(N), BETA_rf(N)
    real(REAL64) :: tol
    complex(REAL64), allocatable :: work(:)
    real(REAL64), allocatable :: rwork(:)
    integer :: info, info_rf, info_mfi, lwork, i

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Upper Hessenberg H and upper triangular T
    H = 0.0_wp
    H(1,1) = 1.0_wp
    H(1,2) = 2.0_wp
    H(1,3) = -0.5_wp
    H(1,4) = 0.25_wp
    H(2,1) = 3.0_wp
    H(2,2) = 0.5_wp
    H(2,3) = 1.0_wp
    H(2,4) = -1.0_wp
    H(3,2) = 0.75_wp
    H(3,3) = 2.0_wp
    H(3,4) = 0.5_wp
    H(4,3) = -0.25_wp
    H(4,4) = 1.5_wp
    T = 0.0_wp
    T(1,1) = 1.0_wp
    T(1,2) = 0.5_wp
    T(1,3) = 0.25_wp
    T(1,4) = -0.5_wp
    T(2,2) = 2.0_wp
    T(2,3) = 1.0_wp
    T(2,4) = 0.5_wp
    T(3,3) = 1.5_wp
    T(3,4) = -0.25_wp
    T(4,4) = 0.75_wp
    H(2,1) = cmplx(3.0_wp, 0.5_wp, wp)
    H(3,2) = cmplx(0.75_wp, -0.25_wp, wp)
    T(2,2) = cmplx(2.0_wp, 0.5_wp, wp)
    T(1,4) = cmplx(-0.5_wp, 0.25_wp, wp)

    ! Non-trivial orthogonal bases so COMPQ='V' can be told apart from 'I'
    Q0 = 0.0_wp
    Z0 = 0.0_wp
    do i = 1, N
        Q0(i,i) = 1.0_wp
        Z0(i,i) = 1.0_wp
    end do
    Q0(1,2) = 1.0_wp
    Q0(2,1) = -1.0_wp
    Z0(3,4) = 1.0_wp
    Z0(4,3) = -1.0_wp

    ! Reference: Schur form with both Schur-vector sets
    allocate(work(1))
    allocate(rwork(N))
    H_in = H
    T_in = T
    Q_rf = Q0
    Z_rf = Z0
    lwork = -1
    call zhgeqz('S', 'V', 'V', N, 1, N, H_in, N, T_in, N, ALPHA_rf, BETA_rf, Q_rf, N, &
                 Z_rf, N, work, lwork, rwork, info)
    call assert(info == 0, "workspace query failed for zhgeqz")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    H_in = H
    T_in = T
    Q_rf = Q0
    Z_rf = Z0
    call zhgeqz('S', 'V', 'V', N, 1, N, H_in, N, T_in, N, ALPHA_rf, BETA_rf, Q_rf, N, &
                 Z_rf, N, work, lwork, rwork, info)
    info_rf = info
    call assert(info_rf == 0, "f77 zhgeqz failed")
    H_rf = H_in
    T_rf = T_in

    ! mfi: Schur form with both Schur-vector sets
    H_in = H
    T_in = T
    Q = Q0
    Z = Z0
    call mfi_hgeqz(H_in, T_in, ALPHA, BETA, q=Q, z=Z, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ALPHA - ALPHA_rf) <= tol * max(1.0_wp, maxval(abs(ALPHA_rf)))) .and. &
        all(abs(BETA - BETA_rf) <= tol * max(1.0_wp, maxval(abs(BETA_rf)))) .and. &
        all(abs(H_in - H_rf) <= tol * max(1.0_wp, maxval(abs(H_rf)))) .and. &
        all(abs(T_in - T_rf) <= tol * max(1.0_wp, maxval(abs(T_rf)))) .and. &
        all(abs(abs(Q) - abs(Q_rf)) <= tol * max(1.0_wp, maxval(abs(Q_rf)))) .and. &
        all(abs(abs(Z) - abs(Z_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_hgeqz")

    ! mfi: eigenvalues only
    H_in = H
    T_in = T
    call mfi_hgeqz(H_in, T_in, ALPHA, BETA, job='E', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ALPHA - ALPHA_rf) <= tol * max(1.0_wp, maxval(abs(ALPHA_rf)))) .and. &
        all(abs(BETA - BETA_rf) <= tol * max(1.0_wp, maxval(abs(BETA_rf)))), &
        "different eigenvalues for mfi_hgeqz (job = 'E')")

    ! Error paths
    H_in = H
    T_in = T
    call mfi_hgeqz(H_in, T_in, ALPHA(1:N-1), BETA, info=info_mfi)
    call assert(info_mfi == -1001, "short eigenvalue array not rejected by mfi_hgeqz")

    call mfi_hgeqz(H_in(1:N-1,:), T_in, ALPHA, BETA, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(H_in == H) .and. all(T_in == T), &
        "short h not rejected by mfi_hgeqz or matrices modified")

    call mfi_hgeqz(H_in, T_in, ALPHA, BETA, q=Q(1:N-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short q not rejected by mfi_hgeqz")

    call mfi_hgeqz(H_in, T_in, ALPHA, BETA, z=Z(1:N-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short z not rejected by mfi_hgeqz")

    call mfi_hgeqz(H_in, T_in, ALPHA, BETA, ilo=0, info=info_mfi)
    call assert(info_mfi == -1001, "ilo = 0 not rejected by mfi_hgeqz")

    call mfi_hgeqz(H_in, T_in, ALPHA, BETA, ihi=N+1, info=info_mfi)
    call assert(info_mfi == -1001, "ihi > n not rejected by mfi_hgeqz")

    call mfi_hgeqz(H_in, T_in, ALPHA, BETA, ilo=3, ihi=2, info=info_mfi)
    call assert(info_mfi == -1001, "ilo > ihi not rejected by mfi_hgeqz")

    ! Valid partial range (ilo = 2, ihi = 3) with an isolated 2x2 block
    H = 0.0_wp
    T = 0.0_wp
    H(1,1) = 2.0_wp
    H(1,2) = 0.5_wp
    H(1,3) = -0.25_wp
    H(1,4) = 1.0_wp
    H(2,2) = 1.0_wp
    H(2,3) = 0.75_wp
    H(3,2) = 1.5_wp
    H(3,3) = 0.5_wp
    H(3,4) = -0.5_wp
    H(4,4) = 1.25_wp
    T(1,1) = 1.0_wp
    T(1,2) = 0.25_wp
    T(1,3) = 0.5_wp
    T(1,4) = -0.75_wp
    T(2,2) = 2.0_wp
    T(2,3) = 0.5_wp
    T(3,3) = 1.5_wp
    T(3,4) = 0.25_wp
    T(4,4) = 0.5_wp
    H_in = H
    T_in = T
    Q_rf = Q0
    Z_rf = Z0
    call zhgeqz('S', 'V', 'V', N, 2, 3, H_in, N, T_in, N, ALPHA_rf, BETA_rf, Q_rf, N, &
                 Z_rf, N, work, lwork, rwork, info)
    call assert(info == 0, "f77 zhgeqz failed (ilo = 2, ihi = 3)")
    H_rf = H_in
    T_rf = T_in
    H_in = H
    T_in = T
    Q = Q0
    Z = Z0
    call mfi_hgeqz(H_in, T_in, ALPHA, BETA, q=Q, z=Z, ilo=2, ihi=3, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(H_in - H_rf) <= tol * max(1.0_wp, maxval(abs(H_rf)))) .and. &
        all(abs(T_in - T_rf) <= tol * max(1.0_wp, maxval(abs(T_rf)))), &
        "different results for mfi_hgeqz (ilo = 2, ihi = 3)")

    call mfi_hgeqz(H(1:0,1:0), T(1:0,1:0), ALPHA(1:0), BETA(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_hgeqz")

    deallocate(work)
    deallocate(rwork)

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


