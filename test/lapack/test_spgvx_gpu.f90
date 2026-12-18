  program test_spgvx_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sspgvx, dspgvx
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
 call test_sspgvx_gpu 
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
        "testing [31ms[0m mfi_spgvx ([32mGPU[0m) against [31msspgvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dspgvx_gpu 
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
        "testing [32md[0m mfi_spgvx ([32mGPU[0m) against [32mdspgvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sspgvx_gpu
    use f77_lapack, only: sspgvx, f77_spgvx
    use mfi_blas
    use mfi_lapack, only: mfi_spgvx, mfi_sspgvx

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 5, NP = N*(N+1)/2
    real(REAL32) :: A(N,N), B(N,N), AP(NP), AP_in(NP), BP(NP), BP0(NP)
    real(REAL32) :: W(N), W_rf(N), tol
    real(REAL32) :: Z(N,N), Z_rf(N,N)
    real(REAL32) :: work(8*N)
    integer :: iwork(5*N), IFAIL(N), IFAIL_rf(N)
    integer :: M_rf, M_mfi, info_rf, info_mfi, i, j, k

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    do i = 1, N
        A(i,i) = 10.0_wp + i
        if (i < N) A(i,i+1) = 1.0_wp
        if (i < N) A(i+1,i) = 1.0_wp
    end do
    B = 0.0_wp
    do i = 1, N
        B(i,i) = 2.0_wp + i
        if (i < N) then
            B(i,i+1) = 0.5_wp
            B(i+1,i) = 0.5_wp
        end if
    end do
    ! Pack the upper triangle
    k = 0
    do j = 1, N
        do i = 1, j
            k = k + 1
            AP(k) = A(i,j)
            BP(k) = B(i,j)
        end do
    end do

    ! Reference: all eigenvalues and eigenvectors, uplo = 'U'
    BP0 = BP
    AP_in = AP
    BP = BP0
    Z_rf = 0.0_wp
    call sspgvx(1, 'V', 'A', 'U', N, AP_in, BP, 0.0_wp, 0.0_wp, 0, 0, &
                 2.0_wp*epsilon(1.0_wp), M_rf, W_rf, Z_rf, N, work, iwork, &
                 IFAIL_rf, info_rf)
    call assert(info_rf == 0 .and. M_rf == N, "f77 sspgvx failed")

    ! mfi short form (eigenvalues only)
    AP_in = AP
    BP = BP0
    W = 0.0_wp
    M_mfi = -1
    call mfi_sspgvx(AP_in, BP, W, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))), &
        "different results for mfi_sspgvx")

    ! mfi full form: all eigenvalues and eigenvectors
    AP_in = AP
    BP = BP0
    W = 0.0_wp
    Z = 0.0_wp
    IFAIL = -1
    call mfi_spgvx(AP_in, BP, W, abstol=2.0_wp*epsilon(1.0_wp), z=Z, m=M_mfi, &
                 ifail=IFAIL, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(abs(Z) - abs(Z_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))) .and. &
        all(IFAIL == 0), "different results for mfi_spgvx (z)")
    call assert(maxval(abs(matmul(A, Z) - matmul(B, Z) * spread(W, 1, N))) <= &
        10.0_wp * tol * max(1.0_wp, maxval(abs(A)), maxval(abs(B))), &
        "eigenvector residual too large for mfi_spgvx")

    ! range = 'I': eigenvalues 2 through 4
    AP_in = AP
    BP = BP0
    Z_rf = 0.0_wp
    call sspgvx(1, 'V', 'I', 'U', N, AP_in, BP, 0.0_wp, 0.0_wp, 2, 4, 0.0_wp, &
                 M_rf, W_rf, Z_rf, N, work, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0 .and. M_rf == 3, "f77 sspgvx failed (range = 'I')")
    AP_in = AP
    BP = BP0
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_spgvx(AP_in, BP, W, il=2, iu=4, z=Z, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W(1:M_rf) - W_rf(1:M_rf)) <= tol * max(1.0_wp, maxval(abs(W_rf(1:M_rf))))) .and. &
        all(abs(abs(Z(:,1:M_rf)) - abs(Z_rf(:,1:M_rf))) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_spgvx (range = 'I')")

    ! range = 'V': interval (2.5, 3.5]
    AP_in = AP
    BP = BP0
    Z_rf = 0.0_wp
    call sspgvx(1, 'V', 'V', 'U', N, AP_in, BP, 2.5_wp, 3.5_wp, 0, 0, 0.0_wp, &
                 M_rf, W_rf, Z_rf, N, work, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0 .and. M_rf > 0 .and. M_rf < N, "f77 sspgvx failed (range = 'V')")
    AP_in = AP
    BP = BP0
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_spgvx(AP_in, BP, W, vl=2.5_wp, vu=3.5_wp, z=Z, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W(1:M_rf) - W_rf(1:M_rf)) <= tol * max(1.0_wp, maxval(abs(W_rf(1:M_rf))))) .and. &
        all(abs(abs(Z(:,1:M_rf)) - abs(Z_rf(:,1:M_rf))) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_spgvx (range = 'V')")

    ! Lower triangle
    k = 0
    do j = 1, N
        do i = j, N
            k = k + 1
            AP(k) = A(i,j)
            BP(k) = B(i,j)
        end do
    end do
    BP0 = BP
    AP_in = AP
    Z_rf = 0.0_wp
    call sspgvx(1, 'V', 'A', 'L', N, AP_in, BP, 0.0_wp, 0.0_wp, 0, 0, 0.0_wp, &
                 M_rf, W_rf, Z_rf, N, work, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0 .and. M_rf == N, "f77 sspgvx failed (uplo = 'L')")
    AP_in = AP
    BP = BP0
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_spgvx(AP_in, BP, W, uplo='L', z=Z, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(abs(Z) - abs(Z_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_spgvx (uplo = 'L')")

    ! Error paths
    AP_in = AP
    BP = BP0
    call mfi_spgvx(AP_in, BP, W, vl=0.5_wp, il=1, info=info_mfi)
    call assert(info_mfi == -1001, "mixed range bounds not rejected by mfi_spgvx")

    call mfi_spgvx(AP_in, BP, W, z=Z(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short z not rejected by mfi_spgvx")

    call mfi_spgvx(AP_in, BP, W(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short w not rejected by mfi_spgvx")

    call mfi_spgvx(AP_in, BP, W, ifail=IFAIL(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ifail not rejected by mfi_spgvx")

    call mfi_spgvx(AP_in, BP, W, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_spgvx")

    M_mfi = -1
    call mfi_spgvx(AP_in, BP, W, il=0, iu=N, m=M_mfi, info=info_mfi)
    call assert(info_mfi < 0 .and. M_mfi == 0, &
        "m not reset for LAPACK argument error in mfi_spgvx")

    ! n = 0 quick return
    block
        real(REAL32) :: AP0(1), BP0n(1), Z0(1,1)
        real(REAL32) :: W0(1)
        integer :: inf0
        AP0 = 0.0_wp
        BP0n = 0.0_wp
        Z0 = 0.0_wp
        W0 = 0.0_wp
        call mfi_spgvx(AP0(1:0), BP0n(1:0), W0, z=Z0, info=inf0)
        call assert(inf0 == 0, "n = 0 failed for mfi_spgvx")
    end block

    ! itype = 2 (repack BP in the upper convention first)
    k = 0
    do j = 1, N
        do i = 1, j
            k = k + 1
            BP(k) = B(i,j)
        end do
    end do
    BP0 = BP
    AP_in = AP
    Z_rf = 0.0_wp
    call sspgvx(2, 'V', 'A', 'U', N, AP_in, BP, 0.0_wp, 0.0_wp, 0, 0, 0.0_wp, &
                 M_rf, W_rf, Z_rf, N, work, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0, "f77 sspgvx failed (itype = 2)")
    AP_in = AP
    BP = BP0
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_spgvx(AP_in, BP, W, itype=2, z=Z, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(abs(Z) - abs(Z_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_spgvx (itype = 2)")

    call mfi_spgvx(AP_in, BP, W, itype=0, info=info_mfi)
    call assert(info_mfi == -1001, "invalid itype not rejected by mfi_spgvx")

    call mfi_spgvx(AP_in, BP(1:1), W, info=info_mfi)
    call assert(info_mfi == -1001, "short bp not rejected by mfi_spgvx")

    call mfi_force_cpu()
end subroutine
subroutine test_dspgvx_gpu
    use f77_lapack, only: dspgvx, f77_spgvx
    use mfi_blas
    use mfi_lapack, only: mfi_spgvx, mfi_dspgvx

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 5, NP = N*(N+1)/2
    real(REAL64) :: A(N,N), B(N,N), AP(NP), AP_in(NP), BP(NP), BP0(NP)
    real(REAL64) :: W(N), W_rf(N), tol
    real(REAL64) :: Z(N,N), Z_rf(N,N)
    real(REAL64) :: work(8*N)
    integer :: iwork(5*N), IFAIL(N), IFAIL_rf(N)
    integer :: M_rf, M_mfi, info_rf, info_mfi, i, j, k

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    do i = 1, N
        A(i,i) = 10.0_wp + i
        if (i < N) A(i,i+1) = 1.0_wp
        if (i < N) A(i+1,i) = 1.0_wp
    end do
    B = 0.0_wp
    do i = 1, N
        B(i,i) = 2.0_wp + i
        if (i < N) then
            B(i,i+1) = 0.5_wp
            B(i+1,i) = 0.5_wp
        end if
    end do
    ! Pack the upper triangle
    k = 0
    do j = 1, N
        do i = 1, j
            k = k + 1
            AP(k) = A(i,j)
            BP(k) = B(i,j)
        end do
    end do

    ! Reference: all eigenvalues and eigenvectors, uplo = 'U'
    BP0 = BP
    AP_in = AP
    BP = BP0
    Z_rf = 0.0_wp
    call dspgvx(1, 'V', 'A', 'U', N, AP_in, BP, 0.0_wp, 0.0_wp, 0, 0, &
                 2.0_wp*epsilon(1.0_wp), M_rf, W_rf, Z_rf, N, work, iwork, &
                 IFAIL_rf, info_rf)
    call assert(info_rf == 0 .and. M_rf == N, "f77 dspgvx failed")

    ! mfi short form (eigenvalues only)
    AP_in = AP
    BP = BP0
    W = 0.0_wp
    M_mfi = -1
    call mfi_dspgvx(AP_in, BP, W, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))), &
        "different results for mfi_dspgvx")

    ! mfi full form: all eigenvalues and eigenvectors
    AP_in = AP
    BP = BP0
    W = 0.0_wp
    Z = 0.0_wp
    IFAIL = -1
    call mfi_spgvx(AP_in, BP, W, abstol=2.0_wp*epsilon(1.0_wp), z=Z, m=M_mfi, &
                 ifail=IFAIL, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(abs(Z) - abs(Z_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))) .and. &
        all(IFAIL == 0), "different results for mfi_spgvx (z)")
    call assert(maxval(abs(matmul(A, Z) - matmul(B, Z) * spread(W, 1, N))) <= &
        10.0_wp * tol * max(1.0_wp, maxval(abs(A)), maxval(abs(B))), &
        "eigenvector residual too large for mfi_spgvx")

    ! range = 'I': eigenvalues 2 through 4
    AP_in = AP
    BP = BP0
    Z_rf = 0.0_wp
    call dspgvx(1, 'V', 'I', 'U', N, AP_in, BP, 0.0_wp, 0.0_wp, 2, 4, 0.0_wp, &
                 M_rf, W_rf, Z_rf, N, work, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0 .and. M_rf == 3, "f77 dspgvx failed (range = 'I')")
    AP_in = AP
    BP = BP0
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_spgvx(AP_in, BP, W, il=2, iu=4, z=Z, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W(1:M_rf) - W_rf(1:M_rf)) <= tol * max(1.0_wp, maxval(abs(W_rf(1:M_rf))))) .and. &
        all(abs(abs(Z(:,1:M_rf)) - abs(Z_rf(:,1:M_rf))) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_spgvx (range = 'I')")

    ! range = 'V': interval (2.5, 3.5]
    AP_in = AP
    BP = BP0
    Z_rf = 0.0_wp
    call dspgvx(1, 'V', 'V', 'U', N, AP_in, BP, 2.5_wp, 3.5_wp, 0, 0, 0.0_wp, &
                 M_rf, W_rf, Z_rf, N, work, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0 .and. M_rf > 0 .and. M_rf < N, "f77 dspgvx failed (range = 'V')")
    AP_in = AP
    BP = BP0
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_spgvx(AP_in, BP, W, vl=2.5_wp, vu=3.5_wp, z=Z, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W(1:M_rf) - W_rf(1:M_rf)) <= tol * max(1.0_wp, maxval(abs(W_rf(1:M_rf))))) .and. &
        all(abs(abs(Z(:,1:M_rf)) - abs(Z_rf(:,1:M_rf))) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_spgvx (range = 'V')")

    ! Lower triangle
    k = 0
    do j = 1, N
        do i = j, N
            k = k + 1
            AP(k) = A(i,j)
            BP(k) = B(i,j)
        end do
    end do
    BP0 = BP
    AP_in = AP
    Z_rf = 0.0_wp
    call dspgvx(1, 'V', 'A', 'L', N, AP_in, BP, 0.0_wp, 0.0_wp, 0, 0, 0.0_wp, &
                 M_rf, W_rf, Z_rf, N, work, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0 .and. M_rf == N, "f77 dspgvx failed (uplo = 'L')")
    AP_in = AP
    BP = BP0
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_spgvx(AP_in, BP, W, uplo='L', z=Z, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(abs(Z) - abs(Z_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_spgvx (uplo = 'L')")

    ! Error paths
    AP_in = AP
    BP = BP0
    call mfi_spgvx(AP_in, BP, W, vl=0.5_wp, il=1, info=info_mfi)
    call assert(info_mfi == -1001, "mixed range bounds not rejected by mfi_spgvx")

    call mfi_spgvx(AP_in, BP, W, z=Z(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short z not rejected by mfi_spgvx")

    call mfi_spgvx(AP_in, BP, W(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short w not rejected by mfi_spgvx")

    call mfi_spgvx(AP_in, BP, W, ifail=IFAIL(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ifail not rejected by mfi_spgvx")

    call mfi_spgvx(AP_in, BP, W, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_spgvx")

    M_mfi = -1
    call mfi_spgvx(AP_in, BP, W, il=0, iu=N, m=M_mfi, info=info_mfi)
    call assert(info_mfi < 0 .and. M_mfi == 0, &
        "m not reset for LAPACK argument error in mfi_spgvx")

    ! n = 0 quick return
    block
        real(REAL64) :: AP0(1), BP0n(1), Z0(1,1)
        real(REAL64) :: W0(1)
        integer :: inf0
        AP0 = 0.0_wp
        BP0n = 0.0_wp
        Z0 = 0.0_wp
        W0 = 0.0_wp
        call mfi_spgvx(AP0(1:0), BP0n(1:0), W0, z=Z0, info=inf0)
        call assert(inf0 == 0, "n = 0 failed for mfi_spgvx")
    end block

    ! itype = 2 (repack BP in the upper convention first)
    k = 0
    do j = 1, N
        do i = 1, j
            k = k + 1
            BP(k) = B(i,j)
        end do
    end do
    BP0 = BP
    AP_in = AP
    Z_rf = 0.0_wp
    call dspgvx(2, 'V', 'A', 'U', N, AP_in, BP, 0.0_wp, 0.0_wp, 0, 0, 0.0_wp, &
                 M_rf, W_rf, Z_rf, N, work, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0, "f77 dspgvx failed (itype = 2)")
    AP_in = AP
    BP = BP0
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_spgvx(AP_in, BP, W, itype=2, z=Z, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(abs(Z) - abs(Z_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_spgvx (itype = 2)")

    call mfi_spgvx(AP_in, BP, W, itype=0, info=info_mfi)
    call assert(info_mfi == -1001, "invalid itype not rejected by mfi_spgvx")

    call mfi_spgvx(AP_in, BP(1:1), W, info=info_mfi)
    call assert(info_mfi == -1001, "short bp not rejected by mfi_spgvx")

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


