  program test_hbgvx_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: chbgvx, zhbgvx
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
 call test_chbgvx_gpu 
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
        "testing [34mc[0m mfi_hbgvx ([32mGPU[0m) against [34mchbgvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zhbgvx_gpu 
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
        "testing [33mz[0m mfi_hbgvx ([32mGPU[0m) against [33mzhbgvx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_chbgvx_gpu
    use f77_lapack, only: chbgvx, f77_hbgvx
    use mfi_blas
    use mfi_lapack, only: mfi_hbgvx, mfi_chbgvx

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, KD = 1, KB = 1, LDAB = KD + 1, LDBB = KB + 1
    complex(REAL32) :: A(N,N), B(N,N), AB(LDAB,N), AB0(LDAB,N), BB(LDBB,N), BB0(LDBB,N)
    real(REAL32) :: W(N), W_rf(N), tol
    complex(REAL32) :: Z(N,N), Z_rf(N,N), Q(N,N), Q_rf(N,N)
    complex(REAL32) :: work(7*N)
    real(REAL32) :: rwork(7*N)
    integer :: iwork(5*N), IFAIL(N), IFAIL_rf(N)
    integer :: M_rf, M_mfi, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    do i = 1, N
        A(i,i) = 10.0_wp + i
        if (i < N) A(i,i+1) = 1.0_wp
        if (i < N) A(i+1,i) = 1.0_wp
    end do
    A(1,2) = cmplx(1.0_wp, 0.5_wp, wp)
    A(2,1) = conjg(A(1,2))
    ! Pack the upper band
    AB = 0.0_wp
    do j = 1, N
        do i = max(1, j-KD), j
            AB(KD+1+i-j, j) = A(i,j)
        end do
    end do

    B = 0.0_wp
    do i = 1, N
        B(i,i) = 2.0_wp + i
        if (i < N) B(i,i+1) = 0.5_wp
        if (i < N) B(i+1,i) = 0.5_wp
    end do
    BB = 0.0_wp
    do j = 1, N
        do i = max(1, j-KB), j
            BB(KB+1+i-j, j) = B(i,j)
        end do
    end do
    BB0 = BB
    AB0 = AB

    ! Reference: all eigenvalues and eigenvectors plus the reduction matrix
    AB = AB0
    BB = BB0
    Z_rf = 0.0_wp
    Q_rf = 0.0_wp
    IFAIL_rf = -1
    call chbgvx('V', 'A', 'U', N, KD, KB, AB, LDAB, BB, LDBB, Q_rf, N, 0.0_wp, 0.0_wp, 0, 0, &
                 0.0_wp, M_rf, W_rf, Z_rf, N, work, rwork, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0 .and. M_rf == N, "f77 chbgvx failed")

    ! mfi short form (eigenvalues only)
    AB = AB0
    BB = BB0
    W = 0.0_wp
    call mfi_chbgvx(AB, BB, W, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))), &
        "different results for mfi_chbgvx")

    ! mfi full form: all eigenvalues, eigenvectors, reduction matrix
    AB = AB0
    BB = BB0
    W = 0.0_wp
    Z = 0.0_wp
    Q = 0.0_wp
    IFAIL = -1
    call mfi_hbgvx(AB, BB, W, z=Z, q=Q, m=M_mfi, ifail=IFAIL, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(abs(Z) - abs(Z_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))) .and. &
        all(abs(abs(Q) - abs(Q_rf)) <= tol * max(1.0_wp, maxval(abs(Q_rf)))) .and. &
        all(IFAIL(1:M_rf) == 0), "different results for mfi_hbgvx (z)")
    call assert(maxval(abs(matmul(A, Z) - matmul(B, Z) * spread(W, 1, N))) <= &
        10.0_wp * tol * max(1.0_wp, maxval(abs(A)), maxval(abs(B))), &
        "generalized eigenvector residual too large for mfi_hbgvx")

    ! range = 'I': eigenvalues 2 through 4
    AB = AB0
    BB = BB0
    Z_rf = 0.0_wp
    Q_rf = 0.0_wp
    call chbgvx('V', 'I', 'U', N, KD, KB, AB, LDAB, BB, LDBB, Q_rf, N, 0.0_wp, 0.0_wp, 2, 4, &
                 0.0_wp, M_rf, W_rf, Z_rf, N, work, rwork, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0 .and. M_rf == 3, "f77 chbgvx failed (range = 'I')")
    AB = AB0
    BB = BB0
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_hbgvx(AB, BB, W, il=2, iu=4, z=Z, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W(1:M_rf) - W_rf(1:M_rf)) <= tol * max(1.0_wp, maxval(abs(W_rf(1:M_rf))))) .and. &
        all(abs(abs(Z(:,1:M_rf)) - abs(Z_rf(:,1:M_rf))) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_hbgvx (range = 'I')")

    ! Lower triangle
    AB = 0.0_wp
    BB = 0.0_wp
    do j = 1, N
        do i = j, min(N, j+KD)
            AB(1+i-j, j) = A(i,j)
        end do
        do i = j, min(N, j+KB)
            BB(1+i-j, j) = B(i,j)
        end do
    end do
    AB0 = AB
    BB0 = BB
    Z_rf = 0.0_wp
    Q_rf = 0.0_wp
    call chbgvx('V', 'A', 'L', N, KD, KB, AB, LDAB, BB, LDBB, Q_rf, N, 0.0_wp, 0.0_wp, 0, 0, &
                 0.0_wp, M_rf, W_rf, Z_rf, N, work, rwork, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0 .and. M_rf == N, "f77 chbgvx failed (uplo = 'L')")
    AB = AB0
    BB = BB0
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_chbgvx(AB, BB, W, uplo='L', z=Z, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(abs(Z) - abs(Z_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_chbgvx (uplo = 'L')")

    ! Error paths
    call mfi_hbgvx(AB, BB, W, vl=0.5_wp, il=1, info=info_mfi)
    call assert(info_mfi == -1001, "mixed range bounds not rejected by mfi_hbgvx")

    call mfi_hbgvx(AB, BB, W, q=Q, info=info_mfi)
    call assert(info_mfi == -1001, "q without z not rejected by mfi_hbgvx")

    call mfi_hbgvx(AB, BB, W, z=Z(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short z not rejected by mfi_hbgvx")

    block
        complex(REAL32) :: BB3(3,N)
        BB3 = 0.0_wp
        call mfi_hbgvx(AB, BB3, W, info=info_mfi)
        call assert(info_mfi == -1001, "kb > ka not rejected by mfi_hbgvx")
    end block

    call mfi_hbgvx(AB, BB(:,1:1), W, info=info_mfi)
    call assert(info_mfi == -1001, "short bb not rejected by mfi_hbgvx")

    call mfi_hbgvx(AB, BB, W, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_hbgvx")

    M_mfi = -1
    call mfi_hbgvx(AB, BB, W, il=0, iu=N, m=M_mfi, info=info_mfi)
    call assert(info_mfi < 0 .and. M_mfi == 0, &
        "m not reset for LAPACK argument error in mfi_hbgvx")

    call mfi_hbgvx(AB, BB, W(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short w not rejected by mfi_hbgvx")

    call mfi_hbgvx(AB, BB, W, ifail=IFAIL(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ifail not rejected by mfi_hbgvx")

    call mfi_hbgvx(AB, BB, W, z=Z, q=Q(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short q not rejected by mfi_hbgvx")

    ! range = 'V': interval (2.5, 3.5]
    AB = AB0
    BB = BB0
    Z_rf = 0.0_wp
    call chbgvx('V', 'V', 'L', N, KD, KB, AB, LDAB, BB, LDBB, Q_rf, N, 2.5_wp, 3.5_wp, 0, 0, &
                 0.0_wp, M_rf, W_rf, Z_rf, N, work, rwork, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0 .and. M_rf > 0 .and. M_rf < N, "f77 chbgvx failed (range = 'V')")
    AB = AB0
    BB = BB0
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_hbgvx(AB, BB, W, uplo='L', vl=2.5_wp, vu=3.5_wp, z=Z, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W(1:M_rf) - W_rf(1:M_rf)) <= tol * max(1.0_wp, maxval(abs(W_rf(1:M_rf))))) .and. &
        all(abs(abs(Z(:,1:M_rf)) - abs(Z_rf(:,1:M_rf))) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_hbgvx (range = 'V')")

    ! n = 0 quick return
    block
        complex(REAL32) :: ABn(1,0), BBn(1,0), Zn(1,1)
        real(REAL32) :: Wn(1)
        integer :: inf0
        ABn = 0.0_wp
        BBn = 0.0_wp
        Zn = 0.0_wp
        Wn = 0.0_wp
        call mfi_hbgvx(ABn, BBn, Wn, z=Zn, info=inf0)
        call assert(inf0 == 0, "n = 0 failed for mfi_hbgvx")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zhbgvx_gpu
    use f77_lapack, only: zhbgvx, f77_hbgvx
    use mfi_blas
    use mfi_lapack, only: mfi_hbgvx, mfi_zhbgvx

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, KD = 1, KB = 1, LDAB = KD + 1, LDBB = KB + 1
    complex(REAL64) :: A(N,N), B(N,N), AB(LDAB,N), AB0(LDAB,N), BB(LDBB,N), BB0(LDBB,N)
    real(REAL64) :: W(N), W_rf(N), tol
    complex(REAL64) :: Z(N,N), Z_rf(N,N), Q(N,N), Q_rf(N,N)
    complex(REAL64) :: work(7*N)
    real(REAL64) :: rwork(7*N)
    integer :: iwork(5*N), IFAIL(N), IFAIL_rf(N)
    integer :: M_rf, M_mfi, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    do i = 1, N
        A(i,i) = 10.0_wp + i
        if (i < N) A(i,i+1) = 1.0_wp
        if (i < N) A(i+1,i) = 1.0_wp
    end do
    A(1,2) = cmplx(1.0_wp, 0.5_wp, wp)
    A(2,1) = conjg(A(1,2))
    ! Pack the upper band
    AB = 0.0_wp
    do j = 1, N
        do i = max(1, j-KD), j
            AB(KD+1+i-j, j) = A(i,j)
        end do
    end do

    B = 0.0_wp
    do i = 1, N
        B(i,i) = 2.0_wp + i
        if (i < N) B(i,i+1) = 0.5_wp
        if (i < N) B(i+1,i) = 0.5_wp
    end do
    BB = 0.0_wp
    do j = 1, N
        do i = max(1, j-KB), j
            BB(KB+1+i-j, j) = B(i,j)
        end do
    end do
    BB0 = BB
    AB0 = AB

    ! Reference: all eigenvalues and eigenvectors plus the reduction matrix
    AB = AB0
    BB = BB0
    Z_rf = 0.0_wp
    Q_rf = 0.0_wp
    IFAIL_rf = -1
    call zhbgvx('V', 'A', 'U', N, KD, KB, AB, LDAB, BB, LDBB, Q_rf, N, 0.0_wp, 0.0_wp, 0, 0, &
                 0.0_wp, M_rf, W_rf, Z_rf, N, work, rwork, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0 .and. M_rf == N, "f77 zhbgvx failed")

    ! mfi short form (eigenvalues only)
    AB = AB0
    BB = BB0
    W = 0.0_wp
    call mfi_zhbgvx(AB, BB, W, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))), &
        "different results for mfi_zhbgvx")

    ! mfi full form: all eigenvalues, eigenvectors, reduction matrix
    AB = AB0
    BB = BB0
    W = 0.0_wp
    Z = 0.0_wp
    Q = 0.0_wp
    IFAIL = -1
    call mfi_hbgvx(AB, BB, W, z=Z, q=Q, m=M_mfi, ifail=IFAIL, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(abs(Z) - abs(Z_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))) .and. &
        all(abs(abs(Q) - abs(Q_rf)) <= tol * max(1.0_wp, maxval(abs(Q_rf)))) .and. &
        all(IFAIL(1:M_rf) == 0), "different results for mfi_hbgvx (z)")
    call assert(maxval(abs(matmul(A, Z) - matmul(B, Z) * spread(W, 1, N))) <= &
        10.0_wp * tol * max(1.0_wp, maxval(abs(A)), maxval(abs(B))), &
        "generalized eigenvector residual too large for mfi_hbgvx")

    ! range = 'I': eigenvalues 2 through 4
    AB = AB0
    BB = BB0
    Z_rf = 0.0_wp
    Q_rf = 0.0_wp
    call zhbgvx('V', 'I', 'U', N, KD, KB, AB, LDAB, BB, LDBB, Q_rf, N, 0.0_wp, 0.0_wp, 2, 4, &
                 0.0_wp, M_rf, W_rf, Z_rf, N, work, rwork, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0 .and. M_rf == 3, "f77 zhbgvx failed (range = 'I')")
    AB = AB0
    BB = BB0
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_hbgvx(AB, BB, W, il=2, iu=4, z=Z, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W(1:M_rf) - W_rf(1:M_rf)) <= tol * max(1.0_wp, maxval(abs(W_rf(1:M_rf))))) .and. &
        all(abs(abs(Z(:,1:M_rf)) - abs(Z_rf(:,1:M_rf))) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_hbgvx (range = 'I')")

    ! Lower triangle
    AB = 0.0_wp
    BB = 0.0_wp
    do j = 1, N
        do i = j, min(N, j+KD)
            AB(1+i-j, j) = A(i,j)
        end do
        do i = j, min(N, j+KB)
            BB(1+i-j, j) = B(i,j)
        end do
    end do
    AB0 = AB
    BB0 = BB
    Z_rf = 0.0_wp
    Q_rf = 0.0_wp
    call zhbgvx('V', 'A', 'L', N, KD, KB, AB, LDAB, BB, LDBB, Q_rf, N, 0.0_wp, 0.0_wp, 0, 0, &
                 0.0_wp, M_rf, W_rf, Z_rf, N, work, rwork, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0 .and. M_rf == N, "f77 zhbgvx failed (uplo = 'L')")
    AB = AB0
    BB = BB0
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_zhbgvx(AB, BB, W, uplo='L', z=Z, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(abs(Z) - abs(Z_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_zhbgvx (uplo = 'L')")

    ! Error paths
    call mfi_hbgvx(AB, BB, W, vl=0.5_wp, il=1, info=info_mfi)
    call assert(info_mfi == -1001, "mixed range bounds not rejected by mfi_hbgvx")

    call mfi_hbgvx(AB, BB, W, q=Q, info=info_mfi)
    call assert(info_mfi == -1001, "q without z not rejected by mfi_hbgvx")

    call mfi_hbgvx(AB, BB, W, z=Z(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short z not rejected by mfi_hbgvx")

    block
        complex(REAL64) :: BB3(3,N)
        BB3 = 0.0_wp
        call mfi_hbgvx(AB, BB3, W, info=info_mfi)
        call assert(info_mfi == -1001, "kb > ka not rejected by mfi_hbgvx")
    end block

    call mfi_hbgvx(AB, BB(:,1:1), W, info=info_mfi)
    call assert(info_mfi == -1001, "short bb not rejected by mfi_hbgvx")

    call mfi_hbgvx(AB, BB, W, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_hbgvx")

    M_mfi = -1
    call mfi_hbgvx(AB, BB, W, il=0, iu=N, m=M_mfi, info=info_mfi)
    call assert(info_mfi < 0 .and. M_mfi == 0, &
        "m not reset for LAPACK argument error in mfi_hbgvx")

    call mfi_hbgvx(AB, BB, W(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short w not rejected by mfi_hbgvx")

    call mfi_hbgvx(AB, BB, W, ifail=IFAIL(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ifail not rejected by mfi_hbgvx")

    call mfi_hbgvx(AB, BB, W, z=Z, q=Q(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short q not rejected by mfi_hbgvx")

    ! range = 'V': interval (2.5, 3.5]
    AB = AB0
    BB = BB0
    Z_rf = 0.0_wp
    call zhbgvx('V', 'V', 'L', N, KD, KB, AB, LDAB, BB, LDBB, Q_rf, N, 2.5_wp, 3.5_wp, 0, 0, &
                 0.0_wp, M_rf, W_rf, Z_rf, N, work, rwork, iwork, IFAIL_rf, info_rf)
    call assert(info_rf == 0 .and. M_rf > 0 .and. M_rf < N, "f77 zhbgvx failed (range = 'V')")
    AB = AB0
    BB = BB0
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_hbgvx(AB, BB, W, uplo='L', vl=2.5_wp, vu=3.5_wp, z=Z, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(W(1:M_rf) - W_rf(1:M_rf)) <= tol * max(1.0_wp, maxval(abs(W_rf(1:M_rf))))) .and. &
        all(abs(abs(Z(:,1:M_rf)) - abs(Z_rf(:,1:M_rf))) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_hbgvx (range = 'V')")

    ! n = 0 quick return
    block
        complex(REAL64) :: ABn(1,0), BBn(1,0), Zn(1,1)
        real(REAL64) :: Wn(1)
        integer :: inf0
        ABn = 0.0_wp
        BBn = 0.0_wp
        Zn = 0.0_wp
        Wn = 0.0_wp
        call mfi_hbgvx(ABn, BBn, Wn, z=Zn, info=inf0)
        call assert(inf0 == 0, "n = 0 failed for mfi_hbgvx")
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


