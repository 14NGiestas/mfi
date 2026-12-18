  program test_hbgv_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: chbgv, zhbgv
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
 call test_chbgv_gpu 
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
        "testing [34mc[0m mfi_hbgv ([32mGPU[0m) against [34mchbgv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zhbgv_gpu 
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
        "testing [33mz[0m mfi_hbgv ([32mGPU[0m) against [33mzhbgv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_chbgv_gpu
    use f77_lapack, only: chbgv, f77_hbgv
    use mfi_blas
    use mfi_lapack, only: mfi_hbgv, mfi_chbgv

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, KA = 1, KB = 1, LDAB = KA + 1, LDBB = KB + 1
    complex(REAL32) :: AB(LDAB,N), AB0(LDAB,N), BB(LDBB,N), BB0(LDBB,N)
    complex(REAL32) :: A_full(N,N), B_full(N,N)
    real(REAL32) :: W(N), W_rf(N), tol
    complex(REAL32) :: Z(N,N), Z_rf(N,N)
    complex(REAL32) :: work(5*N)
    real(REAL32) :: rwork(5*N)
    integer :: info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Banded SPD A (ka = 1) and B (kb = 1), stored upper
    AB = 0.0_wp
    BB = 0.0_wp
    do j = 1, N
        AB(KA+1, j) = 10.0_wp + j
        BB(KB+1, j) = 2.0_wp + j
        if (j < N) then
            AB(KA, j+1) = 1.0_wp
            BB(KB, j+1) = 0.5_wp
        end if
    end do
    AB(KA, 2) = cmplx(1.0_wp, 0.5_wp, wp)
    AB0 = AB
    BB0 = BB

    ! Reference: all eigenvalues and eigenvectors
    AB = AB0
    BB = BB0
    Z_rf = 0.0_wp
    call chbgv('V', 'U', N, KA, KB, AB, LDAB, BB, LDBB, W_rf, Z_rf, N, work, &
                 rwork, info_rf)
    call assert(info_rf == 0, "f77 chbgv failed")

    ! mfi short form (eigenvalues only)
    AB = AB0
    BB = BB0
    W = 0.0_wp
    call mfi_chbgv(AB, BB, W, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))), &
        "different results for mfi_chbgv")

    ! mfi full form (eigenvalues and eigenvectors)
    AB = AB0
    BB = BB0
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_hbgv(AB, BB, W, z=Z, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(abs(Z) - abs(Z_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_hbgv (z)")

    ! Generalized eigenvector residual with the full matrices
    A_full = 0.0_wp
    B_full = 0.0_wp
    do j = 1, N
        do i = max(1, j-KA), j
            A_full(i,j) = AB0(KA+1+i-j, j)
            B_full(i,j) = BB0(KB+1+i-j, j)
        end do
    end do
    do j = 1, N
        do i = 1, j-1
            A_full(j,i) = conjg(A_full(i,j))
            B_full(j,i) = conjg(B_full(i,j))
        end do
    end do
    call assert(maxval(abs(matmul(A_full, Z) - matmul(B_full, Z) * spread(W, 1, N))) <= &
        10.0_wp * tol * max(1.0_wp, maxval(abs(A_full)), maxval(abs(B_full))), &
        "generalized eigenvector residual too large for mfi_hbgv")

    ! Lower triangle
    AB = 0.0_wp
    BB = 0.0_wp
    do j = 1, N
        AB(1, j) = 10.0_wp + j
        BB(1, j) = 2.0_wp + j
        if (j < N) then
            AB(2, j) = 1.0_wp
            BB(2, j) = 0.5_wp
        end if
    end do
    AB0 = AB
    BB0 = BB
    Z_rf = 0.0_wp
    call chbgv('V', 'L', N, KA, KB, AB, LDAB, BB, LDBB, W_rf, Z_rf, N, work, &
                 rwork, info_rf)
    call assert(info_rf == 0, "f77 chbgv failed (uplo = 'L')")
    AB = AB0
    BB = BB0
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_hbgv(AB, BB, W, uplo='L', z=Z, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(abs(Z) - abs(Z_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_hbgv (uplo = 'L')")

    ! Error paths
    AB = AB0
    BB = BB0
    call mfi_hbgv(AB, BB, W, ka=1, kb=2, info=info_mfi)
    call assert(info_mfi == -1001, "kb > ka not rejected by mfi_hbgv")

    call mfi_hbgv(AB, BB, W(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short w not rejected by mfi_hbgv")

    call mfi_hbgv(AB, BB, W, z=Z(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short z not rejected by mfi_hbgv")

    call mfi_hbgv(AB, BB, W, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_hbgv")

    call mfi_hbgv(AB, BB, W, ka=2, info=info_mfi)
    call assert(info_mfi == -1001, "ka > ldab-1 not rejected by mfi_hbgv")

    ! n = 0 quick return
    block
        complex(REAL32) :: ABn(1,0), BBn(1,0)
        real(REAL32) :: Wn(1)
        integer :: inf0
        ABn = 0.0_wp
        BBn = 0.0_wp
        Wn = 0.0_wp
        call mfi_hbgv(ABn, BBn, Wn, info=inf0)
        call assert(inf0 == 0, "n = 0 failed for mfi_hbgv")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zhbgv_gpu
    use f77_lapack, only: zhbgv, f77_hbgv
    use mfi_blas
    use mfi_lapack, only: mfi_hbgv, mfi_zhbgv

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, KA = 1, KB = 1, LDAB = KA + 1, LDBB = KB + 1
    complex(REAL64) :: AB(LDAB,N), AB0(LDAB,N), BB(LDBB,N), BB0(LDBB,N)
    complex(REAL64) :: A_full(N,N), B_full(N,N)
    real(REAL64) :: W(N), W_rf(N), tol
    complex(REAL64) :: Z(N,N), Z_rf(N,N)
    complex(REAL64) :: work(5*N)
    real(REAL64) :: rwork(5*N)
    integer :: info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Banded SPD A (ka = 1) and B (kb = 1), stored upper
    AB = 0.0_wp
    BB = 0.0_wp
    do j = 1, N
        AB(KA+1, j) = 10.0_wp + j
        BB(KB+1, j) = 2.0_wp + j
        if (j < N) then
            AB(KA, j+1) = 1.0_wp
            BB(KB, j+1) = 0.5_wp
        end if
    end do
    AB(KA, 2) = cmplx(1.0_wp, 0.5_wp, wp)
    AB0 = AB
    BB0 = BB

    ! Reference: all eigenvalues and eigenvectors
    AB = AB0
    BB = BB0
    Z_rf = 0.0_wp
    call zhbgv('V', 'U', N, KA, KB, AB, LDAB, BB, LDBB, W_rf, Z_rf, N, work, &
                 rwork, info_rf)
    call assert(info_rf == 0, "f77 zhbgv failed")

    ! mfi short form (eigenvalues only)
    AB = AB0
    BB = BB0
    W = 0.0_wp
    call mfi_zhbgv(AB, BB, W, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))), &
        "different results for mfi_zhbgv")

    ! mfi full form (eigenvalues and eigenvectors)
    AB = AB0
    BB = BB0
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_hbgv(AB, BB, W, z=Z, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(abs(Z) - abs(Z_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_hbgv (z)")

    ! Generalized eigenvector residual with the full matrices
    A_full = 0.0_wp
    B_full = 0.0_wp
    do j = 1, N
        do i = max(1, j-KA), j
            A_full(i,j) = AB0(KA+1+i-j, j)
            B_full(i,j) = BB0(KB+1+i-j, j)
        end do
    end do
    do j = 1, N
        do i = 1, j-1
            A_full(j,i) = conjg(A_full(i,j))
            B_full(j,i) = conjg(B_full(i,j))
        end do
    end do
    call assert(maxval(abs(matmul(A_full, Z) - matmul(B_full, Z) * spread(W, 1, N))) <= &
        10.0_wp * tol * max(1.0_wp, maxval(abs(A_full)), maxval(abs(B_full))), &
        "generalized eigenvector residual too large for mfi_hbgv")

    ! Lower triangle
    AB = 0.0_wp
    BB = 0.0_wp
    do j = 1, N
        AB(1, j) = 10.0_wp + j
        BB(1, j) = 2.0_wp + j
        if (j < N) then
            AB(2, j) = 1.0_wp
            BB(2, j) = 0.5_wp
        end if
    end do
    AB0 = AB
    BB0 = BB
    Z_rf = 0.0_wp
    call zhbgv('V', 'L', N, KA, KB, AB, LDAB, BB, LDBB, W_rf, Z_rf, N, work, &
                 rwork, info_rf)
    call assert(info_rf == 0, "f77 zhbgv failed (uplo = 'L')")
    AB = AB0
    BB = BB0
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_hbgv(AB, BB, W, uplo='L', z=Z, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(abs(Z) - abs(Z_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_hbgv (uplo = 'L')")

    ! Error paths
    AB = AB0
    BB = BB0
    call mfi_hbgv(AB, BB, W, ka=1, kb=2, info=info_mfi)
    call assert(info_mfi == -1001, "kb > ka not rejected by mfi_hbgv")

    call mfi_hbgv(AB, BB, W(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short w not rejected by mfi_hbgv")

    call mfi_hbgv(AB, BB, W, z=Z(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short z not rejected by mfi_hbgv")

    call mfi_hbgv(AB, BB, W, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_hbgv")

    call mfi_hbgv(AB, BB, W, ka=2, info=info_mfi)
    call assert(info_mfi == -1001, "ka > ldab-1 not rejected by mfi_hbgv")

    ! n = 0 quick return
    block
        complex(REAL64) :: ABn(1,0), BBn(1,0)
        real(REAL64) :: Wn(1)
        integer :: inf0
        ABn = 0.0_wp
        BBn = 0.0_wp
        Wn = 0.0_wp
        call mfi_hbgv(ABn, BBn, Wn, info=inf0)
        call assert(inf0 == 0, "n = 0 failed for mfi_hbgv")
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


