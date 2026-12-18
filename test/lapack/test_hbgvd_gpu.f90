  program test_hbgvd_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: chbgvd, zhbgvd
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
 call test_chbgvd_gpu 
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
        "testing [34mc[0m mfi_hbgvd ([32mGPU[0m) against [34mchbgvd[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zhbgvd_gpu 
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
        "testing [33mz[0m mfi_hbgvd ([32mGPU[0m) against [33mzhbgvd[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_chbgvd_gpu
    use f77_lapack, only: chbgvd, f77_hbgvd
    use mfi_blas
    use mfi_lapack, only: mfi_hbgvd, mfi_chbgvd

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, KD = 1, KB = 1, LDAB = KD + 1, LDBB = KB + 1
    complex(REAL32) :: A(N,N), B(N,N), AB(LDAB,N), AB_in(LDAB,N), BB(LDBB,N), BB0(LDBB,N)
    real(REAL32) :: W(N), W_rf(N), tol
    complex(REAL32) :: Z(N,N), Z_rf(N,N)
    complex(REAL32), allocatable :: work(:)
    real(REAL32), allocatable :: rwork(:)
    integer :: lrwork
    integer, allocatable :: iwork(:)
    integer :: info_rf, info_mfi, lwork, liwork, i, j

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

    ! Workspace queries through the f77 interface
    allocate(work(1))
    allocate(iwork(1))
    allocate(rwork(1))
    lwork = -1
    lrwork = -1
    liwork = -1
    call chbgvd('V', 'U', N, KD, KB, AB, LDAB, BB, LDBB, W_rf, Z_rf, N, work, lwork, rwork, &
                 lrwork, iwork, liwork, info_rf)
    call assert(info_rf == 0, "workspace query failed for chbgvd")
    lwork = int(real(work(1), wp))
    liwork = iwork(1)
    deallocate(work)
    deallocate(iwork)
    allocate(work(max(1, lwork)))
    allocate(iwork(max(1, liwork)))
    lrwork = int(rwork(1))
    deallocate(rwork)
    allocate(rwork(max(1, lrwork)))

    ! Reference: all eigenvalues and eigenvectors, uplo = 'U'
    AB_in = AB
    BB = BB0
    Z_rf = 0.0_wp
    call chbgvd('V', 'U', N, KD, KB, AB_in, LDAB, BB, LDBB, W_rf, Z_rf, N, work, lwork, rwork, &
                 lrwork, iwork, liwork, info_rf)
    call assert(info_rf == 0, "f77 chbgvd failed")

    ! mfi short form (eigenvalues only)
    AB_in = AB
    BB = BB0
    W = 0.0_wp
    call mfi_chbgvd(AB_in, BB, W, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))), &
        "different results for mfi_chbgvd")

    ! mfi full form: all eigenvalues and eigenvectors
    AB_in = AB
    BB = BB0
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_hbgvd(AB_in, BB, W, z=Z, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(abs(Z) - abs(Z_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_hbgvd (z)")
    call assert(maxval(abs(matmul(A, Z) - matmul(B, Z) * spread(W, 1, N))) <= &
        10.0_wp * tol * max(1.0_wp, maxval(abs(A)), maxval(abs(B))), &
        "eigenvector residual too large for mfi_hbgvd")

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
    BB0 = BB
    AB_in = AB
    BB = BB0
    Z_rf = 0.0_wp
    call chbgvd('V', 'L', N, KD, KB, AB_in, LDAB, BB, LDBB, W_rf, Z_rf, N, work, lwork, rwork, &
                 lrwork, iwork, liwork, info_rf)
    call assert(info_rf == 0, "f77 chbgvd failed (uplo = 'L')")
    AB_in = AB
    BB = BB0
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_hbgvd(AB_in, BB, W, uplo='L', z=Z, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(abs(Z) - abs(Z_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_hbgvd (uplo = 'L')")

    ! Error paths
    call mfi_hbgvd(AB_in, BB, W(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short w not rejected by mfi_hbgvd")

    call mfi_hbgvd(AB_in, BB, W, z=Z(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short z not rejected by mfi_hbgvd")

    block
        complex(REAL32) :: BB3(3,N)
        BB3 = 0.0_wp
        call mfi_hbgvd(AB_in, BB3, W, info=info_mfi)
        call assert(info_mfi == -1001, "kb > ka not rejected by mfi_hbgvd")
    end block

    call mfi_hbgvd(AB_in, BB(:,1:1), W, info=info_mfi)
    call assert(info_mfi == -1001, "short bb not rejected by mfi_hbgvd")

    call mfi_hbgvd(AB_in, BB, W, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_hbgvd")

    call mfi_hbgvd(AB_in(1:0,:), BB, W, info=info_mfi)
    call assert(info_mfi == -1001, "kd < 0 not rejected by mfi_hbgvd")

    ! n = 0 quick return
    block
        complex(REAL32) :: AB0(1,0), BB0n(1,0), Z0(1,1)
        real(REAL32) :: W0(1)
        integer :: inf0
        AB0 = 0.0_wp
        BB0n = 0.0_wp
        Z0 = 0.0_wp
        W0 = 0.0_wp
        call mfi_hbgvd(AB0, BB0n, W0, z=Z0, info=inf0)
        call assert(inf0 == 0, "n = 0 failed for mfi_hbgvd")
    end block

    deallocate(work)
    deallocate(iwork)
    deallocate(rwork)

    call mfi_force_cpu()
end subroutine
subroutine test_zhbgvd_gpu
    use f77_lapack, only: zhbgvd, f77_hbgvd
    use mfi_blas
    use mfi_lapack, only: mfi_hbgvd, mfi_zhbgvd

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, KD = 1, KB = 1, LDAB = KD + 1, LDBB = KB + 1
    complex(REAL64) :: A(N,N), B(N,N), AB(LDAB,N), AB_in(LDAB,N), BB(LDBB,N), BB0(LDBB,N)
    real(REAL64) :: W(N), W_rf(N), tol
    complex(REAL64) :: Z(N,N), Z_rf(N,N)
    complex(REAL64), allocatable :: work(:)
    real(REAL64), allocatable :: rwork(:)
    integer :: lrwork
    integer, allocatable :: iwork(:)
    integer :: info_rf, info_mfi, lwork, liwork, i, j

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

    ! Workspace queries through the f77 interface
    allocate(work(1))
    allocate(iwork(1))
    allocate(rwork(1))
    lwork = -1
    lrwork = -1
    liwork = -1
    call zhbgvd('V', 'U', N, KD, KB, AB, LDAB, BB, LDBB, W_rf, Z_rf, N, work, lwork, rwork, &
                 lrwork, iwork, liwork, info_rf)
    call assert(info_rf == 0, "workspace query failed for zhbgvd")
    lwork = int(real(work(1), wp))
    liwork = iwork(1)
    deallocate(work)
    deallocate(iwork)
    allocate(work(max(1, lwork)))
    allocate(iwork(max(1, liwork)))
    lrwork = int(rwork(1))
    deallocate(rwork)
    allocate(rwork(max(1, lrwork)))

    ! Reference: all eigenvalues and eigenvectors, uplo = 'U'
    AB_in = AB
    BB = BB0
    Z_rf = 0.0_wp
    call zhbgvd('V', 'U', N, KD, KB, AB_in, LDAB, BB, LDBB, W_rf, Z_rf, N, work, lwork, rwork, &
                 lrwork, iwork, liwork, info_rf)
    call assert(info_rf == 0, "f77 zhbgvd failed")

    ! mfi short form (eigenvalues only)
    AB_in = AB
    BB = BB0
    W = 0.0_wp
    call mfi_zhbgvd(AB_in, BB, W, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))), &
        "different results for mfi_zhbgvd")

    ! mfi full form: all eigenvalues and eigenvectors
    AB_in = AB
    BB = BB0
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_hbgvd(AB_in, BB, W, z=Z, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(abs(Z) - abs(Z_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_hbgvd (z)")
    call assert(maxval(abs(matmul(A, Z) - matmul(B, Z) * spread(W, 1, N))) <= &
        10.0_wp * tol * max(1.0_wp, maxval(abs(A)), maxval(abs(B))), &
        "eigenvector residual too large for mfi_hbgvd")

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
    BB0 = BB
    AB_in = AB
    BB = BB0
    Z_rf = 0.0_wp
    call zhbgvd('V', 'L', N, KD, KB, AB_in, LDAB, BB, LDBB, W_rf, Z_rf, N, work, lwork, rwork, &
                 lrwork, iwork, liwork, info_rf)
    call assert(info_rf == 0, "f77 zhbgvd failed (uplo = 'L')")
    AB_in = AB
    BB = BB0
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_hbgvd(AB_in, BB, W, uplo='L', z=Z, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(abs(Z) - abs(Z_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_hbgvd (uplo = 'L')")

    ! Error paths
    call mfi_hbgvd(AB_in, BB, W(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short w not rejected by mfi_hbgvd")

    call mfi_hbgvd(AB_in, BB, W, z=Z(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short z not rejected by mfi_hbgvd")

    block
        complex(REAL64) :: BB3(3,N)
        BB3 = 0.0_wp
        call mfi_hbgvd(AB_in, BB3, W, info=info_mfi)
        call assert(info_mfi == -1001, "kb > ka not rejected by mfi_hbgvd")
    end block

    call mfi_hbgvd(AB_in, BB(:,1:1), W, info=info_mfi)
    call assert(info_mfi == -1001, "short bb not rejected by mfi_hbgvd")

    call mfi_hbgvd(AB_in, BB, W, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_hbgvd")

    call mfi_hbgvd(AB_in(1:0,:), BB, W, info=info_mfi)
    call assert(info_mfi == -1001, "kd < 0 not rejected by mfi_hbgvd")

    ! n = 0 quick return
    block
        complex(REAL64) :: AB0(1,0), BB0n(1,0), Z0(1,1)
        real(REAL64) :: W0(1)
        integer :: inf0
        AB0 = 0.0_wp
        BB0n = 0.0_wp
        Z0 = 0.0_wp
        W0 = 0.0_wp
        call mfi_hbgvd(AB0, BB0n, W0, z=Z0, info=inf0)
        call assert(inf0 == 0, "n = 0 failed for mfi_hbgvd")
    end block

    deallocate(work)
    deallocate(iwork)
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


