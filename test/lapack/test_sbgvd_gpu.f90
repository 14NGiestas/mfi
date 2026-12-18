  program test_sbgvd_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: ssbgvd, dsbgvd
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
 call test_ssbgvd_gpu 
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
        "testing [31ms[0m mfi_sbgvd ([32mGPU[0m) against [31mssbgvd[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dsbgvd_gpu 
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
        "testing [32md[0m mfi_sbgvd ([32mGPU[0m) against [32mdsbgvd[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_ssbgvd_gpu
    use f77_lapack, only: ssbgvd, f77_sbgvd
    use mfi_blas
    use mfi_lapack, only: mfi_sbgvd, mfi_ssbgvd

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, KD = 1, KB = 1, LDAB = KD + 1, LDBB = KB + 1
    real(REAL32) :: A(N,N), B(N,N), AB(LDAB,N), AB_in(LDAB,N), BB(LDBB,N), BB0(LDBB,N)
    real(REAL32) :: W(N), W_rf(N), tol
    real(REAL32) :: Z(N,N), Z_rf(N,N)
    real(REAL32), allocatable :: work(:)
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
    lwork = -1
    liwork = -1
    call ssbgvd('V', 'U', N, KD, KB, AB, LDAB, BB, LDBB, W_rf, Z_rf, N, work, lwork, iwork, &
                 liwork, info_rf)
    call assert(info_rf == 0, "workspace query failed for ssbgvd")
    lwork = int(real(work(1), wp))
    liwork = iwork(1)
    deallocate(work)
    deallocate(iwork)
    allocate(work(max(1, lwork)))
    allocate(iwork(max(1, liwork)))

    ! Reference: all eigenvalues and eigenvectors, uplo = 'U'
    AB_in = AB
    BB = BB0
    Z_rf = 0.0_wp
    call ssbgvd('V', 'U', N, KD, KB, AB_in, LDAB, BB, LDBB, W_rf, Z_rf, N, work, lwork, iwork, &
                 liwork, info_rf)
    call assert(info_rf == 0, "f77 ssbgvd failed")

    ! mfi short form (eigenvalues only)
    AB_in = AB
    BB = BB0
    W = 0.0_wp
    call mfi_ssbgvd(AB_in, BB, W, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))), &
        "different results for mfi_ssbgvd")

    ! mfi full form: all eigenvalues and eigenvectors
    AB_in = AB
    BB = BB0
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_sbgvd(AB_in, BB, W, z=Z, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(abs(Z) - abs(Z_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_sbgvd (z)")
    call assert(maxval(abs(matmul(A, Z) - matmul(B, Z) * spread(W, 1, N))) <= &
        10.0_wp * tol * max(1.0_wp, maxval(abs(A)), maxval(abs(B))), &
        "eigenvector residual too large for mfi_sbgvd")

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
    call ssbgvd('V', 'L', N, KD, KB, AB_in, LDAB, BB, LDBB, W_rf, Z_rf, N, work, lwork, iwork, &
                 liwork, info_rf)
    call assert(info_rf == 0, "f77 ssbgvd failed (uplo = 'L')")
    AB_in = AB
    BB = BB0
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_sbgvd(AB_in, BB, W, uplo='L', z=Z, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(abs(Z) - abs(Z_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_sbgvd (uplo = 'L')")

    ! Error paths
    call mfi_sbgvd(AB_in, BB, W(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short w not rejected by mfi_sbgvd")

    call mfi_sbgvd(AB_in, BB, W, z=Z(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short z not rejected by mfi_sbgvd")

    block
        real(REAL32) :: BB3(3,N)
        BB3 = 0.0_wp
        call mfi_sbgvd(AB_in, BB3, W, info=info_mfi)
        call assert(info_mfi == -1001, "kb > ka not rejected by mfi_sbgvd")
    end block

    call mfi_sbgvd(AB_in, BB(:,1:1), W, info=info_mfi)
    call assert(info_mfi == -1001, "short bb not rejected by mfi_sbgvd")

    call mfi_sbgvd(AB_in, BB, W, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_sbgvd")

    call mfi_sbgvd(AB_in(1:0,:), BB, W, info=info_mfi)
    call assert(info_mfi == -1001, "kd < 0 not rejected by mfi_sbgvd")

    ! n = 0 quick return
    block
        real(REAL32) :: AB0(1,0), BB0n(1,0), Z0(1,1)
        real(REAL32) :: W0(1)
        integer :: inf0
        AB0 = 0.0_wp
        BB0n = 0.0_wp
        Z0 = 0.0_wp
        W0 = 0.0_wp
        call mfi_sbgvd(AB0, BB0n, W0, z=Z0, info=inf0)
        call assert(inf0 == 0, "n = 0 failed for mfi_sbgvd")
    end block

    deallocate(work)
    deallocate(iwork)

    call mfi_force_cpu()
end subroutine
subroutine test_dsbgvd_gpu
    use f77_lapack, only: dsbgvd, f77_sbgvd
    use mfi_blas
    use mfi_lapack, only: mfi_sbgvd, mfi_dsbgvd

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, KD = 1, KB = 1, LDAB = KD + 1, LDBB = KB + 1
    real(REAL64) :: A(N,N), B(N,N), AB(LDAB,N), AB_in(LDAB,N), BB(LDBB,N), BB0(LDBB,N)
    real(REAL64) :: W(N), W_rf(N), tol
    real(REAL64) :: Z(N,N), Z_rf(N,N)
    real(REAL64), allocatable :: work(:)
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
    lwork = -1
    liwork = -1
    call dsbgvd('V', 'U', N, KD, KB, AB, LDAB, BB, LDBB, W_rf, Z_rf, N, work, lwork, iwork, &
                 liwork, info_rf)
    call assert(info_rf == 0, "workspace query failed for dsbgvd")
    lwork = int(real(work(1), wp))
    liwork = iwork(1)
    deallocate(work)
    deallocate(iwork)
    allocate(work(max(1, lwork)))
    allocate(iwork(max(1, liwork)))

    ! Reference: all eigenvalues and eigenvectors, uplo = 'U'
    AB_in = AB
    BB = BB0
    Z_rf = 0.0_wp
    call dsbgvd('V', 'U', N, KD, KB, AB_in, LDAB, BB, LDBB, W_rf, Z_rf, N, work, lwork, iwork, &
                 liwork, info_rf)
    call assert(info_rf == 0, "f77 dsbgvd failed")

    ! mfi short form (eigenvalues only)
    AB_in = AB
    BB = BB0
    W = 0.0_wp
    call mfi_dsbgvd(AB_in, BB, W, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))), &
        "different results for mfi_dsbgvd")

    ! mfi full form: all eigenvalues and eigenvectors
    AB_in = AB
    BB = BB0
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_sbgvd(AB_in, BB, W, z=Z, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(abs(Z) - abs(Z_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_sbgvd (z)")
    call assert(maxval(abs(matmul(A, Z) - matmul(B, Z) * spread(W, 1, N))) <= &
        10.0_wp * tol * max(1.0_wp, maxval(abs(A)), maxval(abs(B))), &
        "eigenvector residual too large for mfi_sbgvd")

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
    call dsbgvd('V', 'L', N, KD, KB, AB_in, LDAB, BB, LDBB, W_rf, Z_rf, N, work, lwork, iwork, &
                 liwork, info_rf)
    call assert(info_rf == 0, "f77 dsbgvd failed (uplo = 'L')")
    AB_in = AB
    BB = BB0
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_sbgvd(AB_in, BB, W, uplo='L', z=Z, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(abs(Z) - abs(Z_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_sbgvd (uplo = 'L')")

    ! Error paths
    call mfi_sbgvd(AB_in, BB, W(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short w not rejected by mfi_sbgvd")

    call mfi_sbgvd(AB_in, BB, W, z=Z(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short z not rejected by mfi_sbgvd")

    block
        real(REAL64) :: BB3(3,N)
        BB3 = 0.0_wp
        call mfi_sbgvd(AB_in, BB3, W, info=info_mfi)
        call assert(info_mfi == -1001, "kb > ka not rejected by mfi_sbgvd")
    end block

    call mfi_sbgvd(AB_in, BB(:,1:1), W, info=info_mfi)
    call assert(info_mfi == -1001, "short bb not rejected by mfi_sbgvd")

    call mfi_sbgvd(AB_in, BB, W, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_sbgvd")

    call mfi_sbgvd(AB_in(1:0,:), BB, W, info=info_mfi)
    call assert(info_mfi == -1001, "kd < 0 not rejected by mfi_sbgvd")

    ! n = 0 quick return
    block
        real(REAL64) :: AB0(1,0), BB0n(1,0), Z0(1,1)
        real(REAL64) :: W0(1)
        integer :: inf0
        AB0 = 0.0_wp
        BB0n = 0.0_wp
        Z0 = 0.0_wp
        W0 = 0.0_wp
        call mfi_sbgvd(AB0, BB0n, W0, z=Z0, info=inf0)
        call assert(inf0 == 0, "n = 0 failed for mfi_sbgvd")
    end block

    deallocate(work)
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


