  program test_sbevd_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: ssbevd, dsbevd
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
 call test_ssbevd_gpu 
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
        "testing [31ms[0m mfi_sbevd ([32mGPU[0m) against [31mssbevd[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dsbevd_gpu 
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
        "testing [32md[0m mfi_sbevd ([32mGPU[0m) against [32mdsbevd[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_ssbevd_gpu
    use f77_lapack, only: ssbevd, f77_sbevd
    use mfi_blas
    use mfi_lapack, only: mfi_sbevd, mfi_ssbevd

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, KD = 1, LDAB = KD + 1
    real(REAL32) :: A(N,N), AB(LDAB,N), AB_in(LDAB,N)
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

    ! Workspace queries through the f77 interface
    allocate(work(1))
    allocate(iwork(1))
    lwork = -1
    liwork = -1
    call ssbevd('V', 'U', N, KD, AB, LDAB, W_rf, Z_rf, N, work, lwork, iwork, &
                 liwork, info_rf)
    call assert(info_rf == 0, "workspace query failed for ssbevd")
    lwork = int(real(work(1), wp))
    liwork = iwork(1)
    deallocate(work)
    deallocate(iwork)
    allocate(work(max(1, lwork)))
    allocate(iwork(max(1, liwork)))

    ! Reference: all eigenvalues and eigenvectors, uplo = 'U'
    AB_in = AB
    Z_rf = 0.0_wp
    call ssbevd('V', 'U', N, KD, AB_in, LDAB, W_rf, Z_rf, N, work, lwork, iwork, &
                 liwork, info_rf)
    call assert(info_rf == 0, "f77 ssbevd failed")

    ! mfi short form (eigenvalues only)
    AB_in = AB
    W = 0.0_wp
    call mfi_ssbevd(AB_in, W, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))), &
        "different results for mfi_ssbevd")

    ! mfi full form: all eigenvalues and eigenvectors
    AB_in = AB
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_sbevd(AB_in, W, z=Z, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(abs(Z) - abs(Z_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_sbevd (z)")
    call assert(maxval(abs(matmul(A, Z) - Z * spread(W, 1, N))) <= &
        tol * max(1.0_wp, maxval(abs(A))), &
        "eigenvector residual too large for mfi_sbevd")

    ! Lower triangle
    AB = 0.0_wp
    do j = 1, N
        do i = j, min(N, j+KD)
            AB(1+i-j, j) = A(i,j)
        end do
    end do
    AB_in = AB
    Z_rf = 0.0_wp
    call ssbevd('V', 'L', N, KD, AB_in, LDAB, W_rf, Z_rf, N, work, lwork, iwork, &
                 liwork, info_rf)
    call assert(info_rf == 0, "f77 ssbevd failed (uplo = 'L')")
    AB_in = AB
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_sbevd(AB_in, W, uplo='L', z=Z, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(abs(Z) - abs(Z_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_sbevd (uplo = 'L')")

    ! Error paths
    call mfi_sbevd(AB_in, W(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short w not rejected by mfi_sbevd")

    call mfi_sbevd(AB_in, W, z=Z(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short z not rejected by mfi_sbevd")

    call mfi_sbevd(AB_in, W, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_sbevd")

    call mfi_sbevd(AB_in(1:0,:), W, info=info_mfi)
    call assert(info_mfi == -1001, "kd < 0 not rejected by mfi_sbevd")

    ! n = 0 quick return
    block
        real(REAL32) :: AB0(1,0), Z0(1,1)
        real(REAL32) :: W0(1)
        integer :: inf0
        AB0 = 0.0_wp
        Z0 = 0.0_wp
        W0 = 0.0_wp
        call mfi_sbevd(AB0, W0, z=Z0, info=inf0)
        call assert(inf0 == 0, "n = 0 failed for mfi_sbevd")
    end block

    deallocate(work)
    deallocate(iwork)

    call mfi_force_cpu()
end subroutine
subroutine test_dsbevd_gpu
    use f77_lapack, only: dsbevd, f77_sbevd
    use mfi_blas
    use mfi_lapack, only: mfi_sbevd, mfi_dsbevd

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, KD = 1, LDAB = KD + 1
    real(REAL64) :: A(N,N), AB(LDAB,N), AB_in(LDAB,N)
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

    ! Workspace queries through the f77 interface
    allocate(work(1))
    allocate(iwork(1))
    lwork = -1
    liwork = -1
    call dsbevd('V', 'U', N, KD, AB, LDAB, W_rf, Z_rf, N, work, lwork, iwork, &
                 liwork, info_rf)
    call assert(info_rf == 0, "workspace query failed for dsbevd")
    lwork = int(real(work(1), wp))
    liwork = iwork(1)
    deallocate(work)
    deallocate(iwork)
    allocate(work(max(1, lwork)))
    allocate(iwork(max(1, liwork)))

    ! Reference: all eigenvalues and eigenvectors, uplo = 'U'
    AB_in = AB
    Z_rf = 0.0_wp
    call dsbevd('V', 'U', N, KD, AB_in, LDAB, W_rf, Z_rf, N, work, lwork, iwork, &
                 liwork, info_rf)
    call assert(info_rf == 0, "f77 dsbevd failed")

    ! mfi short form (eigenvalues only)
    AB_in = AB
    W = 0.0_wp
    call mfi_dsbevd(AB_in, W, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))), &
        "different results for mfi_dsbevd")

    ! mfi full form: all eigenvalues and eigenvectors
    AB_in = AB
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_sbevd(AB_in, W, z=Z, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(abs(Z) - abs(Z_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_sbevd (z)")
    call assert(maxval(abs(matmul(A, Z) - Z * spread(W, 1, N))) <= &
        tol * max(1.0_wp, maxval(abs(A))), &
        "eigenvector residual too large for mfi_sbevd")

    ! Lower triangle
    AB = 0.0_wp
    do j = 1, N
        do i = j, min(N, j+KD)
            AB(1+i-j, j) = A(i,j)
        end do
    end do
    AB_in = AB
    Z_rf = 0.0_wp
    call dsbevd('V', 'L', N, KD, AB_in, LDAB, W_rf, Z_rf, N, work, lwork, iwork, &
                 liwork, info_rf)
    call assert(info_rf == 0, "f77 dsbevd failed (uplo = 'L')")
    AB_in = AB
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_sbevd(AB_in, W, uplo='L', z=Z, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(abs(Z) - abs(Z_rf)) <= tol * max(1.0_wp, maxval(abs(Z_rf)))), &
        "different results for mfi_sbevd (uplo = 'L')")

    ! Error paths
    call mfi_sbevd(AB_in, W(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short w not rejected by mfi_sbevd")

    call mfi_sbevd(AB_in, W, z=Z(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short z not rejected by mfi_sbevd")

    call mfi_sbevd(AB_in, W, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_sbevd")

    call mfi_sbevd(AB_in(1:0,:), W, info=info_mfi)
    call assert(info_mfi == -1001, "kd < 0 not rejected by mfi_sbevd")

    ! n = 0 quick return
    block
        real(REAL64) :: AB0(1,0), Z0(1,1)
        real(REAL64) :: W0(1)
        integer :: inf0
        AB0 = 0.0_wp
        Z0 = 0.0_wp
        W0 = 0.0_wp
        call mfi_sbevd(AB0, W0, z=Z0, info=inf0)
        call assert(inf0 == 0, "n = 0 failed for mfi_sbevd")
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


