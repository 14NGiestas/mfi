  program test_sprfs_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: ssprfs, dsprfs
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
 call test_ssprfs_gpu 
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
        "testing [31ms[0m mfi_sprfs ([32mGPU[0m) against [31mssprfs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dsprfs_gpu 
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
        "testing [32md[0m mfi_sprfs ([32mGPU[0m) against [32mdsprfs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_ssprfs_gpu
    use f77_lapack, only: ssprfs, ssptrf, ssptrs
    use mfi_blas
    use mfi_lapack, only: mfi_sprfs

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2, APN = N*(N+1)/2
    real(REAL32) :: A(N,N), AP(APN), AFP(APN)
    real(REAL32) :: B(N,NRHS)
    real(REAL32) :: X(N,NRHS), X_rf(N,NRHS), X_mfi(N,NRHS)
    real(REAL32) :: FERR_rf(NRHS), BERR_rf(NRHS), FERR(NRHS), BERR(NRHS)
    real(REAL32) :: work_rf(3*N)
    integer :: iwork_rf(N)
    integer :: IPIV(N)
    real(REAL32) :: tol
    integer :: info, info_rf, info_mfi, i, j, k

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    A(1,1) = 4.0_wp
    A(2,2) = -2.0_wp
    A(3,3) = 3.0_wp
    A(4,4) = 1.0_wp
    do i = 1, N-1
        A(i,i+1) = 1.0_wp
        A(i+1,i) = 1.0_wp
    end do
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i - j, wp) + 0.5_wp
        end do
    end do

    ! Upper triangle
    k = 0
    do j = 1, N
        do i = 1, j
            k = k + 1
            AP(k) = A(i,j)
        end do
    end do
    AFP = AP
    call ssptrf('U', N, AFP, IPIV, info)
    call assert(info == 0, "ssptrf failed")
    X = B
    call ssptrs('U', N, NRHS, AFP, IPIV, X, N, info)
    call assert(info == 0, "ssptrs failed")
    X = X + 0.01_wp * B
    X_rf = X
    call ssprfs('U', N, NRHS, AP, AFP, IPIV, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, iwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 ssprfs failed")
    X_mfi = X
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_sprfs(AP, AFP, B, X_mfi, IPIV, FERR, BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X_mfi - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_sprfs")

    ! Lower triangle
    k = 0
    do j = 1, N
        do i = j, N
            k = k + 1
            AP(k) = A(i,j)
        end do
    end do
    AFP = AP
    call ssptrf('L', N, AFP, IPIV, info)
    call assert(info == 0, "ssptrf failed (lower)")
    X = B
    call ssptrs('L', N, NRHS, AFP, IPIV, X, N, info)
    call assert(info == 0, "ssptrs failed (lower)")
    X = X + 0.01_wp * B
    X_rf = X
    call ssprfs('L', N, NRHS, AP, AFP, IPIV, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, iwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 ssprfs failed (lower)")
    X_mfi = X
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_sprfs(AP, AFP, B, X_mfi, IPIV, FERR, BERR, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X_mfi - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_sprfs (lower)")

    ! Error paths
    k = 0
    do j = 1, N
        do i = 1, j
            k = k + 1
            AP(k) = A(i,j)
        end do
    end do
    AFP = AP
    call ssptrf('U', N, AFP, IPIV, info)
    X = B
    call ssptrs('U', N, NRHS, AFP, IPIV, X, N, info)
    X_mfi = X + 0.01_wp * B
    call mfi_sprfs(AP, AFP(1:APN-1), B, X_mfi, IPIV, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short afp not rejected by mfi_sprfs")
    X_mfi = X + 0.01_wp * B
    call mfi_sprfs(AP, AFP, B(1:N-1,:), X_mfi, IPIV, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short b not rejected by mfi_sprfs")
    X_mfi = X + 0.01_wp * B
    call mfi_sprfs(AP, AFP, B, X_mfi, IPIV(1:N-1), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_sprfs")
    X_mfi = X + 0.01_wp * B
    call mfi_sprfs(AP, AFP, B, X_mfi(1:N-1,:), IPIV, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short x rows not rejected by mfi_sprfs")
    X_mfi = X + 0.01_wp * B
    call mfi_sprfs(AP, AFP, B, X_mfi(:,1:NRHS-1), IPIV, FERR(1:NRHS-1), BERR(1:NRHS-1), info=info_mfi)
    call assert(info_mfi == -1001, "short x cols/ferr/berr not rejected by mfi_sprfs")
    X_mfi = X + 0.01_wp * B
    call mfi_sprfs(AP, AFP, B, X_mfi, IPIV, FERR, BERR, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_sprfs")
    ! (inputs are not modified by mfi; x is only refined on success)

    call mfi_force_cpu()
end subroutine
subroutine test_dsprfs_gpu
    use f77_lapack, only: dsprfs, dsptrf, dsptrs
    use mfi_blas
    use mfi_lapack, only: mfi_sprfs

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2, APN = N*(N+1)/2
    real(REAL64) :: A(N,N), AP(APN), AFP(APN)
    real(REAL64) :: B(N,NRHS)
    real(REAL64) :: X(N,NRHS), X_rf(N,NRHS), X_mfi(N,NRHS)
    real(REAL64) :: FERR_rf(NRHS), BERR_rf(NRHS), FERR(NRHS), BERR(NRHS)
    real(REAL64) :: work_rf(3*N)
    integer :: iwork_rf(N)
    integer :: IPIV(N)
    real(REAL64) :: tol
    integer :: info, info_rf, info_mfi, i, j, k

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    A(1,1) = 4.0_wp
    A(2,2) = -2.0_wp
    A(3,3) = 3.0_wp
    A(4,4) = 1.0_wp
    do i = 1, N-1
        A(i,i+1) = 1.0_wp
        A(i+1,i) = 1.0_wp
    end do
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = real(i - j, wp) + 0.5_wp
        end do
    end do

    ! Upper triangle
    k = 0
    do j = 1, N
        do i = 1, j
            k = k + 1
            AP(k) = A(i,j)
        end do
    end do
    AFP = AP
    call dsptrf('U', N, AFP, IPIV, info)
    call assert(info == 0, "dsptrf failed")
    X = B
    call dsptrs('U', N, NRHS, AFP, IPIV, X, N, info)
    call assert(info == 0, "dsptrs failed")
    X = X + 0.01_wp * B
    X_rf = X
    call dsprfs('U', N, NRHS, AP, AFP, IPIV, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, iwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 dsprfs failed")
    X_mfi = X
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_sprfs(AP, AFP, B, X_mfi, IPIV, FERR, BERR, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X_mfi - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_sprfs")

    ! Lower triangle
    k = 0
    do j = 1, N
        do i = j, N
            k = k + 1
            AP(k) = A(i,j)
        end do
    end do
    AFP = AP
    call dsptrf('L', N, AFP, IPIV, info)
    call assert(info == 0, "dsptrf failed (lower)")
    X = B
    call dsptrs('L', N, NRHS, AFP, IPIV, X, N, info)
    call assert(info == 0, "dsptrs failed (lower)")
    X = X + 0.01_wp * B
    X_rf = X
    call dsprfs('L', N, NRHS, AP, AFP, IPIV, B, N, X_rf, N, FERR_rf, BERR_rf, work_rf, iwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 dsprfs failed (lower)")
    X_mfi = X
    FERR = -1.0_wp
    BERR = -1.0_wp
    call mfi_sprfs(AP, AFP, B, X_mfi, IPIV, FERR, BERR, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X_mfi - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))) .and. &
        all(abs(FERR - FERR_rf) <= tol * max(1.0_wp, maxval(abs(FERR_rf)))) .and. &
        all(abs(BERR - BERR_rf) <= tol * max(1.0_wp, maxval(abs(BERR_rf)))), &
        "different results for mfi_sprfs (lower)")

    ! Error paths
    k = 0
    do j = 1, N
        do i = 1, j
            k = k + 1
            AP(k) = A(i,j)
        end do
    end do
    AFP = AP
    call dsptrf('U', N, AFP, IPIV, info)
    X = B
    call dsptrs('U', N, NRHS, AFP, IPIV, X, N, info)
    X_mfi = X + 0.01_wp * B
    call mfi_sprfs(AP, AFP(1:APN-1), B, X_mfi, IPIV, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short afp not rejected by mfi_sprfs")
    X_mfi = X + 0.01_wp * B
    call mfi_sprfs(AP, AFP, B(1:N-1,:), X_mfi, IPIV, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short b not rejected by mfi_sprfs")
    X_mfi = X + 0.01_wp * B
    call mfi_sprfs(AP, AFP, B, X_mfi, IPIV(1:N-1), FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_sprfs")
    X_mfi = X + 0.01_wp * B
    call mfi_sprfs(AP, AFP, B, X_mfi(1:N-1,:), IPIV, FERR, BERR, info=info_mfi)
    call assert(info_mfi == -1001, "short x rows not rejected by mfi_sprfs")
    X_mfi = X + 0.01_wp * B
    call mfi_sprfs(AP, AFP, B, X_mfi(:,1:NRHS-1), IPIV, FERR(1:NRHS-1), BERR(1:NRHS-1), info=info_mfi)
    call assert(info_mfi == -1001, "short x cols/ferr/berr not rejected by mfi_sprfs")
    X_mfi = X + 0.01_wp * B
    call mfi_sprfs(AP, AFP, B, X_mfi, IPIV, FERR, BERR, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_sprfs")
    ! (inputs are not modified by mfi; x is only refined on success)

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


