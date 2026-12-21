  program test_getc2_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sgetc2, dgetc2, cgetc2, zgetc2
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
 call test_sgetc2_gpu 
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
        "testing [31ms[0m mfi_getc2 ([32mGPU[0m) against [31msgetc2[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dgetc2_gpu 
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
        "testing [32md[0m mfi_getc2 ([32mGPU[0m) against [32mdgetc2[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cgetc2_gpu 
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
        "testing [34mc[0m mfi_getc2 ([32mGPU[0m) against [34mcgetc2[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zgetc2_gpu 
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
        "testing [33mz[0m mfi_getc2 ([32mGPU[0m) against [33mzgetc2[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sgetc2_gpu
    use f77_lapack, only: sgetc2, sgesc2
    use mfi_blas
    use mfi_lapack, only: mfi_getc2, mfi_sgesc2

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    real(REAL32) :: A(N,N), A_rf(N,N), A_mfi(N,N), A_orig(N,N)
    integer :: IPIV_orig(N), JPIV_orig(N)
    real(REAL32) :: RHS(N), RHS_rf(N), RHS_mfi(N)
    real(REAL32) :: A2(2,2), A2_orig(2,2), A2_mfi(2,2)
    integer :: IPIV(N), JPIV(N), IPIV_rf(N), JPIV_rf(N)
    integer :: IPIV2(2), JPIV2(2), IPIV2_mfi(2), JPIV2_mfi(2)
    real(REAL32) :: SCALE_rf, SCALE_mfi, tol
    integer :: info_rf, info_mfi, i

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    do i = 1, N
        A(i,i) = real(i + 3, wp)
    end do
    A(1,2) = 1.0_wp
    A(2,3) = -0.5_wp
    A(3,4) = 0.25_wp
    A(4,1) = 0.75_wp
    A(2,1) = -0.25_wp
    do i = 1, N
        RHS(i) = real(i, wp) - 1.5_wp
    end do

    ! getc2 reference
    A_rf = A
    call sgetc2(N, A_rf, N, IPIV_rf, JPIV_rf, info_rf)
    call assert(info_rf == 0, "f77 sgetc2 failed")

    ! getc2 mfi
    A_mfi = A
    call mfi_getc2(A_mfi, IPIV, JPIV, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(IPIV == IPIV_rf) .and. all(JPIV == JPIV_rf) .and. &
        all(abs(A_mfi - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "different results for mfi_getc2")

    A_orig = A_rf
    IPIV_orig = IPIV_rf
    JPIV_orig = JPIV_rf

    ! gesc2 reference
    RHS_rf = RHS
    call sgesc2(N, A_rf, N, RHS_rf, IPIV_rf, JPIV_rf, SCALE_rf)

    ! gesc2 mfi
    RHS_mfi = RHS
    call mfi_sgesc2(A_rf, RHS_mfi, IPIV_rf, JPIV_rf, SCALE_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        abs(SCALE_mfi - SCALE_rf) <= tol * max(1.0_wp, abs(SCALE_rf)) .and. &
        all(abs(RHS_mfi - RHS_rf) <= tol * max(1.0_wp, maxval(abs(RHS_rf)))), &
        "different results for mfi_sgesc2")

    ! Residual: A * x = scale * b
    call assert(maxval(abs(matmul(A, RHS_mfi) - SCALE_mfi * RHS)) <= &
        tol * max(1.0_wp, maxval(abs(RHS))), "mfi_sgesc2: bad residual")

    ! Singular matrix: info = i
    A2 = 0.0_wp
    A2(1,1) = 1.0_wp
    A2(1,2) = 2.0_wp
    A2(2,1) = 2.0_wp
    A2(2,2) = 4.0_wp
    A2_orig = A2
    call sgetc2(2, A2, 2, IPIV2, JPIV2, info_rf)
    A2_mfi = A2_orig
    call mfi_getc2(A2_mfi, IPIV2_mfi, JPIV2_mfi, info=info_mfi)
    call assert(info_rf > 0 .and. info_mfi == info_rf .and. &
        all(IPIV2 == IPIV2_mfi) .and. all(JPIV2 == JPIV2_mfi) .and. &
        all(abs(A2_mfi - A2) <= tol * max(1.0_wp, maxval(abs(A2)))), &
        "singular matrix not reported by mfi_getc2")

    ! Error paths
    A_mfi = A
    call mfi_getc2(A_mfi, IPIV(1:N-1), JPIV, info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_getc2")
    call mfi_getc2(A_mfi, IPIV, JPIV(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short jpiv not rejected by mfi_getc2")
    call mfi_getc2(A_mfi(1:N-1,:), IPIV, JPIV, info=info_mfi)
    call assert(info_mfi == -1001, "short a not rejected by mfi_getc2")

    RHS_mfi = RHS
    call mfi_sgesc2(A_rf, RHS_mfi(1:N-1), IPIV_rf, JPIV_rf, SCALE_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short rhs not rejected by mfi_sgesc2")
    RHS_mfi = RHS
    call mfi_sgesc2(A_rf, RHS_mfi, IPIV_rf(1:N-1), JPIV_rf, SCALE_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_sgesc2")
    RHS_mfi = RHS
    call mfi_sgesc2(A_rf, RHS_mfi, IPIV_rf, JPIV_rf(1:N-1), SCALE_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short jpiv not rejected by mfi_sgesc2")
    RHS_mfi = RHS
    call mfi_sgesc2(A_rf(1:N-1,:), RHS_mfi, IPIV_rf, JPIV_rf, SCALE_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short a not rejected by mfi_sgesc2")
    call assert(all(A_rf == A_orig) .and. all(IPIV_rf == IPIV_orig) .and. &
        all(JPIV_rf == JPIV_orig) .and. all(RHS_mfi == RHS), &
        "a, pivots or rhs modified by mfi_sgesc2 on error")

    ! n = 0
    call mfi_getc2(A(1:0,1:0), IPIV(1:0), JPIV(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_getc2")
    call mfi_sgesc2(A(1:0,1:0), RHS(1:0), IPIV(1:0), JPIV(1:0), SCALE_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. SCALE_mfi == 1.0_wp, "n = 0 not handled by mfi_sgesc2")

    call mfi_force_cpu()
end subroutine
subroutine test_dgetc2_gpu
    use f77_lapack, only: dgetc2, dgesc2
    use mfi_blas
    use mfi_lapack, only: mfi_getc2, mfi_dgesc2

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    real(REAL64) :: A(N,N), A_rf(N,N), A_mfi(N,N), A_orig(N,N)
    integer :: IPIV_orig(N), JPIV_orig(N)
    real(REAL64) :: RHS(N), RHS_rf(N), RHS_mfi(N)
    real(REAL64) :: A2(2,2), A2_orig(2,2), A2_mfi(2,2)
    integer :: IPIV(N), JPIV(N), IPIV_rf(N), JPIV_rf(N)
    integer :: IPIV2(2), JPIV2(2), IPIV2_mfi(2), JPIV2_mfi(2)
    real(REAL64) :: SCALE_rf, SCALE_mfi, tol
    integer :: info_rf, info_mfi, i

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    do i = 1, N
        A(i,i) = real(i + 3, wp)
    end do
    A(1,2) = 1.0_wp
    A(2,3) = -0.5_wp
    A(3,4) = 0.25_wp
    A(4,1) = 0.75_wp
    A(2,1) = -0.25_wp
    do i = 1, N
        RHS(i) = real(i, wp) - 1.5_wp
    end do

    ! getc2 reference
    A_rf = A
    call dgetc2(N, A_rf, N, IPIV_rf, JPIV_rf, info_rf)
    call assert(info_rf == 0, "f77 dgetc2 failed")

    ! getc2 mfi
    A_mfi = A
    call mfi_getc2(A_mfi, IPIV, JPIV, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(IPIV == IPIV_rf) .and. all(JPIV == JPIV_rf) .and. &
        all(abs(A_mfi - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "different results for mfi_getc2")

    A_orig = A_rf
    IPIV_orig = IPIV_rf
    JPIV_orig = JPIV_rf

    ! gesc2 reference
    RHS_rf = RHS
    call dgesc2(N, A_rf, N, RHS_rf, IPIV_rf, JPIV_rf, SCALE_rf)

    ! gesc2 mfi
    RHS_mfi = RHS
    call mfi_dgesc2(A_rf, RHS_mfi, IPIV_rf, JPIV_rf, SCALE_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        abs(SCALE_mfi - SCALE_rf) <= tol * max(1.0_wp, abs(SCALE_rf)) .and. &
        all(abs(RHS_mfi - RHS_rf) <= tol * max(1.0_wp, maxval(abs(RHS_rf)))), &
        "different results for mfi_dgesc2")

    ! Residual: A * x = scale * b
    call assert(maxval(abs(matmul(A, RHS_mfi) - SCALE_mfi * RHS)) <= &
        tol * max(1.0_wp, maxval(abs(RHS))), "mfi_dgesc2: bad residual")

    ! Singular matrix: info = i
    A2 = 0.0_wp
    A2(1,1) = 1.0_wp
    A2(1,2) = 2.0_wp
    A2(2,1) = 2.0_wp
    A2(2,2) = 4.0_wp
    A2_orig = A2
    call dgetc2(2, A2, 2, IPIV2, JPIV2, info_rf)
    A2_mfi = A2_orig
    call mfi_getc2(A2_mfi, IPIV2_mfi, JPIV2_mfi, info=info_mfi)
    call assert(info_rf > 0 .and. info_mfi == info_rf .and. &
        all(IPIV2 == IPIV2_mfi) .and. all(JPIV2 == JPIV2_mfi) .and. &
        all(abs(A2_mfi - A2) <= tol * max(1.0_wp, maxval(abs(A2)))), &
        "singular matrix not reported by mfi_getc2")

    ! Error paths
    A_mfi = A
    call mfi_getc2(A_mfi, IPIV(1:N-1), JPIV, info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_getc2")
    call mfi_getc2(A_mfi, IPIV, JPIV(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short jpiv not rejected by mfi_getc2")
    call mfi_getc2(A_mfi(1:N-1,:), IPIV, JPIV, info=info_mfi)
    call assert(info_mfi == -1001, "short a not rejected by mfi_getc2")

    RHS_mfi = RHS
    call mfi_dgesc2(A_rf, RHS_mfi(1:N-1), IPIV_rf, JPIV_rf, SCALE_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short rhs not rejected by mfi_dgesc2")
    RHS_mfi = RHS
    call mfi_dgesc2(A_rf, RHS_mfi, IPIV_rf(1:N-1), JPIV_rf, SCALE_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_dgesc2")
    RHS_mfi = RHS
    call mfi_dgesc2(A_rf, RHS_mfi, IPIV_rf, JPIV_rf(1:N-1), SCALE_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short jpiv not rejected by mfi_dgesc2")
    RHS_mfi = RHS
    call mfi_dgesc2(A_rf(1:N-1,:), RHS_mfi, IPIV_rf, JPIV_rf, SCALE_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short a not rejected by mfi_dgesc2")
    call assert(all(A_rf == A_orig) .and. all(IPIV_rf == IPIV_orig) .and. &
        all(JPIV_rf == JPIV_orig) .and. all(RHS_mfi == RHS), &
        "a, pivots or rhs modified by mfi_dgesc2 on error")

    ! n = 0
    call mfi_getc2(A(1:0,1:0), IPIV(1:0), JPIV(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_getc2")
    call mfi_dgesc2(A(1:0,1:0), RHS(1:0), IPIV(1:0), JPIV(1:0), SCALE_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. SCALE_mfi == 1.0_wp, "n = 0 not handled by mfi_dgesc2")

    call mfi_force_cpu()
end subroutine
subroutine test_cgetc2_gpu
    use f77_lapack, only: cgetc2, cgesc2
    use mfi_blas
    use mfi_lapack, only: mfi_getc2, mfi_cgesc2

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    complex(REAL32) :: A(N,N), A_rf(N,N), A_mfi(N,N), A_orig(N,N)
    integer :: IPIV_orig(N), JPIV_orig(N)
    complex(REAL32) :: RHS(N), RHS_rf(N), RHS_mfi(N)
    complex(REAL32) :: A2(2,2), A2_orig(2,2), A2_mfi(2,2)
    integer :: IPIV(N), JPIV(N), IPIV_rf(N), JPIV_rf(N)
    integer :: IPIV2(2), JPIV2(2), IPIV2_mfi(2), JPIV2_mfi(2)
    real(REAL32) :: SCALE_rf, SCALE_mfi, tol
    integer :: info_rf, info_mfi, i

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    do i = 1, N
        A(i,i) = real(i + 3, wp)
    end do
    A(1,2) = 1.0_wp
    A(2,3) = -0.5_wp
    A(3,4) = 0.25_wp
    A(4,1) = 0.75_wp
    A(2,1) = -0.25_wp
    A(1,2) = cmplx(1.0_wp, 0.5_wp, wp)
    A(2,3) = cmplx(-0.5_wp, 0.25_wp, wp)
    do i = 1, N
        RHS(i) = real(i, wp) - 1.5_wp
    end do

    ! getc2 reference
    A_rf = A
    call cgetc2(N, A_rf, N, IPIV_rf, JPIV_rf, info_rf)
    call assert(info_rf == 0, "f77 cgetc2 failed")

    ! getc2 mfi
    A_mfi = A
    call mfi_getc2(A_mfi, IPIV, JPIV, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(IPIV == IPIV_rf) .and. all(JPIV == JPIV_rf) .and. &
        all(abs(A_mfi - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "different results for mfi_getc2")

    A_orig = A_rf
    IPIV_orig = IPIV_rf
    JPIV_orig = JPIV_rf

    ! gesc2 reference
    RHS_rf = RHS
    call cgesc2(N, A_rf, N, RHS_rf, IPIV_rf, JPIV_rf, SCALE_rf)

    ! gesc2 mfi
    RHS_mfi = RHS
    call mfi_cgesc2(A_rf, RHS_mfi, IPIV_rf, JPIV_rf, SCALE_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        abs(SCALE_mfi - SCALE_rf) <= tol * max(1.0_wp, abs(SCALE_rf)) .and. &
        all(abs(RHS_mfi - RHS_rf) <= tol * max(1.0_wp, maxval(abs(RHS_rf)))), &
        "different results for mfi_cgesc2")

    ! Residual: A * x = scale * b
    call assert(maxval(abs(matmul(A, RHS_mfi) - SCALE_mfi * RHS)) <= &
        tol * max(1.0_wp, maxval(abs(RHS))), "mfi_cgesc2: bad residual")

    ! Singular matrix: info = i
    A2 = 0.0_wp
    A2(1,1) = 1.0_wp
    A2(1,2) = 2.0_wp
    A2(2,1) = 2.0_wp
    A2(2,2) = 4.0_wp
    A2_orig = A2
    call cgetc2(2, A2, 2, IPIV2, JPIV2, info_rf)
    A2_mfi = A2_orig
    call mfi_getc2(A2_mfi, IPIV2_mfi, JPIV2_mfi, info=info_mfi)
    call assert(info_rf > 0 .and. info_mfi == info_rf .and. &
        all(IPIV2 == IPIV2_mfi) .and. all(JPIV2 == JPIV2_mfi) .and. &
        all(abs(A2_mfi - A2) <= tol * max(1.0_wp, maxval(abs(A2)))), &
        "singular matrix not reported by mfi_getc2")

    ! Error paths
    A_mfi = A
    call mfi_getc2(A_mfi, IPIV(1:N-1), JPIV, info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_getc2")
    call mfi_getc2(A_mfi, IPIV, JPIV(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short jpiv not rejected by mfi_getc2")
    call mfi_getc2(A_mfi(1:N-1,:), IPIV, JPIV, info=info_mfi)
    call assert(info_mfi == -1001, "short a not rejected by mfi_getc2")

    RHS_mfi = RHS
    call mfi_cgesc2(A_rf, RHS_mfi(1:N-1), IPIV_rf, JPIV_rf, SCALE_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short rhs not rejected by mfi_cgesc2")
    RHS_mfi = RHS
    call mfi_cgesc2(A_rf, RHS_mfi, IPIV_rf(1:N-1), JPIV_rf, SCALE_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_cgesc2")
    RHS_mfi = RHS
    call mfi_cgesc2(A_rf, RHS_mfi, IPIV_rf, JPIV_rf(1:N-1), SCALE_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short jpiv not rejected by mfi_cgesc2")
    RHS_mfi = RHS
    call mfi_cgesc2(A_rf(1:N-1,:), RHS_mfi, IPIV_rf, JPIV_rf, SCALE_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short a not rejected by mfi_cgesc2")
    call assert(all(A_rf == A_orig) .and. all(IPIV_rf == IPIV_orig) .and. &
        all(JPIV_rf == JPIV_orig) .and. all(RHS_mfi == RHS), &
        "a, pivots or rhs modified by mfi_cgesc2 on error")

    ! n = 0
    call mfi_getc2(A(1:0,1:0), IPIV(1:0), JPIV(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_getc2")
    call mfi_cgesc2(A(1:0,1:0), RHS(1:0), IPIV(1:0), JPIV(1:0), SCALE_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. SCALE_mfi == 1.0_wp, "n = 0 not handled by mfi_cgesc2")

    call mfi_force_cpu()
end subroutine
subroutine test_zgetc2_gpu
    use f77_lapack, only: zgetc2, zgesc2
    use mfi_blas
    use mfi_lapack, only: mfi_getc2, mfi_zgesc2

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    complex(REAL64) :: A(N,N), A_rf(N,N), A_mfi(N,N), A_orig(N,N)
    integer :: IPIV_orig(N), JPIV_orig(N)
    complex(REAL64) :: RHS(N), RHS_rf(N), RHS_mfi(N)
    complex(REAL64) :: A2(2,2), A2_orig(2,2), A2_mfi(2,2)
    integer :: IPIV(N), JPIV(N), IPIV_rf(N), JPIV_rf(N)
    integer :: IPIV2(2), JPIV2(2), IPIV2_mfi(2), JPIV2_mfi(2)
    real(REAL64) :: SCALE_rf, SCALE_mfi, tol
    integer :: info_rf, info_mfi, i

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    do i = 1, N
        A(i,i) = real(i + 3, wp)
    end do
    A(1,2) = 1.0_wp
    A(2,3) = -0.5_wp
    A(3,4) = 0.25_wp
    A(4,1) = 0.75_wp
    A(2,1) = -0.25_wp
    A(1,2) = cmplx(1.0_wp, 0.5_wp, wp)
    A(2,3) = cmplx(-0.5_wp, 0.25_wp, wp)
    do i = 1, N
        RHS(i) = real(i, wp) - 1.5_wp
    end do

    ! getc2 reference
    A_rf = A
    call zgetc2(N, A_rf, N, IPIV_rf, JPIV_rf, info_rf)
    call assert(info_rf == 0, "f77 zgetc2 failed")

    ! getc2 mfi
    A_mfi = A
    call mfi_getc2(A_mfi, IPIV, JPIV, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(IPIV == IPIV_rf) .and. all(JPIV == JPIV_rf) .and. &
        all(abs(A_mfi - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "different results for mfi_getc2")

    A_orig = A_rf
    IPIV_orig = IPIV_rf
    JPIV_orig = JPIV_rf

    ! gesc2 reference
    RHS_rf = RHS
    call zgesc2(N, A_rf, N, RHS_rf, IPIV_rf, JPIV_rf, SCALE_rf)

    ! gesc2 mfi
    RHS_mfi = RHS
    call mfi_zgesc2(A_rf, RHS_mfi, IPIV_rf, JPIV_rf, SCALE_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        abs(SCALE_mfi - SCALE_rf) <= tol * max(1.0_wp, abs(SCALE_rf)) .and. &
        all(abs(RHS_mfi - RHS_rf) <= tol * max(1.0_wp, maxval(abs(RHS_rf)))), &
        "different results for mfi_zgesc2")

    ! Residual: A * x = scale * b
    call assert(maxval(abs(matmul(A, RHS_mfi) - SCALE_mfi * RHS)) <= &
        tol * max(1.0_wp, maxval(abs(RHS))), "mfi_zgesc2: bad residual")

    ! Singular matrix: info = i
    A2 = 0.0_wp
    A2(1,1) = 1.0_wp
    A2(1,2) = 2.0_wp
    A2(2,1) = 2.0_wp
    A2(2,2) = 4.0_wp
    A2_orig = A2
    call zgetc2(2, A2, 2, IPIV2, JPIV2, info_rf)
    A2_mfi = A2_orig
    call mfi_getc2(A2_mfi, IPIV2_mfi, JPIV2_mfi, info=info_mfi)
    call assert(info_rf > 0 .and. info_mfi == info_rf .and. &
        all(IPIV2 == IPIV2_mfi) .and. all(JPIV2 == JPIV2_mfi) .and. &
        all(abs(A2_mfi - A2) <= tol * max(1.0_wp, maxval(abs(A2)))), &
        "singular matrix not reported by mfi_getc2")

    ! Error paths
    A_mfi = A
    call mfi_getc2(A_mfi, IPIV(1:N-1), JPIV, info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_getc2")
    call mfi_getc2(A_mfi, IPIV, JPIV(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short jpiv not rejected by mfi_getc2")
    call mfi_getc2(A_mfi(1:N-1,:), IPIV, JPIV, info=info_mfi)
    call assert(info_mfi == -1001, "short a not rejected by mfi_getc2")

    RHS_mfi = RHS
    call mfi_zgesc2(A_rf, RHS_mfi(1:N-1), IPIV_rf, JPIV_rf, SCALE_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short rhs not rejected by mfi_zgesc2")
    RHS_mfi = RHS
    call mfi_zgesc2(A_rf, RHS_mfi, IPIV_rf(1:N-1), JPIV_rf, SCALE_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_zgesc2")
    RHS_mfi = RHS
    call mfi_zgesc2(A_rf, RHS_mfi, IPIV_rf, JPIV_rf(1:N-1), SCALE_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short jpiv not rejected by mfi_zgesc2")
    RHS_mfi = RHS
    call mfi_zgesc2(A_rf(1:N-1,:), RHS_mfi, IPIV_rf, JPIV_rf, SCALE_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short a not rejected by mfi_zgesc2")
    call assert(all(A_rf == A_orig) .and. all(IPIV_rf == IPIV_orig) .and. &
        all(JPIV_rf == JPIV_orig) .and. all(RHS_mfi == RHS), &
        "a, pivots or rhs modified by mfi_zgesc2 on error")

    ! n = 0
    call mfi_getc2(A(1:0,1:0), IPIV(1:0), JPIV(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_getc2")
    call mfi_zgesc2(A(1:0,1:0), RHS(1:0), IPIV(1:0), JPIV(1:0), SCALE_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. SCALE_mfi == 1.0_wp, "n = 0 not handled by mfi_zgesc2")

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


