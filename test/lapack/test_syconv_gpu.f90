  program test_syconv_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: ssyconv, dsyconv, csyconv, zsyconv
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
 call test_ssyconv_gpu 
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
        "testing [31ms[0m mfi_syconv ([32mGPU[0m) against [31mssyconv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dsyconv_gpu 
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
        "testing [32md[0m mfi_syconv ([32mGPU[0m) against [32mdsyconv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_csyconv_gpu 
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
        "testing [34mc[0m mfi_syconv ([32mGPU[0m) against [34mcsyconv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zsyconv_gpu 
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
        "testing [33mz[0m mfi_syconv ([32mGPU[0m) against [33mzsyconv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_ssyconv_gpu
    use f77_lapack, only: ssyconv, ssytrf
    use mfi_blas
    use mfi_lapack, only: mfi_syconv

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    real(REAL32) :: A(N,N), AF(N,N), AF_orig(N,N), AF_rf(N,N), AF_mfi(N,N)
    real(REAL32) :: E(N), E_rf(N), E_mfi(N), E2_rf(N), E2_mfi(N)
    real(REAL32) :: work2(64)
    integer :: IPIV(N)
    real(REAL32) :: tol
    integer :: info, info_rf, info_mfi, i

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Hermitian (symmetric) indefinite matrix forcing a 2x2 pivot
    A = 0.0_wp
    A(1,2) = 1.0_wp
    A(2,1) = 1.0_wp
    A(3,3) = 3.0_wp
    A(4,4) = -2.0_wp
    A(3,4) = 0.5_wp
    A(4,3) = 0.5_wp

    ! Bunch-Kaufman factorization (f77, covered elsewhere)
    AF = A
    call ssytrf('U', N, AF, N, IPIV, work2, size(work2), info)
    call assert(info == 0, "ssytrf failed")
    call assert(any(IPIV < 0), "the test matrix did not produce a 2x2 pivot")
    AF_orig = AF

    ! Convert to L D L^T
    AF_rf = AF
    call ssyconv('U', 'C', N, AF_rf, N, IPIV, E_rf, info_rf)
    call assert(info_rf == 0, "f77 ssyconv failed")
    AF_mfi = AF
    call mfi_syconv(AF_mfi, IPIV, E_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AF_mfi - AF_rf) <= tol * max(1.0_wp, maxval(abs(AF_rf)))) .and. &
        all(abs(E_mfi - E_rf) <= tol * max(1.0_wp, maxval(abs(E_rf)))), &
        "different results for mfi_syconv")

    ! Revert to the interchange format (E is an input here)
    E2_rf = E_rf
    call ssyconv('U', 'R', N, AF_rf, N, IPIV, E2_rf, info_rf)
    call assert(info_rf == 0, "f77 ssyconv failed (revert)")
    E2_mfi = E_mfi
    call mfi_syconv(AF_mfi, IPIV, E2_mfi, way='R', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AF_mfi - AF_orig) <= tol * max(1.0_wp, maxval(abs(AF_orig)))) .and. &
        all(abs(E2_mfi - E2_rf) <= tol * max(1.0_wp, maxval(abs(E2_rf)))), &
        "different results for mfi_syconv (revert)")

    ! Lowercase selectors
    AF_rf = AF_orig
    call ssyconv('U', 'C', N, AF_rf, N, IPIV, E_rf, info_rf)
    AF_mfi = AF_orig
    call mfi_syconv(AF_mfi, IPIV, E_mfi, uplo='u', way='c', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(AF_mfi - AF_rf) <= tol * max(1.0_wp, maxval(abs(AF_rf)))), &
        "different results for mfi_syconv (lowercase)")

    ! Lower triangle, convert and revert
    AF = A
    call ssytrf('L', N, AF, N, IPIV, work2, size(work2), info)
    call assert(info == 0, "ssytrf failed (lower)")
    AF_orig = AF
    AF_rf = AF
    call ssyconv('L', 'C', N, AF_rf, N, IPIV, E_rf, info_rf)
    AF_mfi = AF
    call mfi_syconv(AF_mfi, IPIV, E_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(AF_mfi - AF_rf) <= tol * max(1.0_wp, maxval(abs(AF_rf)))) .and. &
        all(abs(E_mfi - E_rf) <= tol * max(1.0_wp, maxval(abs(E_rf)))), &
        "different results for mfi_syconv (lower)")
    E2_rf = E_rf
    call ssyconv('L', 'R', N, AF_rf, N, IPIV, E2_rf, info_rf)
    E2_mfi = E_mfi
    call mfi_syconv(AF_mfi, IPIV, E2_mfi, uplo='L', way='R', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AF_mfi - AF_orig) <= tol * max(1.0_wp, maxval(abs(AF_orig)))) .and. &
        all(abs(E2_mfi - E2_rf) <= tol * max(1.0_wp, maxval(abs(E2_rf)))), &
        "different results for mfi_syconv (lower revert)")

    ! Error paths
    AF_mfi = AF
    call mfi_syconv(AF_mfi, IPIV(1:N-1), E_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_syconv")
    call mfi_syconv(AF_mfi, IPIV, E_mfi(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short e not rejected by mfi_syconv")
    call mfi_syconv(AF_mfi(1:N-1,:), IPIV, E_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short a not rejected by mfi_syconv")
    call mfi_syconv(AF_mfi, IPIV, E_mfi, way='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid way not rejected by mfi_syconv")
    call mfi_syconv(AF_mfi, IPIV, E_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_syconv")

    call mfi_syconv(A(1:0,1:0), IPIV(1:0), E_mfi(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_syconv")

    call mfi_force_cpu()
end subroutine
subroutine test_dsyconv_gpu
    use f77_lapack, only: dsyconv, dsytrf
    use mfi_blas
    use mfi_lapack, only: mfi_syconv

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    real(REAL64) :: A(N,N), AF(N,N), AF_orig(N,N), AF_rf(N,N), AF_mfi(N,N)
    real(REAL64) :: E(N), E_rf(N), E_mfi(N), E2_rf(N), E2_mfi(N)
    real(REAL64) :: work2(64)
    integer :: IPIV(N)
    real(REAL64) :: tol
    integer :: info, info_rf, info_mfi, i

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Hermitian (symmetric) indefinite matrix forcing a 2x2 pivot
    A = 0.0_wp
    A(1,2) = 1.0_wp
    A(2,1) = 1.0_wp
    A(3,3) = 3.0_wp
    A(4,4) = -2.0_wp
    A(3,4) = 0.5_wp
    A(4,3) = 0.5_wp

    ! Bunch-Kaufman factorization (f77, covered elsewhere)
    AF = A
    call dsytrf('U', N, AF, N, IPIV, work2, size(work2), info)
    call assert(info == 0, "dsytrf failed")
    call assert(any(IPIV < 0), "the test matrix did not produce a 2x2 pivot")
    AF_orig = AF

    ! Convert to L D L^T
    AF_rf = AF
    call dsyconv('U', 'C', N, AF_rf, N, IPIV, E_rf, info_rf)
    call assert(info_rf == 0, "f77 dsyconv failed")
    AF_mfi = AF
    call mfi_syconv(AF_mfi, IPIV, E_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AF_mfi - AF_rf) <= tol * max(1.0_wp, maxval(abs(AF_rf)))) .and. &
        all(abs(E_mfi - E_rf) <= tol * max(1.0_wp, maxval(abs(E_rf)))), &
        "different results for mfi_syconv")

    ! Revert to the interchange format (E is an input here)
    E2_rf = E_rf
    call dsyconv('U', 'R', N, AF_rf, N, IPIV, E2_rf, info_rf)
    call assert(info_rf == 0, "f77 dsyconv failed (revert)")
    E2_mfi = E_mfi
    call mfi_syconv(AF_mfi, IPIV, E2_mfi, way='R', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AF_mfi - AF_orig) <= tol * max(1.0_wp, maxval(abs(AF_orig)))) .and. &
        all(abs(E2_mfi - E2_rf) <= tol * max(1.0_wp, maxval(abs(E2_rf)))), &
        "different results for mfi_syconv (revert)")

    ! Lowercase selectors
    AF_rf = AF_orig
    call dsyconv('U', 'C', N, AF_rf, N, IPIV, E_rf, info_rf)
    AF_mfi = AF_orig
    call mfi_syconv(AF_mfi, IPIV, E_mfi, uplo='u', way='c', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(AF_mfi - AF_rf) <= tol * max(1.0_wp, maxval(abs(AF_rf)))), &
        "different results for mfi_syconv (lowercase)")

    ! Lower triangle, convert and revert
    AF = A
    call dsytrf('L', N, AF, N, IPIV, work2, size(work2), info)
    call assert(info == 0, "dsytrf failed (lower)")
    AF_orig = AF
    AF_rf = AF
    call dsyconv('L', 'C', N, AF_rf, N, IPIV, E_rf, info_rf)
    AF_mfi = AF
    call mfi_syconv(AF_mfi, IPIV, E_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(AF_mfi - AF_rf) <= tol * max(1.0_wp, maxval(abs(AF_rf)))) .and. &
        all(abs(E_mfi - E_rf) <= tol * max(1.0_wp, maxval(abs(E_rf)))), &
        "different results for mfi_syconv (lower)")
    E2_rf = E_rf
    call dsyconv('L', 'R', N, AF_rf, N, IPIV, E2_rf, info_rf)
    E2_mfi = E_mfi
    call mfi_syconv(AF_mfi, IPIV, E2_mfi, uplo='L', way='R', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AF_mfi - AF_orig) <= tol * max(1.0_wp, maxval(abs(AF_orig)))) .and. &
        all(abs(E2_mfi - E2_rf) <= tol * max(1.0_wp, maxval(abs(E2_rf)))), &
        "different results for mfi_syconv (lower revert)")

    ! Error paths
    AF_mfi = AF
    call mfi_syconv(AF_mfi, IPIV(1:N-1), E_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_syconv")
    call mfi_syconv(AF_mfi, IPIV, E_mfi(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short e not rejected by mfi_syconv")
    call mfi_syconv(AF_mfi(1:N-1,:), IPIV, E_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short a not rejected by mfi_syconv")
    call mfi_syconv(AF_mfi, IPIV, E_mfi, way='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid way not rejected by mfi_syconv")
    call mfi_syconv(AF_mfi, IPIV, E_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_syconv")

    call mfi_syconv(A(1:0,1:0), IPIV(1:0), E_mfi(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_syconv")

    call mfi_force_cpu()
end subroutine
subroutine test_csyconv_gpu
    use f77_lapack, only: csyconv, chetrf
    use mfi_blas
    use mfi_lapack, only: mfi_syconv

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    complex(REAL32) :: A(N,N), AF(N,N), AF_orig(N,N), AF_rf(N,N), AF_mfi(N,N)
    complex(REAL32) :: E(N), E_rf(N), E_mfi(N), E2_rf(N), E2_mfi(N)
    complex(REAL32) :: work2(64)
    integer :: IPIV(N)
    real(REAL32) :: tol
    integer :: info, info_rf, info_mfi, i

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Hermitian (symmetric) indefinite matrix forcing a 2x2 pivot
    A = 0.0_wp
    A(1,2) = 1.0_wp
    A(2,1) = 1.0_wp
    A(3,3) = 3.0_wp
    A(4,4) = -2.0_wp
    A(3,4) = 0.5_wp
    A(4,3) = 0.5_wp
    A(1,2) = cmplx(1.0_wp, 0.5_wp, wp)
    A(2,1) = cmplx(1.0_wp, -0.5_wp, wp)

    ! Bunch-Kaufman factorization (f77, covered elsewhere)
    AF = A
    call chetrf('U', N, AF, N, IPIV, work2, size(work2), info)
    call assert(info == 0, "chetrf failed")
    call assert(any(IPIV < 0), "the test matrix did not produce a 2x2 pivot")
    AF_orig = AF

    ! Convert to L D L^T
    AF_rf = AF
    call csyconv('U', 'C', N, AF_rf, N, IPIV, E_rf, info_rf)
    call assert(info_rf == 0, "f77 csyconv failed")
    AF_mfi = AF
    call mfi_syconv(AF_mfi, IPIV, E_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AF_mfi - AF_rf) <= tol * max(1.0_wp, maxval(abs(AF_rf)))) .and. &
        all(abs(E_mfi - E_rf) <= tol * max(1.0_wp, maxval(abs(E_rf)))), &
        "different results for mfi_syconv")

    ! Revert to the interchange format (E is an input here)
    E2_rf = E_rf
    call csyconv('U', 'R', N, AF_rf, N, IPIV, E2_rf, info_rf)
    call assert(info_rf == 0, "f77 csyconv failed (revert)")
    E2_mfi = E_mfi
    call mfi_syconv(AF_mfi, IPIV, E2_mfi, way='R', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AF_mfi - AF_orig) <= tol * max(1.0_wp, maxval(abs(AF_orig)))) .and. &
        all(abs(E2_mfi - E2_rf) <= tol * max(1.0_wp, maxval(abs(E2_rf)))), &
        "different results for mfi_syconv (revert)")

    ! Lowercase selectors
    AF_rf = AF_orig
    call csyconv('U', 'C', N, AF_rf, N, IPIV, E_rf, info_rf)
    AF_mfi = AF_orig
    call mfi_syconv(AF_mfi, IPIV, E_mfi, uplo='u', way='c', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(AF_mfi - AF_rf) <= tol * max(1.0_wp, maxval(abs(AF_rf)))), &
        "different results for mfi_syconv (lowercase)")

    ! Lower triangle, convert and revert
    AF = A
    call chetrf('L', N, AF, N, IPIV, work2, size(work2), info)
    call assert(info == 0, "chetrf failed (lower)")
    AF_orig = AF
    AF_rf = AF
    call csyconv('L', 'C', N, AF_rf, N, IPIV, E_rf, info_rf)
    AF_mfi = AF
    call mfi_syconv(AF_mfi, IPIV, E_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(AF_mfi - AF_rf) <= tol * max(1.0_wp, maxval(abs(AF_rf)))) .and. &
        all(abs(E_mfi - E_rf) <= tol * max(1.0_wp, maxval(abs(E_rf)))), &
        "different results for mfi_syconv (lower)")
    E2_rf = E_rf
    call csyconv('L', 'R', N, AF_rf, N, IPIV, E2_rf, info_rf)
    E2_mfi = E_mfi
    call mfi_syconv(AF_mfi, IPIV, E2_mfi, uplo='L', way='R', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AF_mfi - AF_orig) <= tol * max(1.0_wp, maxval(abs(AF_orig)))) .and. &
        all(abs(E2_mfi - E2_rf) <= tol * max(1.0_wp, maxval(abs(E2_rf)))), &
        "different results for mfi_syconv (lower revert)")

    ! Error paths
    AF_mfi = AF
    call mfi_syconv(AF_mfi, IPIV(1:N-1), E_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_syconv")
    call mfi_syconv(AF_mfi, IPIV, E_mfi(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short e not rejected by mfi_syconv")
    call mfi_syconv(AF_mfi(1:N-1,:), IPIV, E_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short a not rejected by mfi_syconv")
    call mfi_syconv(AF_mfi, IPIV, E_mfi, way='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid way not rejected by mfi_syconv")
    call mfi_syconv(AF_mfi, IPIV, E_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_syconv")

    call mfi_syconv(A(1:0,1:0), IPIV(1:0), E_mfi(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_syconv")

    call mfi_force_cpu()
end subroutine
subroutine test_zsyconv_gpu
    use f77_lapack, only: zsyconv, zhetrf
    use mfi_blas
    use mfi_lapack, only: mfi_syconv

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    complex(REAL64) :: A(N,N), AF(N,N), AF_orig(N,N), AF_rf(N,N), AF_mfi(N,N)
    complex(REAL64) :: E(N), E_rf(N), E_mfi(N), E2_rf(N), E2_mfi(N)
    complex(REAL64) :: work2(64)
    integer :: IPIV(N)
    real(REAL64) :: tol
    integer :: info, info_rf, info_mfi, i

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Hermitian (symmetric) indefinite matrix forcing a 2x2 pivot
    A = 0.0_wp
    A(1,2) = 1.0_wp
    A(2,1) = 1.0_wp
    A(3,3) = 3.0_wp
    A(4,4) = -2.0_wp
    A(3,4) = 0.5_wp
    A(4,3) = 0.5_wp
    A(1,2) = cmplx(1.0_wp, 0.5_wp, wp)
    A(2,1) = cmplx(1.0_wp, -0.5_wp, wp)

    ! Bunch-Kaufman factorization (f77, covered elsewhere)
    AF = A
    call zhetrf('U', N, AF, N, IPIV, work2, size(work2), info)
    call assert(info == 0, "zhetrf failed")
    call assert(any(IPIV < 0), "the test matrix did not produce a 2x2 pivot")
    AF_orig = AF

    ! Convert to L D L^T
    AF_rf = AF
    call zsyconv('U', 'C', N, AF_rf, N, IPIV, E_rf, info_rf)
    call assert(info_rf == 0, "f77 zsyconv failed")
    AF_mfi = AF
    call mfi_syconv(AF_mfi, IPIV, E_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AF_mfi - AF_rf) <= tol * max(1.0_wp, maxval(abs(AF_rf)))) .and. &
        all(abs(E_mfi - E_rf) <= tol * max(1.0_wp, maxval(abs(E_rf)))), &
        "different results for mfi_syconv")

    ! Revert to the interchange format (E is an input here)
    E2_rf = E_rf
    call zsyconv('U', 'R', N, AF_rf, N, IPIV, E2_rf, info_rf)
    call assert(info_rf == 0, "f77 zsyconv failed (revert)")
    E2_mfi = E_mfi
    call mfi_syconv(AF_mfi, IPIV, E2_mfi, way='R', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AF_mfi - AF_orig) <= tol * max(1.0_wp, maxval(abs(AF_orig)))) .and. &
        all(abs(E2_mfi - E2_rf) <= tol * max(1.0_wp, maxval(abs(E2_rf)))), &
        "different results for mfi_syconv (revert)")

    ! Lowercase selectors
    AF_rf = AF_orig
    call zsyconv('U', 'C', N, AF_rf, N, IPIV, E_rf, info_rf)
    AF_mfi = AF_orig
    call mfi_syconv(AF_mfi, IPIV, E_mfi, uplo='u', way='c', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(AF_mfi - AF_rf) <= tol * max(1.0_wp, maxval(abs(AF_rf)))), &
        "different results for mfi_syconv (lowercase)")

    ! Lower triangle, convert and revert
    AF = A
    call zhetrf('L', N, AF, N, IPIV, work2, size(work2), info)
    call assert(info == 0, "zhetrf failed (lower)")
    AF_orig = AF
    AF_rf = AF
    call zsyconv('L', 'C', N, AF_rf, N, IPIV, E_rf, info_rf)
    AF_mfi = AF
    call mfi_syconv(AF_mfi, IPIV, E_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(AF_mfi - AF_rf) <= tol * max(1.0_wp, maxval(abs(AF_rf)))) .and. &
        all(abs(E_mfi - E_rf) <= tol * max(1.0_wp, maxval(abs(E_rf)))), &
        "different results for mfi_syconv (lower)")
    E2_rf = E_rf
    call zsyconv('L', 'R', N, AF_rf, N, IPIV, E2_rf, info_rf)
    E2_mfi = E_mfi
    call mfi_syconv(AF_mfi, IPIV, E2_mfi, uplo='L', way='R', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AF_mfi - AF_orig) <= tol * max(1.0_wp, maxval(abs(AF_orig)))) .and. &
        all(abs(E2_mfi - E2_rf) <= tol * max(1.0_wp, maxval(abs(E2_rf)))), &
        "different results for mfi_syconv (lower revert)")

    ! Error paths
    AF_mfi = AF
    call mfi_syconv(AF_mfi, IPIV(1:N-1), E_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_syconv")
    call mfi_syconv(AF_mfi, IPIV, E_mfi(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short e not rejected by mfi_syconv")
    call mfi_syconv(AF_mfi(1:N-1,:), IPIV, E_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short a not rejected by mfi_syconv")
    call mfi_syconv(AF_mfi, IPIV, E_mfi, way='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid way not rejected by mfi_syconv")
    call mfi_syconv(AF_mfi, IPIV, E_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_syconv")

    call mfi_syconv(A(1:0,1:0), IPIV(1:0), E_mfi(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_syconv")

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


