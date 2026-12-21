  program test_hetf2_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: chetf2, zhetf2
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
 call test_chetf2_gpu 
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
        "testing [34mc[0m mfi_hetf2 ([32mGPU[0m) against [34mchetf2[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zhetf2_gpu 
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
        "testing [33mz[0m mfi_hetf2 ([32mGPU[0m) against [33mzhetf2[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_chetf2_gpu
    use f77_lapack, only: chetf2
    use mfi_blas
    use mfi_lapack, only: mfi_hetf2

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    complex(REAL32) :: A(N,N), A_rf(N,N), A_mfi(N,N)
    integer :: IPIV(N), IPIV_rf(N)
    real(REAL32) :: tol
    integer :: info_rf, info_mfi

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

    ! Upper triangle
    A_rf = A
    call chetf2('U', N, A_rf, N, IPIV_rf, info_rf)
    call assert(info_rf == 0, "f77 chetf2 failed")
    A_mfi = A
    call mfi_hetf2(A_mfi, IPIV, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(IPIV == IPIV_rf) .and. &
        all(abs(A_mfi - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "different results for mfi_hetf2")
    call assert(any(IPIV < 0), "the test matrix did not produce a 2x2 pivot")

    ! Lower triangle
    A_rf = A
    call chetf2('L', N, A_rf, N, IPIV_rf, info_rf)
    A_mfi = A
    call mfi_hetf2(A_mfi, IPIV, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(IPIV == IPIV_rf) .and. &
        all(abs(A_mfi - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "different results for mfi_hetf2 (lower)")
    call assert(any(IPIV < 0), "the test matrix did not produce a 2x2 pivot (lower)")

    ! Lowercase uplo
    A_mfi = A
    call mfi_hetf2(A_mfi, IPIV, uplo='l', info=info_mfi)
    call assert(info_mfi == 0 .and. all(IPIV == IPIV_rf) .and. &
        all(abs(A_mfi - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "different results for mfi_hetf2 (lowercase)")

    ! Singular matrix: info = i
    A = 0.0_wp
    A(1,1) = 1.0_wp
    A(1,2) = 2.0_wp
    A(2,1) = 2.0_wp
    A(2,2) = 4.0_wp
    A(3,3) = 1.0_wp
    A_rf = A
    call chetf2('U', N, A_rf, N, IPIV_rf, info_rf)
    A_mfi = A
    call mfi_hetf2(A_mfi, IPIV, info=info_mfi)
    call assert(info_rf > 0 .and. info_mfi == info_rf .and. &
        all(IPIV == IPIV_rf) .and. &
        all(abs(A_mfi - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "singular matrix not reported by mfi_hetf2")

    ! Error paths
    A_mfi = A
    call mfi_hetf2(A_mfi, IPIV(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_hetf2")
    call mfi_hetf2(A_mfi(1:N-1,:), IPIV, info=info_mfi)
    call assert(info_mfi == -1001, "short a not rejected by mfi_hetf2")
    call mfi_hetf2(A_mfi, IPIV, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_hetf2")
    call mfi_hetf2(A(1:0,1:0), IPIV(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_hetf2")

    call mfi_force_cpu()
end subroutine
subroutine test_zhetf2_gpu
    use f77_lapack, only: zhetf2
    use mfi_blas
    use mfi_lapack, only: mfi_hetf2

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    complex(REAL64) :: A(N,N), A_rf(N,N), A_mfi(N,N)
    integer :: IPIV(N), IPIV_rf(N)
    real(REAL64) :: tol
    integer :: info_rf, info_mfi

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

    ! Upper triangle
    A_rf = A
    call zhetf2('U', N, A_rf, N, IPIV_rf, info_rf)
    call assert(info_rf == 0, "f77 zhetf2 failed")
    A_mfi = A
    call mfi_hetf2(A_mfi, IPIV, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(IPIV == IPIV_rf) .and. &
        all(abs(A_mfi - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "different results for mfi_hetf2")
    call assert(any(IPIV < 0), "the test matrix did not produce a 2x2 pivot")

    ! Lower triangle
    A_rf = A
    call zhetf2('L', N, A_rf, N, IPIV_rf, info_rf)
    A_mfi = A
    call mfi_hetf2(A_mfi, IPIV, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(IPIV == IPIV_rf) .and. &
        all(abs(A_mfi - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "different results for mfi_hetf2 (lower)")
    call assert(any(IPIV < 0), "the test matrix did not produce a 2x2 pivot (lower)")

    ! Lowercase uplo
    A_mfi = A
    call mfi_hetf2(A_mfi, IPIV, uplo='l', info=info_mfi)
    call assert(info_mfi == 0 .and. all(IPIV == IPIV_rf) .and. &
        all(abs(A_mfi - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "different results for mfi_hetf2 (lowercase)")

    ! Singular matrix: info = i
    A = 0.0_wp
    A(1,1) = 1.0_wp
    A(1,2) = 2.0_wp
    A(2,1) = 2.0_wp
    A(2,2) = 4.0_wp
    A(3,3) = 1.0_wp
    A_rf = A
    call zhetf2('U', N, A_rf, N, IPIV_rf, info_rf)
    A_mfi = A
    call mfi_hetf2(A_mfi, IPIV, info=info_mfi)
    call assert(info_rf > 0 .and. info_mfi == info_rf .and. &
        all(IPIV == IPIV_rf) .and. &
        all(abs(A_mfi - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "singular matrix not reported by mfi_hetf2")

    ! Error paths
    A_mfi = A
    call mfi_hetf2(A_mfi, IPIV(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_hetf2")
    call mfi_hetf2(A_mfi(1:N-1,:), IPIV, info=info_mfi)
    call assert(info_mfi == -1001, "short a not rejected by mfi_hetf2")
    call mfi_hetf2(A_mfi, IPIV, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_hetf2")
    call mfi_hetf2(A(1:0,1:0), IPIV(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_hetf2")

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


