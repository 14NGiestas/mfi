  program test_sygst_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: ssygst, dsygst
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
 call test_ssygst_gpu 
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
        "testing [31ms[0m mfi_sygst ([32mGPU[0m) against [31mssygst[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dsygst_gpu 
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
        "testing [32md[0m mfi_sygst ([32mGPU[0m) against [32mdsygst[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_ssygst_gpu
    use f77_lapack, only: ssygst, f77_sygst, spotrf
    use mfi_blas
    use mfi_lapack, only: mfi_sygst, mfi_ssygst

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    real(REAL32) :: A(N,N), A_in(N,N), A_rf(N,N), B(N,N), B_chol(N,N)
    real(REAL32) :: tol
    integer :: info_rf, info_mfi, info, itype, i

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Symmetric/Hermitian A and positive definite B
    A = 0.0_wp
    B = 0.0_wp
    do i = 1, N
        A(i,i) = 10.0_wp + i
        B(i,i) = 2.0_wp + i
        if (i < N) then
            A(i,i+1) = 1.0_wp
            A(i+1,i) = 1.0_wp
            B(i,i+1) = 0.5_wp
            B(i+1,i) = 0.5_wp
        end if
    end do

    ! Upper Cholesky factor of B
    B_chol = B
    call spotrf('U', N, B_chol, N, info)
    call assert(info == 0, "f77 spotrf failed")

    do itype = 1, 3
        ! Reference
        A_rf = A
        call ssygst(itype, 'U', N, A_rf, N, B_chol, N, info_rf)
        call assert(info_rf == 0, "f77 ssygst failed")

        ! mfi full form
        A_in = A
        call mfi_sygst(A_in, B_chol, itype=itype, uplo='U', info=info_mfi)
        call assert(info_mfi == info_rf .and. &
            all(abs(A_in - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
            "different results for mfi_sygst")
    end do

    ! mfi short form (defaults: itype = 1, uplo = 'U')
    A_rf = A
    call ssygst(1, 'U', N, A_rf, N, B_chol, N, info_rf)
    A_in = A
    call mfi_ssygst(A_in, B_chol, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(A_in - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "different results for mfi_ssygst")

    ! Lower triangle
    B_chol = B
    call spotrf('L', N, B_chol, N, info)
    call assert(info == 0, "f77 spotrf failed (uplo = 'L')")
    A_rf = A
    call ssygst(1, 'L', N, A_rf, N, B_chol, N, info_rf)
    call assert(info_rf == 0, "f77 ssygst failed (uplo = 'L')")
    A_in = A
    call mfi_sygst(A_in, B_chol, itype=1, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(A_in - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "different results for mfi_sygst (uplo = 'L')")

    ! Error paths
    A_in = A
    call mfi_sygst(A_in, B_chol, itype=0, info=info_mfi)
    call assert(info_mfi == -1001, "invalid itype not rejected by mfi_sygst")

    call mfi_sygst(A_in, B_chol, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_sygst")

    call mfi_sygst(A_in, B_chol(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short b not rejected by mfi_sygst")

    call mfi_sygst(A_in(1:1,1:N), B_chol, info=info_mfi)
    call assert(info_mfi == -1001, "short a not rejected by mfi_sygst")

    call mfi_force_cpu()
end subroutine
subroutine test_dsygst_gpu
    use f77_lapack, only: dsygst, f77_sygst, dpotrf
    use mfi_blas
    use mfi_lapack, only: mfi_sygst, mfi_dsygst

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    real(REAL64) :: A(N,N), A_in(N,N), A_rf(N,N), B(N,N), B_chol(N,N)
    real(REAL64) :: tol
    integer :: info_rf, info_mfi, info, itype, i

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Symmetric/Hermitian A and positive definite B
    A = 0.0_wp
    B = 0.0_wp
    do i = 1, N
        A(i,i) = 10.0_wp + i
        B(i,i) = 2.0_wp + i
        if (i < N) then
            A(i,i+1) = 1.0_wp
            A(i+1,i) = 1.0_wp
            B(i,i+1) = 0.5_wp
            B(i+1,i) = 0.5_wp
        end if
    end do

    ! Upper Cholesky factor of B
    B_chol = B
    call dpotrf('U', N, B_chol, N, info)
    call assert(info == 0, "f77 dpotrf failed")

    do itype = 1, 3
        ! Reference
        A_rf = A
        call dsygst(itype, 'U', N, A_rf, N, B_chol, N, info_rf)
        call assert(info_rf == 0, "f77 dsygst failed")

        ! mfi full form
        A_in = A
        call mfi_sygst(A_in, B_chol, itype=itype, uplo='U', info=info_mfi)
        call assert(info_mfi == info_rf .and. &
            all(abs(A_in - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
            "different results for mfi_sygst")
    end do

    ! mfi short form (defaults: itype = 1, uplo = 'U')
    A_rf = A
    call dsygst(1, 'U', N, A_rf, N, B_chol, N, info_rf)
    A_in = A
    call mfi_dsygst(A_in, B_chol, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(A_in - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "different results for mfi_dsygst")

    ! Lower triangle
    B_chol = B
    call dpotrf('L', N, B_chol, N, info)
    call assert(info == 0, "f77 dpotrf failed (uplo = 'L')")
    A_rf = A
    call dsygst(1, 'L', N, A_rf, N, B_chol, N, info_rf)
    call assert(info_rf == 0, "f77 dsygst failed (uplo = 'L')")
    A_in = A
    call mfi_sygst(A_in, B_chol, itype=1, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(A_in - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "different results for mfi_sygst (uplo = 'L')")

    ! Error paths
    A_in = A
    call mfi_sygst(A_in, B_chol, itype=0, info=info_mfi)
    call assert(info_mfi == -1001, "invalid itype not rejected by mfi_sygst")

    call mfi_sygst(A_in, B_chol, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_sygst")

    call mfi_sygst(A_in, B_chol(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short b not rejected by mfi_sygst")

    call mfi_sygst(A_in(1:1,1:N), B_chol, info=info_mfi)
    call assert(info_mfi == -1001, "short a not rejected by mfi_sygst")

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


