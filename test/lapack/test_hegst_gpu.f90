  program test_hegst_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: chegst, zhegst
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
 call test_chegst_gpu 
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
        "testing [34mc[0m mfi_hegst ([32mGPU[0m) against [34mchegst[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zhegst_gpu 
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
        "testing [33mz[0m mfi_hegst ([32mGPU[0m) against [33mzhegst[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_chegst_gpu
    use f77_lapack, only: chegst, f77_hegst, cpotrf
    use mfi_blas
    use mfi_lapack, only: mfi_hegst, mfi_chegst

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    complex(REAL32) :: A(N,N), A_in(N,N), A_rf(N,N), B(N,N), B_chol(N,N)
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
    A(1,2) = cmplx(1.0_wp, 0.5_wp, wp)
    A(2,1) = conjg(A(1,2))

    ! Upper Cholesky factor of B
    B_chol = B
    call cpotrf('U', N, B_chol, N, info)
    call assert(info == 0, "f77 cpotrf failed")

    do itype = 1, 3
        ! Reference
        A_rf = A
        call chegst(itype, 'U', N, A_rf, N, B_chol, N, info_rf)
        call assert(info_rf == 0, "f77 chegst failed")

        ! mfi full form
        A_in = A
        call mfi_hegst(A_in, B_chol, itype=itype, uplo='U', info=info_mfi)
        call assert(info_mfi == info_rf .and. &
            all(abs(A_in - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
            "different results for mfi_hegst")
    end do

    ! mfi short form (defaults: itype = 1, uplo = 'U')
    A_rf = A
    call chegst(1, 'U', N, A_rf, N, B_chol, N, info_rf)
    A_in = A
    call mfi_chegst(A_in, B_chol, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(A_in - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "different results for mfi_chegst")

    ! Lower triangle
    B_chol = B
    call cpotrf('L', N, B_chol, N, info)
    call assert(info == 0, "f77 cpotrf failed (uplo = 'L')")
    A_rf = A
    call chegst(1, 'L', N, A_rf, N, B_chol, N, info_rf)
    call assert(info_rf == 0, "f77 chegst failed (uplo = 'L')")
    A_in = A
    call mfi_hegst(A_in, B_chol, itype=1, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(A_in - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "different results for mfi_hegst (uplo = 'L')")

    ! Error paths
    A_in = A
    call mfi_hegst(A_in, B_chol, itype=0, info=info_mfi)
    call assert(info_mfi == -1001, "invalid itype not rejected by mfi_hegst")

    call mfi_hegst(A_in, B_chol, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_hegst")

    call mfi_hegst(A_in, B_chol(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short b not rejected by mfi_hegst")

    call mfi_hegst(A_in(1:1,1:N), B_chol, info=info_mfi)
    call assert(info_mfi == -1001, "short a not rejected by mfi_hegst")

    call mfi_force_cpu()
end subroutine
subroutine test_zhegst_gpu
    use f77_lapack, only: zhegst, f77_hegst, zpotrf
    use mfi_blas
    use mfi_lapack, only: mfi_hegst, mfi_zhegst

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    complex(REAL64) :: A(N,N), A_in(N,N), A_rf(N,N), B(N,N), B_chol(N,N)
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
    A(1,2) = cmplx(1.0_wp, 0.5_wp, wp)
    A(2,1) = conjg(A(1,2))

    ! Upper Cholesky factor of B
    B_chol = B
    call zpotrf('U', N, B_chol, N, info)
    call assert(info == 0, "f77 zpotrf failed")

    do itype = 1, 3
        ! Reference
        A_rf = A
        call zhegst(itype, 'U', N, A_rf, N, B_chol, N, info_rf)
        call assert(info_rf == 0, "f77 zhegst failed")

        ! mfi full form
        A_in = A
        call mfi_hegst(A_in, B_chol, itype=itype, uplo='U', info=info_mfi)
        call assert(info_mfi == info_rf .and. &
            all(abs(A_in - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
            "different results for mfi_hegst")
    end do

    ! mfi short form (defaults: itype = 1, uplo = 'U')
    A_rf = A
    call zhegst(1, 'U', N, A_rf, N, B_chol, N, info_rf)
    A_in = A
    call mfi_zhegst(A_in, B_chol, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(A_in - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "different results for mfi_zhegst")

    ! Lower triangle
    B_chol = B
    call zpotrf('L', N, B_chol, N, info)
    call assert(info == 0, "f77 zpotrf failed (uplo = 'L')")
    A_rf = A
    call zhegst(1, 'L', N, A_rf, N, B_chol, N, info_rf)
    call assert(info_rf == 0, "f77 zhegst failed (uplo = 'L')")
    A_in = A
    call mfi_hegst(A_in, B_chol, itype=1, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(A_in - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "different results for mfi_hegst (uplo = 'L')")

    ! Error paths
    A_in = A
    call mfi_hegst(A_in, B_chol, itype=0, info=info_mfi)
    call assert(info_mfi == -1001, "invalid itype not rejected by mfi_hegst")

    call mfi_hegst(A_in, B_chol, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_hegst")

    call mfi_hegst(A_in, B_chol(1:1,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short b not rejected by mfi_hegst")

    call mfi_hegst(A_in(1:1,1:N), B_chol, info=info_mfi)
    call assert(info_mfi == -1001, "short a not rejected by mfi_hegst")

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


