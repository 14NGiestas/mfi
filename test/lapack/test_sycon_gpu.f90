  program test_sycon_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: ssycon, dsycon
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
 call test_ssycon_gpu 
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
        "testing [31ms[0m mfi_sycon ([32mGPU[0m) against [31mssycon[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dsycon_gpu 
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
        "testing [32md[0m mfi_sycon ([32mGPU[0m) against [32mdsycon[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_ssycon_gpu
    use f77_lapack, only: ssycon, ssytrf
    use mfi_blas
    use mfi_lapack, only: mfi_sycon, mfi_ssycon

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    real(REAL32) :: A(N,N), A_fact(N,N), A_mfi(N,N)
    real(REAL32) :: work(2*N)
    real(REAL32), allocatable :: work_trf(:)
    integer :: iwork(N)
    integer :: IPIV(N), IPIV_mfi(N), info_trf, info_rf, info_mfi, lwork, i
    real(REAL32) :: anorm, rcond_rf, rcond_mfi

    call mfi_force_gpu()

    ! Hermitian indefinite matrix with a zero leading diagonal (forces pivoting)
    A = 0.0_wp
    A(1,2) = cmplx(1.0_wp, 1.0_wp, wp); A(2,1) = cmplx(1.0_wp, -1.0_wp, wp)
    A(3,3) = 1.0_wp
    anorm = maxval(sum(abs(A), dim=1))

    ! Factorize (f77) - the condition estimator works on the factors
    A_fact = A
    allocate(work_trf(1))
    lwork = -1
    call ssytrf('U', N, A_fact, N, IPIV, work_trf, lwork, info_trf)
    call assert(info_trf == 0, "workspace query failed for ssytrf")
    lwork = int(real(work_trf(1), wp))
    deallocate(work_trf)
    allocate(work_trf(max(1, lwork)))
    A_fact = A
    call ssytrf('U', N, A_fact, N, IPIV, work_trf, lwork, info_trf)
    call assert(info_trf == 0, "f77 ssytrf failed")
    call assert(any(IPIV /= [(i, i=1,N)]), "reference did not pivot")
    deallocate(work_trf)

    ! Test f77 interface
    call ssycon('U', N, A_fact, N, IPIV, anorm, rcond_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 ssycon failed")

    ! Test mfi interface
    A_mfi = A_fact
    IPIV_mfi = IPIV
    call mfi_ssycon(A_mfi, IPIV_mfi, anorm, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_ssycon")

    ! Lower triangle via the generic entry point
    block
        real(REAL32) :: A_L(N,N), A_L_rf(N,N)
        integer :: IPIV_L(N), info_L
        A_L_rf = A
        allocate(work_trf(max(1, lwork)))
        call ssytrf('L', N, A_L_rf, N, IPIV_L, work_trf, lwork, info_trf)
        deallocate(work_trf)
        call assert(info_trf == 0, "f77 ssytrf failed (uplo='L')")
        A_L = A_L_rf
        call ssycon('L', N, A_L_rf, N, IPIV_L, anorm, rcond_rf, work, iwork, info_rf)
        call mfi_sycon(A_L, IPIV_L, anorm, rcond_mfi, uplo='L', info=info_mfi)
        call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                    "uplo='L' results differ for mfi_sycon")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dsycon_gpu
    use f77_lapack, only: dsycon, dsytrf
    use mfi_blas
    use mfi_lapack, only: mfi_sycon, mfi_dsycon

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    real(REAL64) :: A(N,N), A_fact(N,N), A_mfi(N,N)
    real(REAL64) :: work(2*N)
    real(REAL64), allocatable :: work_trf(:)
    integer :: iwork(N)
    integer :: IPIV(N), IPIV_mfi(N), info_trf, info_rf, info_mfi, lwork, i
    real(REAL64) :: anorm, rcond_rf, rcond_mfi

    call mfi_force_gpu()

    ! Hermitian indefinite matrix with a zero leading diagonal (forces pivoting)
    A = 0.0_wp
    A(1,2) = cmplx(1.0_wp, 1.0_wp, wp); A(2,1) = cmplx(1.0_wp, -1.0_wp, wp)
    A(3,3) = 1.0_wp
    anorm = maxval(sum(abs(A), dim=1))

    ! Factorize (f77) - the condition estimator works on the factors
    A_fact = A
    allocate(work_trf(1))
    lwork = -1
    call dsytrf('U', N, A_fact, N, IPIV, work_trf, lwork, info_trf)
    call assert(info_trf == 0, "workspace query failed for dsytrf")
    lwork = int(real(work_trf(1), wp))
    deallocate(work_trf)
    allocate(work_trf(max(1, lwork)))
    A_fact = A
    call dsytrf('U', N, A_fact, N, IPIV, work_trf, lwork, info_trf)
    call assert(info_trf == 0, "f77 dsytrf failed")
    call assert(any(IPIV /= [(i, i=1,N)]), "reference did not pivot")
    deallocate(work_trf)

    ! Test f77 interface
    call dsycon('U', N, A_fact, N, IPIV, anorm, rcond_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 dsycon failed")

    ! Test mfi interface
    A_mfi = A_fact
    IPIV_mfi = IPIV
    call mfi_dsycon(A_mfi, IPIV_mfi, anorm, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_dsycon")

    ! Lower triangle via the generic entry point
    block
        real(REAL64) :: A_L(N,N), A_L_rf(N,N)
        integer :: IPIV_L(N), info_L
        A_L_rf = A
        allocate(work_trf(max(1, lwork)))
        call dsytrf('L', N, A_L_rf, N, IPIV_L, work_trf, lwork, info_trf)
        deallocate(work_trf)
        call assert(info_trf == 0, "f77 dsytrf failed (uplo='L')")
        A_L = A_L_rf
        call dsycon('L', N, A_L_rf, N, IPIV_L, anorm, rcond_rf, work, iwork, info_rf)
        call mfi_sycon(A_L, IPIV_L, anorm, rcond_mfi, uplo='L', info=info_mfi)
        call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                    "uplo='L' results differ for mfi_sycon")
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


