  program test_orgr2_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sorgr2, dorgr2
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
 call test_sorgr2_gpu 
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
        "testing [31ms[0m mfi_orgr2 ([32mGPU[0m) against [31msorgr2[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dorgr2_gpu 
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
        "testing [32md[0m mfi_orgr2 ([32mGPU[0m) against [32mdorgr2[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sorgr2_gpu
    use f77_lapack, only: sorgr2, f77_orgr2, sgerq2
    use mfi_blas
    use mfi_lapack, only: mfi_orgr2, mfi_sorgr2

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 2, N = 3
    real(REAL32) :: A(M,N), A_rf(M,N), A_mfi(M,N), tau(min(M,N))
    real(REAL32), allocatable :: work(:)
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! Create a test matrix
    A(1,1) = 2.0_wp; A(1,2) = 1.0_wp; A(1,3) = 1.0_wp
    A(2,1) = 1.0_wp; A(2,2) = 2.0_wp; A(2,3) = 1.0_wp

    ! Factorize (RQ) to get tau and Householder vectors
    allocate(work(M*N))
    A_rf = A
    call sgerq2(M, N, A_rf, M, tau, work, info)
    if (info /= 0) return

    ! Test f77 interface - generate Q from factorized data
    call sorgr2(M, N, min(M,N), A_rf, M, tau, work, info_rf)

    ! Test mfi interface (short form)
    A_mfi = A
    call sgerq2(M, N, A_mfi, M, tau, work, info)
    if (info /= 0) return
    call mfi_sorgr2(A_mfi, tau, k=min(M,N), info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_sorgr2")

    ! Test mfi interface (full form)
    A_mfi = A
    call sgerq2(M, N, A_mfi, M, tau, work, info)
    if (info /= 0) return
    call mfi_orgr2(A_mfi, tau, k=min(M,N), info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_orgr2")

    deallocate(work)
    call mfi_force_cpu()
end subroutine
subroutine test_dorgr2_gpu
    use f77_lapack, only: dorgr2, f77_orgr2, dgerq2
    use mfi_blas
    use mfi_lapack, only: mfi_orgr2, mfi_dorgr2

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 2, N = 3
    real(REAL64) :: A(M,N), A_rf(M,N), A_mfi(M,N), tau(min(M,N))
    real(REAL64), allocatable :: work(:)
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! Create a test matrix
    A(1,1) = 2.0_wp; A(1,2) = 1.0_wp; A(1,3) = 1.0_wp
    A(2,1) = 1.0_wp; A(2,2) = 2.0_wp; A(2,3) = 1.0_wp

    ! Factorize (RQ) to get tau and Householder vectors
    allocate(work(M*N))
    A_rf = A
    call dgerq2(M, N, A_rf, M, tau, work, info)
    if (info /= 0) return

    ! Test f77 interface - generate Q from factorized data
    call dorgr2(M, N, min(M,N), A_rf, M, tau, work, info_rf)

    ! Test mfi interface (short form)
    A_mfi = A
    call dgerq2(M, N, A_mfi, M, tau, work, info)
    if (info /= 0) return
    call mfi_dorgr2(A_mfi, tau, k=min(M,N), info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_dorgr2")

    ! Test mfi interface (full form)
    A_mfi = A
    call dgerq2(M, N, A_mfi, M, tau, work, info)
    if (info /= 0) return
    call mfi_orgr2(A_mfi, tau, k=min(M,N), info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_orgr2")

    deallocate(work)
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


