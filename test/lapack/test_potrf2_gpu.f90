  program test_potrf2_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: spotrf2, dpotrf2, cpotrf2, zpotrf2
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
 call test_spotrf2_gpu 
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
        "testing [31ms[0m mfi_potrf2 ([32mGPU[0m) against [31mspotrf2[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dpotrf2_gpu 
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
        "testing [32md[0m mfi_potrf2 ([32mGPU[0m) against [32mdpotrf2[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cpotrf2_gpu 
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
        "testing [34mc[0m mfi_potrf2 ([32mGPU[0m) against [34mcpotrf2[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zpotrf2_gpu 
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
        "testing [33mz[0m mfi_potrf2 ([32mGPU[0m) against [33mzpotrf2[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_spotrf2_gpu
    use f77_lapack, only: spotrf2, f77_potrf2
    use mfi_blas
    use mfi_lapack, only: mfi_potrf2, mfi_spotrf2


    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    real(REAL32) :: A(N,N), A_in(N,N), A_rf(N,N)
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! Create a positive definite matrix
    A = reshape([4.0_wp, 1.0_wp, 1.0_wp, &
                 1.0_wp, 4.0_wp, 1.0_wp, &
                 1.0_wp, 1.0_wp, 4.0_wp], [N,N])


    ! Test f77 interface
    A_in = A
    call spotrf2('U', N, A_in, N, info)
    A_rf = A_in
    info_rf = info

    ! Check if factorization was successful
    call assert(info == 0, "f77_spotrf2 failed")

    ! Test mfi interface (short form)
    A_in = A
    call mfi_spotrf2(A_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_spotrf2")

    ! Test mfi interface (full form)
    A_in = A
    call mfi_potrf2(A_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_potrf2")

    ! Non-positive-definite input reports info > 0 (same as the reference)
    block
        real(REAL32) :: A_n(N,N), A_n_rf(N,N)
        integer :: info_n, info_n_rf
        A_n = 0.0_wp
        A_n_rf = A_n
        call spotrf2('U', N, A_n_rf, N, info_n_rf)
        call mfi_spotrf2(A_n, info=info_n)
        call assert(info_n == info_n_rf .and. info_n > 0, &
            "non-PD info differs for mfi_spotrf2")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dpotrf2_gpu
    use f77_lapack, only: dpotrf2, f77_potrf2
    use mfi_blas
    use mfi_lapack, only: mfi_potrf2, mfi_dpotrf2


    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    real(REAL64) :: A(N,N), A_in(N,N), A_rf(N,N)
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! Create a positive definite matrix
    A = reshape([4.0_wp, 1.0_wp, 1.0_wp, &
                 1.0_wp, 4.0_wp, 1.0_wp, &
                 1.0_wp, 1.0_wp, 4.0_wp], [N,N])


    ! Test f77 interface
    A_in = A
    call dpotrf2('U', N, A_in, N, info)
    A_rf = A_in
    info_rf = info

    ! Check if factorization was successful
    call assert(info == 0, "f77_dpotrf2 failed")

    ! Test mfi interface (short form)
    A_in = A
    call mfi_dpotrf2(A_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dpotrf2")

    ! Test mfi interface (full form)
    A_in = A
    call mfi_potrf2(A_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_potrf2")

    ! Non-positive-definite input reports info > 0 (same as the reference)
    block
        real(REAL64) :: A_n(N,N), A_n_rf(N,N)
        integer :: info_n, info_n_rf
        A_n = 0.0_wp
        A_n_rf = A_n
        call dpotrf2('U', N, A_n_rf, N, info_n_rf)
        call mfi_dpotrf2(A_n, info=info_n)
        call assert(info_n == info_n_rf .and. info_n > 0, &
            "non-PD info differs for mfi_dpotrf2")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_cpotrf2_gpu
    use f77_lapack, only: cpotrf2, f77_potrf2
    use mfi_blas
    use mfi_lapack, only: mfi_potrf2, mfi_cpotrf2


    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    complex(REAL32) :: A(N,N), A_in(N,N), A_rf(N,N)
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! Create a positive definite matrix
    A = reshape([4.0_wp, 1.0_wp, 1.0_wp, &
                 1.0_wp, 4.0_wp, 1.0_wp, &
                 1.0_wp, 1.0_wp, 4.0_wp], [N,N])


    ! Test f77 interface
    A_in = A
    call cpotrf2('U', N, A_in, N, info)
    A_rf = A_in
    info_rf = info

    ! Check if factorization was successful
    call assert(info == 0, "f77_cpotrf2 failed")

    ! Test mfi interface (short form)
    A_in = A
    call mfi_cpotrf2(A_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_cpotrf2")

    ! Test mfi interface (full form)
    A_in = A
    call mfi_potrf2(A_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_potrf2")

    ! Non-positive-definite input reports info > 0 (same as the reference)
    block
        complex(REAL32) :: A_n(N,N), A_n_rf(N,N)
        integer :: info_n, info_n_rf
        A_n = 0.0_wp
        A_n_rf = A_n
        call cpotrf2('U', N, A_n_rf, N, info_n_rf)
        call mfi_cpotrf2(A_n, info=info_n)
        call assert(info_n == info_n_rf .and. info_n > 0, &
            "non-PD info differs for mfi_cpotrf2")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zpotrf2_gpu
    use f77_lapack, only: zpotrf2, f77_potrf2
    use mfi_blas
    use mfi_lapack, only: mfi_potrf2, mfi_zpotrf2


    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    complex(REAL64) :: A(N,N), A_in(N,N), A_rf(N,N)
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! Create a positive definite matrix
    A = reshape([4.0_wp, 1.0_wp, 1.0_wp, &
                 1.0_wp, 4.0_wp, 1.0_wp, &
                 1.0_wp, 1.0_wp, 4.0_wp], [N,N])


    ! Test f77 interface
    A_in = A
    call zpotrf2('U', N, A_in, N, info)
    A_rf = A_in
    info_rf = info

    ! Check if factorization was successful
    call assert(info == 0, "f77_zpotrf2 failed")

    ! Test mfi interface (short form)
    A_in = A
    call mfi_zpotrf2(A_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_zpotrf2")

    ! Test mfi interface (full form)
    A_in = A
    call mfi_potrf2(A_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_potrf2")

    ! Non-positive-definite input reports info > 0 (same as the reference)
    block
        complex(REAL64) :: A_n(N,N), A_n_rf(N,N)
        integer :: info_n, info_n_rf
        A_n = 0.0_wp
        A_n_rf = A_n
        call zpotrf2('U', N, A_n_rf, N, info_n_rf)
        call mfi_zpotrf2(A_n, info=info_n)
        call assert(info_n == info_n_rf .and. info_n > 0, &
            "non-PD info differs for mfi_zpotrf2")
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


