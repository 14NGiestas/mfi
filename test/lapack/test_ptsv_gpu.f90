  program test_ptsv_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sptsv, dptsv, cptsv, zptsv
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
 call test_sptsv_gpu 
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
        "testing [31ms[0m mfi_ptsv ([32mGPU[0m) against [31msptsv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dptsv_gpu 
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
        "testing [32md[0m mfi_ptsv ([32mGPU[0m) against [32mdptsv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cptsv_gpu 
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
        "testing [34mc[0m mfi_ptsv ([32mGPU[0m) against [34mcptsv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zptsv_gpu 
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
        "testing [33mz[0m mfi_ptsv ([32mGPU[0m) against [33mzptsv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sptsv_gpu
    use f77_lapack, only: sptsv, f77_ptsv
    use mfi_blas
    use mfi_lapack, only: mfi_ptsv, mfi_sptsv

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2
    real(REAL32) :: D(N), D_in(N)
    real(REAL32) :: E(N-1), B(N,NRHS), B_rf(N,NRHS)
    real(REAL32) :: E_in(N-1), B_in(N,NRHS)
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! Tridiagonal positive definite matrix (e=-1, d=4) and two right-hand sides
    E = -1.0_wp
    D = 4.0_wp
    B = reshape([1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp, &
                -1.0_wp, 0.5_wp, 2.0_wp, 1.0_wp], [N,NRHS])

    ! Test f77 interface
    E_in = E
    D_in = D
    B_in = B
    call sptsv(N, NRHS, D_in, E_in, B_in, N, info_rf)
    B_rf = B_in
    call assert(info_rf == 0, "f77 sptsv failed")

    ! Test mfi interface (short form)
    E_in = E
    D_in = D
    B_in = B
    call mfi_sptsv(D_in, E_in, B_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_sptsv")

    ! Test mfi interface (full form)
    E_in = E
    D_in = D
    B_in = B
    call mfi_ptsv(D_in, E_in, B_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_ptsv")

    call mfi_force_cpu()
end subroutine
subroutine test_dptsv_gpu
    use f77_lapack, only: dptsv, f77_ptsv
    use mfi_blas
    use mfi_lapack, only: mfi_ptsv, mfi_dptsv

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2
    real(REAL64) :: D(N), D_in(N)
    real(REAL64) :: E(N-1), B(N,NRHS), B_rf(N,NRHS)
    real(REAL64) :: E_in(N-1), B_in(N,NRHS)
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! Tridiagonal positive definite matrix (e=-1, d=4) and two right-hand sides
    E = -1.0_wp
    D = 4.0_wp
    B = reshape([1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp, &
                -1.0_wp, 0.5_wp, 2.0_wp, 1.0_wp], [N,NRHS])

    ! Test f77 interface
    E_in = E
    D_in = D
    B_in = B
    call dptsv(N, NRHS, D_in, E_in, B_in, N, info_rf)
    B_rf = B_in
    call assert(info_rf == 0, "f77 dptsv failed")

    ! Test mfi interface (short form)
    E_in = E
    D_in = D
    B_in = B
    call mfi_dptsv(D_in, E_in, B_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dptsv")

    ! Test mfi interface (full form)
    E_in = E
    D_in = D
    B_in = B
    call mfi_ptsv(D_in, E_in, B_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_ptsv")

    call mfi_force_cpu()
end subroutine
subroutine test_cptsv_gpu
    use f77_lapack, only: cptsv, f77_ptsv
    use mfi_blas
    use mfi_lapack, only: mfi_ptsv, mfi_cptsv

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2
    real(REAL32) :: D(N), D_in(N)
    complex(REAL32) :: E(N-1), B(N,NRHS), B_rf(N,NRHS)
    complex(REAL32) :: E_in(N-1), B_in(N,NRHS)
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! Tridiagonal positive definite matrix (e=-1, d=4) and two right-hand sides
    E = -1.0_wp
    D = 4.0_wp
    B = reshape([1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp, &
                -1.0_wp, 0.5_wp, 2.0_wp, 1.0_wp], [N,NRHS])

    ! Test f77 interface
    E_in = E
    D_in = D
    B_in = B
    call cptsv(N, NRHS, D_in, E_in, B_in, N, info_rf)
    B_rf = B_in
    call assert(info_rf == 0, "f77 cptsv failed")

    ! Test mfi interface (short form)
    E_in = E
    D_in = D
    B_in = B
    call mfi_cptsv(D_in, E_in, B_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_cptsv")

    ! Test mfi interface (full form)
    E_in = E
    D_in = D
    B_in = B
    call mfi_ptsv(D_in, E_in, B_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_ptsv")

    call mfi_force_cpu()
end subroutine
subroutine test_zptsv_gpu
    use f77_lapack, only: zptsv, f77_ptsv
    use mfi_blas
    use mfi_lapack, only: mfi_ptsv, mfi_zptsv

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2
    real(REAL64) :: D(N), D_in(N)
    complex(REAL64) :: E(N-1), B(N,NRHS), B_rf(N,NRHS)
    complex(REAL64) :: E_in(N-1), B_in(N,NRHS)
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! Tridiagonal positive definite matrix (e=-1, d=4) and two right-hand sides
    E = -1.0_wp
    D = 4.0_wp
    B = reshape([1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp, &
                -1.0_wp, 0.5_wp, 2.0_wp, 1.0_wp], [N,NRHS])

    ! Test f77 interface
    E_in = E
    D_in = D
    B_in = B
    call zptsv(N, NRHS, D_in, E_in, B_in, N, info_rf)
    B_rf = B_in
    call assert(info_rf == 0, "f77 zptsv failed")

    ! Test mfi interface (short form)
    E_in = E
    D_in = D
    B_in = B
    call mfi_zptsv(D_in, E_in, B_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_zptsv")

    ! Test mfi interface (full form)
    E_in = E
    D_in = D
    B_in = B
    call mfi_ptsv(D_in, E_in, B_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_ptsv")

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


