  program test_sterf_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: ssterf, dsterf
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
 call test_ssterf_gpu 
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
        "testing [31ms[0m mfi_sterf ([32mGPU[0m) against [31mssterf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dsterf_gpu 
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
        "testing [32md[0m mfi_sterf ([32mGPU[0m) against [32mdsterf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_ssterf_gpu
    use f77_lapack, only: ssterf
    use mfi_blas
    use mfi_lapack, only: mfi_sterf, mfi_ssterf

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    real(REAL32) :: D(N), E(N-1), D_rf(N), E_rf(N-1), D_mfi(N), E_mfi(N-1)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Tridiagonal data
    D = [1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp]
    E = 0.5_wp

    ! Test f77 interface
    D_rf = D
    E_rf = E
    call ssterf(N, D_rf, E_rf, info_rf)
    call assert(info_rf == 0, "f77 ssterf failed")

    ! Test mfi interface
    D_mfi = D
    E_mfi = E
    call mfi_ssterf(D_mfi, E_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_ssterf")

    ! Generic entry point
    D_mfi = D
    E_mfi = E
    call mfi_sterf(D_mfi, E_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_sterf")

    ! n=0, n=1 (empty E) and short E
    block
        real(REAL32) :: D0(0), D1(1), E0(0), DN(N), E_bad(1)
        integer :: info0
        call mfi_ssterf(D0, E0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_ssterf")
        D1 = 2.0_wp
        call mfi_ssterf(D1, E0, info=info0)
        call assert(info0 == 0 .and. abs(D1(1) - 2.0_wp) < sqrt(epsilon(1.0_wp)), &
            "n=1 results differ for mfi_ssterf")
        DN = D
        E_bad = 0.0_wp
        call mfi_ssterf(DN, E_bad, info=info0)
        call assert(info0 == -1001, "short e not rejected by mfi_ssterf")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dsterf_gpu
    use f77_lapack, only: dsterf
    use mfi_blas
    use mfi_lapack, only: mfi_sterf, mfi_dsterf

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    real(REAL64) :: D(N), E(N-1), D_rf(N), E_rf(N-1), D_mfi(N), E_mfi(N-1)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Tridiagonal data
    D = [1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp]
    E = 0.5_wp

    ! Test f77 interface
    D_rf = D
    E_rf = E
    call dsterf(N, D_rf, E_rf, info_rf)
    call assert(info_rf == 0, "f77 dsterf failed")

    ! Test mfi interface
    D_mfi = D
    E_mfi = E
    call mfi_dsterf(D_mfi, E_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dsterf")

    ! Generic entry point
    D_mfi = D
    E_mfi = E
    call mfi_sterf(D_mfi, E_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_sterf")

    ! n=0, n=1 (empty E) and short E
    block
        real(REAL64) :: D0(0), D1(1), E0(0), DN(N), E_bad(1)
        integer :: info0
        call mfi_dsterf(D0, E0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_dsterf")
        D1 = 2.0_wp
        call mfi_dsterf(D1, E0, info=info0)
        call assert(info0 == 0 .and. abs(D1(1) - 2.0_wp) < sqrt(epsilon(1.0_wp)), &
            "n=1 results differ for mfi_dsterf")
        DN = D
        E_bad = 0.0_wp
        call mfi_dsterf(DN, E_bad, info=info0)
        call assert(info0 == -1001, "short e not rejected by mfi_dsterf")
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


