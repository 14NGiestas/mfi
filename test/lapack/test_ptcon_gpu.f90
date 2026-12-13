  program test_ptcon_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sptcon, dptcon, cptcon, zptcon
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
 call test_sptcon_gpu 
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
        "testing [31ms[0m mfi_ptcon ([32mGPU[0m) against [31msptcon[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dptcon_gpu 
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
        "testing [32md[0m mfi_ptcon ([32mGPU[0m) against [32mdptcon[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cptcon_gpu 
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
        "testing [34mc[0m mfi_ptcon ([32mGPU[0m) against [34mcptcon[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zptcon_gpu 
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
        "testing [33mz[0m mfi_ptcon ([32mGPU[0m) against [33mzptcon[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sptcon_gpu
    use f77_lapack, only: sptcon, spttrf, sgttrf
    use mfi_blas
    use mfi_lapack, only: mfi_ptcon, mfi_sptcon

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    real(REAL32) :: D(N)
    real(REAL32) :: E(N-1)
    real(REAL32) :: work(2*N)
    real(REAL32) :: anorm, rcond_rf, rcond_mfi
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! SPD tridiagonal matrix (diagonal 4, subdiagonal -1) and its factors
    D = 4.0_wp
    E = -1.0_wp
    anorm = 6.0_wp  ! 1-norm of the tridiagonal matrix
    block
        real(REAL32) :: D_f(N)
        real(REAL32) :: E_f(N-1)
        integer :: info_f
        D_f = D
        E_f = E
        call spttrf(N, D_f, E_f, info_f)
        call assert(info_f == 0, "f77 spttrf failed")
        D = D_f
        E = E_f
    end block

    ! Test f77 interface
    call sptcon(N, D, E, anorm, rcond_rf, work, info_rf)
    call assert(info_rf == 0 .and. rcond_rf > 0.0_wp .and. rcond_rf < 1.0_wp, "f77 sptcon failed")

    ! Test mfi interface
    call mfi_sptcon(D, E, anorm, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_sptcon")

    ! Generic entry point
    call mfi_ptcon(D, E, anorm, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_ptcon")

    ! n=0
    block
        real(REAL32) :: D0(0)
        real(REAL32) :: E0(0)
        integer :: info0
        call mfi_sptcon(D0, E0, 1.0_wp, rcond_mfi, info=info0)
        call assert(info0 == 0 .and. abs(rcond_mfi - 1.0_wp) < epsilon(1.0_wp), &
            "n=0 should succeed for mfi_sptcon")
    end block


    ! Short buffers are rejected
    block
        real(REAL32) :: E_bad(1)
        integer :: info0
        E_bad = 0.0_wp
        call mfi_sptcon(D, E_bad, anorm, rcond_mfi, info=info0)
        call assert(info0 == -1001, "short e not rejected by mfi_sptcon")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dptcon_gpu
    use f77_lapack, only: dptcon, dpttrf, dgttrf
    use mfi_blas
    use mfi_lapack, only: mfi_ptcon, mfi_dptcon

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    real(REAL64) :: D(N)
    real(REAL64) :: E(N-1)
    real(REAL64) :: work(2*N)
    real(REAL64) :: anorm, rcond_rf, rcond_mfi
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! SPD tridiagonal matrix (diagonal 4, subdiagonal -1) and its factors
    D = 4.0_wp
    E = -1.0_wp
    anorm = 6.0_wp  ! 1-norm of the tridiagonal matrix
    block
        real(REAL64) :: D_f(N)
        real(REAL64) :: E_f(N-1)
        integer :: info_f
        D_f = D
        E_f = E
        call dpttrf(N, D_f, E_f, info_f)
        call assert(info_f == 0, "f77 dpttrf failed")
        D = D_f
        E = E_f
    end block

    ! Test f77 interface
    call dptcon(N, D, E, anorm, rcond_rf, work, info_rf)
    call assert(info_rf == 0 .and. rcond_rf > 0.0_wp .and. rcond_rf < 1.0_wp, "f77 dptcon failed")

    ! Test mfi interface
    call mfi_dptcon(D, E, anorm, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_dptcon")

    ! Generic entry point
    call mfi_ptcon(D, E, anorm, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_ptcon")

    ! n=0
    block
        real(REAL64) :: D0(0)
        real(REAL64) :: E0(0)
        integer :: info0
        call mfi_dptcon(D0, E0, 1.0_wp, rcond_mfi, info=info0)
        call assert(info0 == 0 .and. abs(rcond_mfi - 1.0_wp) < epsilon(1.0_wp), &
            "n=0 should succeed for mfi_dptcon")
    end block


    ! Short buffers are rejected
    block
        real(REAL64) :: E_bad(1)
        integer :: info0
        E_bad = 0.0_wp
        call mfi_dptcon(D, E_bad, anorm, rcond_mfi, info=info0)
        call assert(info0 == -1001, "short e not rejected by mfi_dptcon")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_cptcon_gpu
    use f77_lapack, only: cptcon, cpttrf, cgttrf
    use mfi_blas
    use mfi_lapack, only: mfi_ptcon, mfi_cptcon

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    real(REAL32) :: D(N)
    complex(REAL32) :: E(N-1)
    real(REAL32) :: work(2*N)
    real(REAL32) :: anorm, rcond_rf, rcond_mfi
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! SPD tridiagonal matrix (diagonal 4, subdiagonal -1) and its factors
    D = 4.0_wp
    E = -1.0_wp
    anorm = 6.0_wp  ! 1-norm of the tridiagonal matrix
    block
        real(REAL32) :: D_f(N)
        complex(REAL32) :: E_f(N-1)
        integer :: info_f
        D_f = D
        E_f = E
        call cpttrf(N, D_f, E_f, info_f)
        call assert(info_f == 0, "f77 cpttrf failed")
        D = D_f
        E = E_f
    end block

    ! Test f77 interface
    call cptcon(N, D, E, anorm, rcond_rf, work, info_rf)
    call assert(info_rf == 0 .and. rcond_rf > 0.0_wp .and. rcond_rf < 1.0_wp, "f77 cptcon failed")

    ! Test mfi interface
    call mfi_cptcon(D, E, anorm, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_cptcon")

    ! Generic entry point
    call mfi_ptcon(D, E, anorm, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_ptcon")

    ! n=0
    block
        real(REAL32) :: D0(0)
        complex(REAL32) :: E0(0)
        integer :: info0
        call mfi_cptcon(D0, E0, 1.0_wp, rcond_mfi, info=info0)
        call assert(info0 == 0 .and. abs(rcond_mfi - 1.0_wp) < epsilon(1.0_wp), &
            "n=0 should succeed for mfi_cptcon")
    end block


    ! Short buffers are rejected
    block
        complex(REAL32) :: E_bad(1)
        integer :: info0
        E_bad = 0.0_wp
        call mfi_cptcon(D, E_bad, anorm, rcond_mfi, info=info0)
        call assert(info0 == -1001, "short e not rejected by mfi_cptcon")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zptcon_gpu
    use f77_lapack, only: zptcon, zpttrf, zgttrf
    use mfi_blas
    use mfi_lapack, only: mfi_ptcon, mfi_zptcon

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    real(REAL64) :: D(N)
    complex(REAL64) :: E(N-1)
    real(REAL64) :: work(2*N)
    real(REAL64) :: anorm, rcond_rf, rcond_mfi
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! SPD tridiagonal matrix (diagonal 4, subdiagonal -1) and its factors
    D = 4.0_wp
    E = -1.0_wp
    anorm = 6.0_wp  ! 1-norm of the tridiagonal matrix
    block
        real(REAL64) :: D_f(N)
        complex(REAL64) :: E_f(N-1)
        integer :: info_f
        D_f = D
        E_f = E
        call zpttrf(N, D_f, E_f, info_f)
        call assert(info_f == 0, "f77 zpttrf failed")
        D = D_f
        E = E_f
    end block

    ! Test f77 interface
    call zptcon(N, D, E, anorm, rcond_rf, work, info_rf)
    call assert(info_rf == 0 .and. rcond_rf > 0.0_wp .and. rcond_rf < 1.0_wp, "f77 zptcon failed")

    ! Test mfi interface
    call mfi_zptcon(D, E, anorm, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_zptcon")

    ! Generic entry point
    call mfi_ptcon(D, E, anorm, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_ptcon")

    ! n=0
    block
        real(REAL64) :: D0(0)
        complex(REAL64) :: E0(0)
        integer :: info0
        call mfi_zptcon(D0, E0, 1.0_wp, rcond_mfi, info=info0)
        call assert(info0 == 0 .and. abs(rcond_mfi - 1.0_wp) < epsilon(1.0_wp), &
            "n=0 should succeed for mfi_zptcon")
    end block


    ! Short buffers are rejected
    block
        complex(REAL64) :: E_bad(1)
        integer :: info0
        E_bad = 0.0_wp
        call mfi_zptcon(D, E_bad, anorm, rcond_mfi, info=info0)
        call assert(info0 == -1001, "short e not rejected by mfi_zptcon")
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


