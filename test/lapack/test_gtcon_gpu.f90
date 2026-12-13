  program test_gtcon_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sgtcon, dgtcon, cgtcon, zgtcon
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
 call test_sgtcon_gpu 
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
        "testing [31ms[0m mfi_gtcon ([32mGPU[0m) against [31msgtcon[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dgtcon_gpu 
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
        "testing [32md[0m mfi_gtcon ([32mGPU[0m) against [32mdgtcon[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cgtcon_gpu 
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
        "testing [34mc[0m mfi_gtcon ([32mGPU[0m) against [34mcgtcon[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zgtcon_gpu 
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
        "testing [33mz[0m mfi_gtcon ([32mGPU[0m) against [33mzgtcon[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sgtcon_gpu
    use f77_lapack, only: sgtcon, spttrf, sgttrf
    use mfi_blas
    use mfi_lapack, only: mfi_gtcon, mfi_sgtcon

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    real(REAL32) :: DL(N-1), D(N), DU(N-1), DU2(N-2)
    real(REAL32) :: work(2*N)
    integer :: IPIV(N)
    integer :: iwork(N)
    real(REAL32) :: anorm, rcond_rf, rcond_mfi
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    DL = -2.0_wp
    D = 4.0_wp
    DU = -1.0_wp
    anorm = 7.0_wp  ! 1-norm of the tridiagonal matrix
    block
        real(REAL32) :: DL_f(N-1), D_f(N), DU_f(N-1), DU2_f(N-2)
        integer :: info_f
        DL_f = DL
        D_f = D
        DU_f = DU
        call sgttrf(N, DL_f, D_f, DU_f, DU2_f, IPIV, info_f)
        call assert(info_f == 0, "f77 sgttrf failed")
        DL = DL_f
        D = D_f
        DU = DU_f
        DU2 = DU2_f
    end block

    ! Test f77 interface
    call sgtcon('1', N, DL, D, DU, DU2, IPIV, anorm, rcond_rf, work, iwork, info_rf)
    call assert(info_rf == 0 .and. rcond_rf > 0.0_wp .and. rcond_rf < 1.0_wp, "f77 sgtcon failed")

    ! Test mfi interface
    call mfi_sgtcon(DL, D, DU, DU2, IPIV, anorm, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_sgtcon")

    ! Generic entry point
    call mfi_gtcon(DL, D, DU, DU2, IPIV, anorm, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_gtcon")

    ! n=0
    block
        real(REAL32) :: L0(0), D0(0), U0(0), U20(0)
        integer :: I0(0), info0
        I0 = 0
        call mfi_sgtcon(L0, D0, U0, U20, I0, 1.0_wp, rcond_mfi, info=info0)
        call assert(info0 == 0 .and. abs(rcond_mfi - 1.0_wp) < epsilon(1.0_wp), &
            "n=0 should succeed for mfi_sgtcon")
    end block

    ! The infinity norm is forwarded
    block
        real(REAL32) :: rcond_I, rcond_I_rf
        call sgtcon('I', N, DL, D, DU, DU2, IPIV, anorm, rcond_I_rf, work, iwork, info_rf)
        call mfi_sgtcon(DL, D, DU, DU2, IPIV, anorm, rcond_I, norm='I', info=info_mfi)
        call assert(info_mfi == info_rf .and. abs(rcond_I - rcond_I_rf) < sqrt(epsilon(1.0_wp)), &
            "infinity-norm results differ for mfi_sgtcon")
    end block

    ! Short buffers are rejected
    block
        integer :: info0
        call mfi_sgtcon(DL(1:1), D, DU, DU2, IPIV, anorm, rcond_mfi, info=info0)
        call assert(info0 == -1001, "short dl not rejected by mfi_sgtcon")
        call mfi_sgtcon(DL, D, DU, DU2, IPIV(1:1), anorm, rcond_mfi, info=info0)
        call assert(info0 == -1001, "short ipiv not rejected by mfi_sgtcon")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dgtcon_gpu
    use f77_lapack, only: dgtcon, dpttrf, dgttrf
    use mfi_blas
    use mfi_lapack, only: mfi_gtcon, mfi_dgtcon

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    real(REAL64) :: DL(N-1), D(N), DU(N-1), DU2(N-2)
    real(REAL64) :: work(2*N)
    integer :: IPIV(N)
    integer :: iwork(N)
    real(REAL64) :: anorm, rcond_rf, rcond_mfi
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    DL = -2.0_wp
    D = 4.0_wp
    DU = -1.0_wp
    anorm = 7.0_wp  ! 1-norm of the tridiagonal matrix
    block
        real(REAL64) :: DL_f(N-1), D_f(N), DU_f(N-1), DU2_f(N-2)
        integer :: info_f
        DL_f = DL
        D_f = D
        DU_f = DU
        call dgttrf(N, DL_f, D_f, DU_f, DU2_f, IPIV, info_f)
        call assert(info_f == 0, "f77 dgttrf failed")
        DL = DL_f
        D = D_f
        DU = DU_f
        DU2 = DU2_f
    end block

    ! Test f77 interface
    call dgtcon('1', N, DL, D, DU, DU2, IPIV, anorm, rcond_rf, work, iwork, info_rf)
    call assert(info_rf == 0 .and. rcond_rf > 0.0_wp .and. rcond_rf < 1.0_wp, "f77 dgtcon failed")

    ! Test mfi interface
    call mfi_dgtcon(DL, D, DU, DU2, IPIV, anorm, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_dgtcon")

    ! Generic entry point
    call mfi_gtcon(DL, D, DU, DU2, IPIV, anorm, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_gtcon")

    ! n=0
    block
        real(REAL64) :: L0(0), D0(0), U0(0), U20(0)
        integer :: I0(0), info0
        I0 = 0
        call mfi_dgtcon(L0, D0, U0, U20, I0, 1.0_wp, rcond_mfi, info=info0)
        call assert(info0 == 0 .and. abs(rcond_mfi - 1.0_wp) < epsilon(1.0_wp), &
            "n=0 should succeed for mfi_dgtcon")
    end block

    ! The infinity norm is forwarded
    block
        real(REAL64) :: rcond_I, rcond_I_rf
        call dgtcon('I', N, DL, D, DU, DU2, IPIV, anorm, rcond_I_rf, work, iwork, info_rf)
        call mfi_dgtcon(DL, D, DU, DU2, IPIV, anorm, rcond_I, norm='I', info=info_mfi)
        call assert(info_mfi == info_rf .and. abs(rcond_I - rcond_I_rf) < sqrt(epsilon(1.0_wp)), &
            "infinity-norm results differ for mfi_dgtcon")
    end block

    ! Short buffers are rejected
    block
        integer :: info0
        call mfi_dgtcon(DL(1:1), D, DU, DU2, IPIV, anorm, rcond_mfi, info=info0)
        call assert(info0 == -1001, "short dl not rejected by mfi_dgtcon")
        call mfi_dgtcon(DL, D, DU, DU2, IPIV(1:1), anorm, rcond_mfi, info=info0)
        call assert(info0 == -1001, "short ipiv not rejected by mfi_dgtcon")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_cgtcon_gpu
    use f77_lapack, only: cgtcon, cpttrf, cgttrf
    use mfi_blas
    use mfi_lapack, only: mfi_gtcon, mfi_cgtcon

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    complex(REAL32) :: DL(N-1), D(N), DU(N-1), DU2(N-2)
    complex(REAL32) :: work(2*N)
    integer :: IPIV(N)
    real(REAL32) :: anorm, rcond_rf, rcond_mfi
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    DL = -2.0_wp
    D = 4.0_wp
    DU = -1.0_wp
    anorm = 7.0_wp  ! 1-norm of the tridiagonal matrix
    block
        complex(REAL32) :: DL_f(N-1), D_f(N), DU_f(N-1), DU2_f(N-2)
        integer :: info_f
        DL_f = DL
        D_f = D
        DU_f = DU
        call cgttrf(N, DL_f, D_f, DU_f, DU2_f, IPIV, info_f)
        call assert(info_f == 0, "f77 cgttrf failed")
        DL = DL_f
        D = D_f
        DU = DU_f
        DU2 = DU2_f
    end block

    ! Test f77 interface
    call cgtcon('1', N, DL, D, DU, DU2, IPIV, anorm, rcond_rf, work, info_rf)
    call assert(info_rf == 0 .and. rcond_rf > 0.0_wp .and. rcond_rf < 1.0_wp, "f77 cgtcon failed")

    ! Test mfi interface
    call mfi_cgtcon(DL, D, DU, DU2, IPIV, anorm, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_cgtcon")

    ! Generic entry point
    call mfi_gtcon(DL, D, DU, DU2, IPIV, anorm, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_gtcon")

    ! n=0
    block
        complex(REAL32) :: L0(0), D0(0), U0(0), U20(0)
        integer :: I0(0), info0
        I0 = 0
        call mfi_cgtcon(L0, D0, U0, U20, I0, 1.0_wp, rcond_mfi, info=info0)
        call assert(info0 == 0 .and. abs(rcond_mfi - 1.0_wp) < epsilon(1.0_wp), &
            "n=0 should succeed for mfi_cgtcon")
    end block

    ! The infinity norm is forwarded
    block
        real(REAL32) :: rcond_I, rcond_I_rf
        call cgtcon('I', N, DL, D, DU, DU2, IPIV, anorm, rcond_I_rf, work, info_rf)
        call mfi_cgtcon(DL, D, DU, DU2, IPIV, anorm, rcond_I, norm='I', info=info_mfi)
        call assert(info_mfi == info_rf .and. abs(rcond_I - rcond_I_rf) < sqrt(epsilon(1.0_wp)), &
            "infinity-norm results differ for mfi_cgtcon")
    end block

    ! Short buffers are rejected
    block
        integer :: info0
        call mfi_cgtcon(DL(1:1), D, DU, DU2, IPIV, anorm, rcond_mfi, info=info0)
        call assert(info0 == -1001, "short dl not rejected by mfi_cgtcon")
        call mfi_cgtcon(DL, D, DU, DU2, IPIV(1:1), anorm, rcond_mfi, info=info0)
        call assert(info0 == -1001, "short ipiv not rejected by mfi_cgtcon")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zgtcon_gpu
    use f77_lapack, only: zgtcon, zpttrf, zgttrf
    use mfi_blas
    use mfi_lapack, only: mfi_gtcon, mfi_zgtcon

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    complex(REAL64) :: DL(N-1), D(N), DU(N-1), DU2(N-2)
    complex(REAL64) :: work(2*N)
    integer :: IPIV(N)
    real(REAL64) :: anorm, rcond_rf, rcond_mfi
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    DL = -2.0_wp
    D = 4.0_wp
    DU = -1.0_wp
    anorm = 7.0_wp  ! 1-norm of the tridiagonal matrix
    block
        complex(REAL64) :: DL_f(N-1), D_f(N), DU_f(N-1), DU2_f(N-2)
        integer :: info_f
        DL_f = DL
        D_f = D
        DU_f = DU
        call zgttrf(N, DL_f, D_f, DU_f, DU2_f, IPIV, info_f)
        call assert(info_f == 0, "f77 zgttrf failed")
        DL = DL_f
        D = D_f
        DU = DU_f
        DU2 = DU2_f
    end block

    ! Test f77 interface
    call zgtcon('1', N, DL, D, DU, DU2, IPIV, anorm, rcond_rf, work, info_rf)
    call assert(info_rf == 0 .and. rcond_rf > 0.0_wp .and. rcond_rf < 1.0_wp, "f77 zgtcon failed")

    ! Test mfi interface
    call mfi_zgtcon(DL, D, DU, DU2, IPIV, anorm, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_zgtcon")

    ! Generic entry point
    call mfi_gtcon(DL, D, DU, DU2, IPIV, anorm, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_gtcon")

    ! n=0
    block
        complex(REAL64) :: L0(0), D0(0), U0(0), U20(0)
        integer :: I0(0), info0
        I0 = 0
        call mfi_zgtcon(L0, D0, U0, U20, I0, 1.0_wp, rcond_mfi, info=info0)
        call assert(info0 == 0 .and. abs(rcond_mfi - 1.0_wp) < epsilon(1.0_wp), &
            "n=0 should succeed for mfi_zgtcon")
    end block

    ! The infinity norm is forwarded
    block
        real(REAL64) :: rcond_I, rcond_I_rf
        call zgtcon('I', N, DL, D, DU, DU2, IPIV, anorm, rcond_I_rf, work, info_rf)
        call mfi_zgtcon(DL, D, DU, DU2, IPIV, anorm, rcond_I, norm='I', info=info_mfi)
        call assert(info_mfi == info_rf .and. abs(rcond_I - rcond_I_rf) < sqrt(epsilon(1.0_wp)), &
            "infinity-norm results differ for mfi_zgtcon")
    end block

    ! Short buffers are rejected
    block
        integer :: info0
        call mfi_zgtcon(DL(1:1), D, DU, DU2, IPIV, anorm, rcond_mfi, info=info0)
        call assert(info0 == -1001, "short dl not rejected by mfi_zgtcon")
        call mfi_zgtcon(DL, D, DU, DU2, IPIV(1:1), anorm, rcond_mfi, info=info0)
        call assert(info0 == -1001, "short ipiv not rejected by mfi_zgtcon")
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


