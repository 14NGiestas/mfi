  program test_spcon_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sspcon, dspcon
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
 call test_sspcon_gpu 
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
        "testing [31ms[0m mfi_spcon ([32mGPU[0m) against [31msspcon[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dspcon_gpu 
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
        "testing [32md[0m mfi_spcon ([32mGPU[0m) against [32mdspcon[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sspcon_gpu
    use f77_lapack, only: sspcon, ssptrf
    use mfi_blas
    use mfi_lapack, only: mfi_spcon, mfi_sspcon

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3, NP = N*(N+1)/2
    real(REAL32) :: F(N,N), AP(NP), AP_f(NP)
    real(REAL32) :: work(2*N)
    integer :: iwork(N)
    integer :: IPIV(N), info, info_rf, info_mfi, i
    real(REAL32) :: anorm, rcond_rf, rcond_mfi

    call mfi_force_gpu()

    ! Hermitian (symmetric for real types) indefinite matrix
    ! Real symmetric, hence also Hermitian - valid for both ?spcon and ?hpcon
    F = 0.0_wp
    F(1,2) = 1.0_wp; F(2,1) = 1.0_wp
    F(1,3) = 2.0_wp; F(3,1) = 2.0_wp
    F(2,3) = 1.0_wp; F(3,2) = 1.0_wp
    F(3,3) = 1.0_wp
    anorm = maxval(sum(abs(F), dim=1))

    ! Packed upper triangle
    AP = 0.0_wp
    AP(1) = F(1,1); AP(2) = F(1,2); AP(3) = F(2,2)
    AP(4) = F(1,3); AP(5) = F(2,3); AP(6) = F(3,3)

    ! Factorize
    AP_f = AP
    call ssptrf('U', N, AP_f, IPIV, info)
    call assert(info == 0, "f77 ssptrf failed")

    ! Test f77 interface
    call sspcon('U', N, AP_f, IPIV, anorm, rcond_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 sspcon failed")
    call assert(any(IPIV /= [(i, i=1,N)]), "reference did not pivot")
    call assert(rcond_rf >= 0.0_wp .and. rcond_rf <= 1.0_wp, "unexpected rcond from f77 sspcon")

    ! Test mfi interface
    call mfi_sspcon(AP_f, IPIV, anorm, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_sspcon")

    ! Generic entry point
    call mfi_spcon(AP_f, IPIV, anorm, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_spcon")

    ! n=0 and invalid uplo
    block
        real(REAL32) :: AP0(0)
        integer :: IP0(0), info0
        IP0 = 0
        call mfi_sspcon(AP0, IP0, 0.0_wp, rcond_mfi, info=info0)
        call assert(info0 == 0 .and. abs(rcond_mfi - 1.0_wp) < epsilon(1.0_wp), &
            "n=0 should succeed for mfi_sspcon")
        call mfi_sspcon(AP_f, IPIV, anorm, rcond_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_sspcon")
        call mfi_sspcon(AP_f, IPIV(1:1), anorm, rcond_mfi, info=info0)
        call assert(info0 == -1001, "short ipiv not rejected by mfi_sspcon")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dspcon_gpu
    use f77_lapack, only: dspcon, dsptrf
    use mfi_blas
    use mfi_lapack, only: mfi_spcon, mfi_dspcon

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3, NP = N*(N+1)/2
    real(REAL64) :: F(N,N), AP(NP), AP_f(NP)
    real(REAL64) :: work(2*N)
    integer :: iwork(N)
    integer :: IPIV(N), info, info_rf, info_mfi, i
    real(REAL64) :: anorm, rcond_rf, rcond_mfi

    call mfi_force_gpu()

    ! Hermitian (symmetric for real types) indefinite matrix
    ! Real symmetric, hence also Hermitian - valid for both ?spcon and ?hpcon
    F = 0.0_wp
    F(1,2) = 1.0_wp; F(2,1) = 1.0_wp
    F(1,3) = 2.0_wp; F(3,1) = 2.0_wp
    F(2,3) = 1.0_wp; F(3,2) = 1.0_wp
    F(3,3) = 1.0_wp
    anorm = maxval(sum(abs(F), dim=1))

    ! Packed upper triangle
    AP = 0.0_wp
    AP(1) = F(1,1); AP(2) = F(1,2); AP(3) = F(2,2)
    AP(4) = F(1,3); AP(5) = F(2,3); AP(6) = F(3,3)

    ! Factorize
    AP_f = AP
    call dsptrf('U', N, AP_f, IPIV, info)
    call assert(info == 0, "f77 dsptrf failed")

    ! Test f77 interface
    call dspcon('U', N, AP_f, IPIV, anorm, rcond_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 dspcon failed")
    call assert(any(IPIV /= [(i, i=1,N)]), "reference did not pivot")
    call assert(rcond_rf >= 0.0_wp .and. rcond_rf <= 1.0_wp, "unexpected rcond from f77 dspcon")

    ! Test mfi interface
    call mfi_dspcon(AP_f, IPIV, anorm, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_dspcon")

    ! Generic entry point
    call mfi_spcon(AP_f, IPIV, anorm, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_spcon")

    ! n=0 and invalid uplo
    block
        real(REAL64) :: AP0(0)
        integer :: IP0(0), info0
        IP0 = 0
        call mfi_dspcon(AP0, IP0, 0.0_wp, rcond_mfi, info=info0)
        call assert(info0 == 0 .and. abs(rcond_mfi - 1.0_wp) < epsilon(1.0_wp), &
            "n=0 should succeed for mfi_dspcon")
        call mfi_dspcon(AP_f, IPIV, anorm, rcond_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_dspcon")
        call mfi_dspcon(AP_f, IPIV(1:1), anorm, rcond_mfi, info=info0)
        call assert(info0 == -1001, "short ipiv not rejected by mfi_dspcon")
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


