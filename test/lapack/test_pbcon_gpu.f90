  program test_pbcon_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: spbcon, dpbcon, cpbcon, zpbcon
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
 call test_spbcon_gpu 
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
        "testing [31ms[0m mfi_pbcon ([32mGPU[0m) against [31mspbcon[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dpbcon_gpu 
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
        "testing [32md[0m mfi_pbcon ([32mGPU[0m) against [32mdpbcon[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cpbcon_gpu 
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
        "testing [34mc[0m mfi_pbcon ([32mGPU[0m) against [34mcpbcon[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zpbcon_gpu 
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
        "testing [33mz[0m mfi_pbcon ([32mGPU[0m) against [33mzpbcon[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_spbcon_gpu
    use f77_lapack, only: spbcon, spbtrf
    use mfi_blas
    use mfi_lapack, only: mfi_pbcon, mfi_spbcon

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, KD = 1
    real(REAL32) :: A(N,N), AB(KD+1,N), AB_f(KD+1,N)
    real(REAL32) :: work(3*N)
    integer :: iwork(N)
    real(REAL32) :: anorm, rcond_rf, rcond_mfi
    integer :: info, info_rf, info_mfi, i

    call mfi_force_gpu()

    ! Symmetric/Hermitian positive definite tridiagonal matrix
    A = 0.0_wp
    do i = 1, N
        A(i,i) = 4.0_wp
        if (i < N) A(i,i+1) = -1.0_wp
        if (i < N) A(i+1,i) = -1.0_wp
    end do
    anorm = maxval(sum(abs(A), dim=1))

    ! Band storage of the upper triangle
    AB = 0.0_wp
    do i = 1, N
        AB(KD+1,i) = A(i,i)
        if (i < N) AB(KD,i+1) = A(i,i+1)
    end do

    ! Factorize the band storage
    AB_f = AB
    call spbtrf('U', N, KD, AB_f, KD+1, info)
    call assert(info == 0, "f77 spbtrf failed (band)")

    ! Test f77 interface
    call spbcon('U', N, KD, AB_f, KD+1, anorm, rcond_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 spbcon failed")
    call assert(rcond_rf > 0.0_wp .and. rcond_rf <= 1.0_wp, "unexpected rcond from f77 spbcon")

    ! Test mfi interface
    call mfi_spbcon(AB_f, anorm, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_spbcon")

    ! Generic entry point, lower triangle
    block
        real(REAL32) :: AB_L(KD+1,N)
        AB_L = 0.0_wp
        AB_L(1,:) = 4.0_wp
        AB_L(2,1:N-1) = -1.0_wp
        call spbtrf('L', N, KD, AB_L, KD+1, info)
        call assert(info == 0, "f77 spbtrf failed (uplo='L')")
        call spbcon('L', N, KD, AB_L, KD+1, anorm, rcond_rf, work, iwork, info_rf)
        call assert(info_rf == 0, "f77 spbcon failed (uplo='L')")
        call mfi_pbcon(AB_L, anorm, rcond_mfi, uplo='L', info=info_mfi)
        call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                    "uplo='L' results differ for mfi_pbcon")
    end block

    ! n=0
    block
        real(REAL32) :: AB0(0,0)
        integer :: info0
        call mfi_spbcon(AB0, 0.0_wp, rcond_mfi, info=info0)
        call assert(info0 == 0 .and. abs(rcond_mfi - 1.0_wp) < epsilon(1.0_wp), "n=0 should succeed for mfi_spbcon")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dpbcon_gpu
    use f77_lapack, only: dpbcon, dpbtrf
    use mfi_blas
    use mfi_lapack, only: mfi_pbcon, mfi_dpbcon

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, KD = 1
    real(REAL64) :: A(N,N), AB(KD+1,N), AB_f(KD+1,N)
    real(REAL64) :: work(3*N)
    integer :: iwork(N)
    real(REAL64) :: anorm, rcond_rf, rcond_mfi
    integer :: info, info_rf, info_mfi, i

    call mfi_force_gpu()

    ! Symmetric/Hermitian positive definite tridiagonal matrix
    A = 0.0_wp
    do i = 1, N
        A(i,i) = 4.0_wp
        if (i < N) A(i,i+1) = -1.0_wp
        if (i < N) A(i+1,i) = -1.0_wp
    end do
    anorm = maxval(sum(abs(A), dim=1))

    ! Band storage of the upper triangle
    AB = 0.0_wp
    do i = 1, N
        AB(KD+1,i) = A(i,i)
        if (i < N) AB(KD,i+1) = A(i,i+1)
    end do

    ! Factorize the band storage
    AB_f = AB
    call dpbtrf('U', N, KD, AB_f, KD+1, info)
    call assert(info == 0, "f77 dpbtrf failed (band)")

    ! Test f77 interface
    call dpbcon('U', N, KD, AB_f, KD+1, anorm, rcond_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 dpbcon failed")
    call assert(rcond_rf > 0.0_wp .and. rcond_rf <= 1.0_wp, "unexpected rcond from f77 dpbcon")

    ! Test mfi interface
    call mfi_dpbcon(AB_f, anorm, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_dpbcon")

    ! Generic entry point, lower triangle
    block
        real(REAL64) :: AB_L(KD+1,N)
        AB_L = 0.0_wp
        AB_L(1,:) = 4.0_wp
        AB_L(2,1:N-1) = -1.0_wp
        call dpbtrf('L', N, KD, AB_L, KD+1, info)
        call assert(info == 0, "f77 dpbtrf failed (uplo='L')")
        call dpbcon('L', N, KD, AB_L, KD+1, anorm, rcond_rf, work, iwork, info_rf)
        call assert(info_rf == 0, "f77 dpbcon failed (uplo='L')")
        call mfi_pbcon(AB_L, anorm, rcond_mfi, uplo='L', info=info_mfi)
        call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                    "uplo='L' results differ for mfi_pbcon")
    end block

    ! n=0
    block
        real(REAL64) :: AB0(0,0)
        integer :: info0
        call mfi_dpbcon(AB0, 0.0_wp, rcond_mfi, info=info0)
        call assert(info0 == 0 .and. abs(rcond_mfi - 1.0_wp) < epsilon(1.0_wp), "n=0 should succeed for mfi_dpbcon")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_cpbcon_gpu
    use f77_lapack, only: cpbcon, cpbtrf
    use mfi_blas
    use mfi_lapack, only: mfi_pbcon, mfi_cpbcon

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, KD = 1
    complex(REAL32) :: A(N,N), AB(KD+1,N), AB_f(KD+1,N)
    complex(REAL32) :: work(2*N)
    real(REAL32) :: rwork(N)
    real(REAL32) :: anorm, rcond_rf, rcond_mfi
    integer :: info, info_rf, info_mfi, i

    call mfi_force_gpu()

    ! Symmetric/Hermitian positive definite tridiagonal matrix
    A = 0.0_wp
    do i = 1, N
        A(i,i) = 4.0_wp
        if (i < N) A(i,i+1) = -cmplx(1.0_wp, 0.5_wp, wp)
        if (i < N) A(i+1,i) = -cmplx(1.0_wp, -0.5_wp, wp)
    end do
    anorm = maxval(sum(abs(A), dim=1))

    ! Band storage of the upper triangle
    AB = 0.0_wp
    do i = 1, N
        AB(KD+1,i) = A(i,i)
        if (i < N) AB(KD,i+1) = A(i,i+1)
    end do

    ! Factorize the band storage
    AB_f = AB
    call cpbtrf('U', N, KD, AB_f, KD+1, info)
    call assert(info == 0, "f77 cpbtrf failed (band)")

    ! Test f77 interface
    call cpbcon('U', N, KD, AB_f, KD+1, anorm, rcond_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 cpbcon failed")
    call assert(rcond_rf > 0.0_wp .and. rcond_rf <= 1.0_wp, "unexpected rcond from f77 cpbcon")

    ! Test mfi interface
    call mfi_cpbcon(AB_f, anorm, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_cpbcon")

    ! Generic entry point, lower triangle
    block
        complex(REAL32) :: AB_L(KD+1,N)
        AB_L = 0.0_wp
        AB_L(1,:) = 4.0_wp
        AB_L(2,1:N-1) = -cmplx(1.0_wp, -0.5_wp, wp)
        call cpbtrf('L', N, KD, AB_L, KD+1, info)
        call assert(info == 0, "f77 cpbtrf failed (uplo='L')")
        call cpbcon('L', N, KD, AB_L, KD+1, anorm, rcond_rf, work, rwork, info_rf)
        call assert(rcond_rf > 0.0_wp .and. rcond_rf <= 1.0_wp, "unexpected rcond from f77 cpbcon (uplo='L')")
        call assert(info_rf == 0, "f77 cpbcon failed (uplo='L')")
        call mfi_pbcon(AB_L, anorm, rcond_mfi, uplo='L', info=info_mfi)
        call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                    "uplo='L' results differ for mfi_pbcon")
    end block

    ! n=0
    block
        complex(REAL32) :: AB0(0,0)
        integer :: info0
        call mfi_cpbcon(AB0, 0.0_wp, rcond_mfi, info=info0)
        call assert(info0 == 0 .and. abs(rcond_mfi - 1.0_wp) < epsilon(1.0_wp), "n=0 should succeed for mfi_cpbcon")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zpbcon_gpu
    use f77_lapack, only: zpbcon, zpbtrf
    use mfi_blas
    use mfi_lapack, only: mfi_pbcon, mfi_zpbcon

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, KD = 1
    complex(REAL64) :: A(N,N), AB(KD+1,N), AB_f(KD+1,N)
    complex(REAL64) :: work(2*N)
    real(REAL64) :: rwork(N)
    real(REAL64) :: anorm, rcond_rf, rcond_mfi
    integer :: info, info_rf, info_mfi, i

    call mfi_force_gpu()

    ! Symmetric/Hermitian positive definite tridiagonal matrix
    A = 0.0_wp
    do i = 1, N
        A(i,i) = 4.0_wp
        if (i < N) A(i,i+1) = -cmplx(1.0_wp, 0.5_wp, wp)
        if (i < N) A(i+1,i) = -cmplx(1.0_wp, -0.5_wp, wp)
    end do
    anorm = maxval(sum(abs(A), dim=1))

    ! Band storage of the upper triangle
    AB = 0.0_wp
    do i = 1, N
        AB(KD+1,i) = A(i,i)
        if (i < N) AB(KD,i+1) = A(i,i+1)
    end do

    ! Factorize the band storage
    AB_f = AB
    call zpbtrf('U', N, KD, AB_f, KD+1, info)
    call assert(info == 0, "f77 zpbtrf failed (band)")

    ! Test f77 interface
    call zpbcon('U', N, KD, AB_f, KD+1, anorm, rcond_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 zpbcon failed")
    call assert(rcond_rf > 0.0_wp .and. rcond_rf <= 1.0_wp, "unexpected rcond from f77 zpbcon")

    ! Test mfi interface
    call mfi_zpbcon(AB_f, anorm, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_zpbcon")

    ! Generic entry point, lower triangle
    block
        complex(REAL64) :: AB_L(KD+1,N)
        AB_L = 0.0_wp
        AB_L(1,:) = 4.0_wp
        AB_L(2,1:N-1) = -cmplx(1.0_wp, -0.5_wp, wp)
        call zpbtrf('L', N, KD, AB_L, KD+1, info)
        call assert(info == 0, "f77 zpbtrf failed (uplo='L')")
        call zpbcon('L', N, KD, AB_L, KD+1, anorm, rcond_rf, work, rwork, info_rf)
        call assert(rcond_rf > 0.0_wp .and. rcond_rf <= 1.0_wp, "unexpected rcond from f77 zpbcon (uplo='L')")
        call assert(info_rf == 0, "f77 zpbcon failed (uplo='L')")
        call mfi_pbcon(AB_L, anorm, rcond_mfi, uplo='L', info=info_mfi)
        call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                    "uplo='L' results differ for mfi_pbcon")
    end block

    ! n=0
    block
        complex(REAL64) :: AB0(0,0)
        integer :: info0
        call mfi_zpbcon(AB0, 0.0_wp, rcond_mfi, info=info0)
        call assert(info0 == 0 .and. abs(rcond_mfi - 1.0_wp) < epsilon(1.0_wp), "n=0 should succeed for mfi_zpbcon")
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


