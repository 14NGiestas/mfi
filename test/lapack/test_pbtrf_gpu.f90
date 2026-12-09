  program test_pbtrf_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: spbtrf, dpbtrf, cpbtrf, zpbtrf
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
 call test_spbtrf_gpu 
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
        "testing [31ms[0m mfi_pbtrf ([32mGPU[0m) against [31mspbtrf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dpbtrf_gpu 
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
        "testing [32md[0m mfi_pbtrf ([32mGPU[0m) against [32mdpbtrf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cpbtrf_gpu 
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
        "testing [34mc[0m mfi_pbtrf ([32mGPU[0m) against [34mcpbtrf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zpbtrf_gpu 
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
        "testing [33mz[0m mfi_pbtrf ([32mGPU[0m) against [33mzpbtrf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_spbtrf_gpu
    use f77_lapack, only: spbtrf, f77_pbtrf
    use mfi_blas
    use mfi_lapack, only: mfi_pbtrf, mfi_spbtrf

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, KD = 1
    real(REAL32) :: AB(KD+1,N), AB_rf(KD+1,N), AB_mfi(KD+1,N)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Positive definite band matrix: diagonal 4, off-diagonal -cmplx(1, 0.5) (UPLO='U')
    AB = 0.0_wp
    AB(KD+1,:) = 4.0_wp
    AB(KD,2:N) = -cmplx(1.0_wp, 0.5_wp, wp)

    ! Test f77 interface
    AB_rf = AB
    call spbtrf('U', N, KD, AB_rf, KD+1, info_rf)
    call assert(info_rf == 0, "f77 spbtrf failed")

    ! Test mfi interface
    AB_mfi = AB
    call mfi_spbtrf(AB_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(AB_mfi - AB_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_spbtrf")

    ! Test the generic entry point with the lower triangle
    AB_mfi = 0.0_wp
    AB_mfi(1,:) = 4.0_wp
    AB_mfi(2,1:N-1) = cmplx(-1.0_wp, 0.5_wp, wp)
    AB_rf = AB_mfi
    call spbtrf('L', N, KD, AB_rf, KD+1, info_rf)
    call assert(info_rf == 0, "f77 spbtrf failed (uplo='L')")
    call mfi_pbtrf(AB_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(AB_mfi - AB_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_pbtrf (uplo='L')")

    ! Not positive definite reports info > 0 (same as the reference)
    AB_mfi = 0.0_wp
    AB_mfi(KD+1,:) = -1.0_wp
    AB_rf = AB_mfi
    call spbtrf('U', N, KD, AB_rf, KD+1, info_rf)
    call mfi_spbtrf(AB_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. info_mfi > 0, &
        "non-positive-definite band not reported by mfi_spbtrf")

    ! Wider band (KD=2)
    block
        real(REAL32) :: AB2(3,N), AB2_rf(3,N)
        integer :: info2
        AB2 = 0.0_wp
        AB2(3,:) = 6.0_wp
        AB2(2,2:N) = -cmplx(1.0_wp, 0.5_wp, wp)
        AB2(1,3:N) = cmplx(0.5_wp, -0.5_wp, wp)
        AB2_rf = AB2
        call spbtrf('U', N, 2, AB2_rf, 3, info_rf)
        call assert(info_rf == 0, "f77 spbtrf failed (kd=2)")
        call mfi_spbtrf(AB2, info=info2)
        call assert(info2 == info_rf .and. all(abs(AB2 - AB2_rf) < sqrt(epsilon(1.0_wp))), &
            "kd=2 results differ for mfi_spbtrf")
    end block

    ! n=0 succeeds; empty band with n>0 is rejected
    block
        real(REAL32) :: AB0(1,0), AB_bad(0,2)
        integer :: info0
        call mfi_spbtrf(AB0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_spbtrf")
        call mfi_spbtrf(AB_bad, info=info0)
        call assert(info0 == -1001, "empty band with n>0 not rejected by mfi_spbtrf")
        call mfi_spbtrf(AB0, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_spbtrf")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dpbtrf_gpu
    use f77_lapack, only: dpbtrf, f77_pbtrf
    use mfi_blas
    use mfi_lapack, only: mfi_pbtrf, mfi_dpbtrf

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, KD = 1
    real(REAL64) :: AB(KD+1,N), AB_rf(KD+1,N), AB_mfi(KD+1,N)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Positive definite band matrix: diagonal 4, off-diagonal -cmplx(1, 0.5) (UPLO='U')
    AB = 0.0_wp
    AB(KD+1,:) = 4.0_wp
    AB(KD,2:N) = -cmplx(1.0_wp, 0.5_wp, wp)

    ! Test f77 interface
    AB_rf = AB
    call dpbtrf('U', N, KD, AB_rf, KD+1, info_rf)
    call assert(info_rf == 0, "f77 dpbtrf failed")

    ! Test mfi interface
    AB_mfi = AB
    call mfi_dpbtrf(AB_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(AB_mfi - AB_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dpbtrf")

    ! Test the generic entry point with the lower triangle
    AB_mfi = 0.0_wp
    AB_mfi(1,:) = 4.0_wp
    AB_mfi(2,1:N-1) = cmplx(-1.0_wp, 0.5_wp, wp)
    AB_rf = AB_mfi
    call dpbtrf('L', N, KD, AB_rf, KD+1, info_rf)
    call assert(info_rf == 0, "f77 dpbtrf failed (uplo='L')")
    call mfi_pbtrf(AB_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(AB_mfi - AB_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_pbtrf (uplo='L')")

    ! Not positive definite reports info > 0 (same as the reference)
    AB_mfi = 0.0_wp
    AB_mfi(KD+1,:) = -1.0_wp
    AB_rf = AB_mfi
    call dpbtrf('U', N, KD, AB_rf, KD+1, info_rf)
    call mfi_dpbtrf(AB_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. info_mfi > 0, &
        "non-positive-definite band not reported by mfi_dpbtrf")

    ! Wider band (KD=2)
    block
        real(REAL64) :: AB2(3,N), AB2_rf(3,N)
        integer :: info2
        AB2 = 0.0_wp
        AB2(3,:) = 6.0_wp
        AB2(2,2:N) = -cmplx(1.0_wp, 0.5_wp, wp)
        AB2(1,3:N) = cmplx(0.5_wp, -0.5_wp, wp)
        AB2_rf = AB2
        call dpbtrf('U', N, 2, AB2_rf, 3, info_rf)
        call assert(info_rf == 0, "f77 dpbtrf failed (kd=2)")
        call mfi_dpbtrf(AB2, info=info2)
        call assert(info2 == info_rf .and. all(abs(AB2 - AB2_rf) < sqrt(epsilon(1.0_wp))), &
            "kd=2 results differ for mfi_dpbtrf")
    end block

    ! n=0 succeeds; empty band with n>0 is rejected
    block
        real(REAL64) :: AB0(1,0), AB_bad(0,2)
        integer :: info0
        call mfi_dpbtrf(AB0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_dpbtrf")
        call mfi_dpbtrf(AB_bad, info=info0)
        call assert(info0 == -1001, "empty band with n>0 not rejected by mfi_dpbtrf")
        call mfi_dpbtrf(AB0, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_dpbtrf")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_cpbtrf_gpu
    use f77_lapack, only: cpbtrf, f77_pbtrf
    use mfi_blas
    use mfi_lapack, only: mfi_pbtrf, mfi_cpbtrf

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, KD = 1
    complex(REAL32) :: AB(KD+1,N), AB_rf(KD+1,N), AB_mfi(KD+1,N)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Positive definite band matrix: diagonal 4, off-diagonal -cmplx(1, 0.5) (UPLO='U')
    AB = 0.0_wp
    AB(KD+1,:) = 4.0_wp
    AB(KD,2:N) = -cmplx(1.0_wp, 0.5_wp, wp)

    ! Test f77 interface
    AB_rf = AB
    call cpbtrf('U', N, KD, AB_rf, KD+1, info_rf)
    call assert(info_rf == 0, "f77 cpbtrf failed")

    ! Test mfi interface
    AB_mfi = AB
    call mfi_cpbtrf(AB_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(AB_mfi - AB_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_cpbtrf")

    ! Test the generic entry point with the lower triangle
    AB_mfi = 0.0_wp
    AB_mfi(1,:) = 4.0_wp
    AB_mfi(2,1:N-1) = cmplx(-1.0_wp, 0.5_wp, wp)
    AB_rf = AB_mfi
    call cpbtrf('L', N, KD, AB_rf, KD+1, info_rf)
    call assert(info_rf == 0, "f77 cpbtrf failed (uplo='L')")
    call mfi_pbtrf(AB_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(AB_mfi - AB_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_pbtrf (uplo='L')")

    ! Not positive definite reports info > 0 (same as the reference)
    AB_mfi = 0.0_wp
    AB_mfi(KD+1,:) = -1.0_wp
    AB_rf = AB_mfi
    call cpbtrf('U', N, KD, AB_rf, KD+1, info_rf)
    call mfi_cpbtrf(AB_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. info_mfi > 0, &
        "non-positive-definite band not reported by mfi_cpbtrf")

    ! Wider band (KD=2)
    block
        complex(REAL32) :: AB2(3,N), AB2_rf(3,N)
        integer :: info2
        AB2 = 0.0_wp
        AB2(3,:) = 6.0_wp
        AB2(2,2:N) = -cmplx(1.0_wp, 0.5_wp, wp)
        AB2(1,3:N) = cmplx(0.5_wp, -0.5_wp, wp)
        AB2_rf = AB2
        call cpbtrf('U', N, 2, AB2_rf, 3, info_rf)
        call assert(info_rf == 0, "f77 cpbtrf failed (kd=2)")
        call mfi_cpbtrf(AB2, info=info2)
        call assert(info2 == info_rf .and. all(abs(AB2 - AB2_rf) < sqrt(epsilon(1.0_wp))), &
            "kd=2 results differ for mfi_cpbtrf")
    end block

    ! n=0 succeeds; empty band with n>0 is rejected
    block
        complex(REAL32) :: AB0(1,0), AB_bad(0,2)
        integer :: info0
        call mfi_cpbtrf(AB0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_cpbtrf")
        call mfi_cpbtrf(AB_bad, info=info0)
        call assert(info0 == -1001, "empty band with n>0 not rejected by mfi_cpbtrf")
        call mfi_cpbtrf(AB0, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_cpbtrf")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zpbtrf_gpu
    use f77_lapack, only: zpbtrf, f77_pbtrf
    use mfi_blas
    use mfi_lapack, only: mfi_pbtrf, mfi_zpbtrf

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, KD = 1
    complex(REAL64) :: AB(KD+1,N), AB_rf(KD+1,N), AB_mfi(KD+1,N)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Positive definite band matrix: diagonal 4, off-diagonal -cmplx(1, 0.5) (UPLO='U')
    AB = 0.0_wp
    AB(KD+1,:) = 4.0_wp
    AB(KD,2:N) = -cmplx(1.0_wp, 0.5_wp, wp)

    ! Test f77 interface
    AB_rf = AB
    call zpbtrf('U', N, KD, AB_rf, KD+1, info_rf)
    call assert(info_rf == 0, "f77 zpbtrf failed")

    ! Test mfi interface
    AB_mfi = AB
    call mfi_zpbtrf(AB_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(AB_mfi - AB_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_zpbtrf")

    ! Test the generic entry point with the lower triangle
    AB_mfi = 0.0_wp
    AB_mfi(1,:) = 4.0_wp
    AB_mfi(2,1:N-1) = cmplx(-1.0_wp, 0.5_wp, wp)
    AB_rf = AB_mfi
    call zpbtrf('L', N, KD, AB_rf, KD+1, info_rf)
    call assert(info_rf == 0, "f77 zpbtrf failed (uplo='L')")
    call mfi_pbtrf(AB_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(AB_mfi - AB_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_pbtrf (uplo='L')")

    ! Not positive definite reports info > 0 (same as the reference)
    AB_mfi = 0.0_wp
    AB_mfi(KD+1,:) = -1.0_wp
    AB_rf = AB_mfi
    call zpbtrf('U', N, KD, AB_rf, KD+1, info_rf)
    call mfi_zpbtrf(AB_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. info_mfi > 0, &
        "non-positive-definite band not reported by mfi_zpbtrf")

    ! Wider band (KD=2)
    block
        complex(REAL64) :: AB2(3,N), AB2_rf(3,N)
        integer :: info2
        AB2 = 0.0_wp
        AB2(3,:) = 6.0_wp
        AB2(2,2:N) = -cmplx(1.0_wp, 0.5_wp, wp)
        AB2(1,3:N) = cmplx(0.5_wp, -0.5_wp, wp)
        AB2_rf = AB2
        call zpbtrf('U', N, 2, AB2_rf, 3, info_rf)
        call assert(info_rf == 0, "f77 zpbtrf failed (kd=2)")
        call mfi_zpbtrf(AB2, info=info2)
        call assert(info2 == info_rf .and. all(abs(AB2 - AB2_rf) < sqrt(epsilon(1.0_wp))), &
            "kd=2 results differ for mfi_zpbtrf")
    end block

    ! n=0 succeeds; empty band with n>0 is rejected
    block
        complex(REAL64) :: AB0(1,0), AB_bad(0,2)
        integer :: info0
        call mfi_zpbtrf(AB0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_zpbtrf")
        call mfi_zpbtrf(AB_bad, info=info0)
        call assert(info0 == -1001, "empty band with n>0 not rejected by mfi_zpbtrf")
        call mfi_zpbtrf(AB0, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_zpbtrf")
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


