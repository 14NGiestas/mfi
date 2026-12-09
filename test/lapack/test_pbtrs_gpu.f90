  program test_pbtrs_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: spbtrs, dpbtrs, cpbtrs, zpbtrs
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
 call test_spbtrs_gpu 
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
        "testing [31ms[0m mfi_pbtrs ([32mGPU[0m) against [31mspbtrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dpbtrs_gpu 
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
        "testing [32md[0m mfi_pbtrs ([32mGPU[0m) against [32mdpbtrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cpbtrs_gpu 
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
        "testing [34mc[0m mfi_pbtrs ([32mGPU[0m) against [34mcpbtrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zpbtrs_gpu 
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
        "testing [33mz[0m mfi_pbtrs ([32mGPU[0m) against [33mzpbtrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_spbtrs_gpu
    use f77_lapack, only: spbtrs, f77_pbtrs, spbtrf
    use mfi_blas
    use mfi_lapack, only: mfi_pbtrs, mfi_spbtrs, mfi_pbtrf

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, KD = 1, NRHS = 2
    real(REAL32) :: AB(KD+1,N), AB_rf(KD+1,N), AB_mfi(KD+1,N)
    real(REAL32) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! Positive definite band matrix: diagonal 4, off-diagonal -cmplx(1,0.5)
    AB = 0.0_wp
    AB(KD+1,:) = 4.0_wp
    AB(KD,2:N) = -cmplx(1.0_wp, 0.5_wp, wp)
    B = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                 cmplx(3.0_wp, 0.5_wp, wp), cmplx(4.0_wp, 0.0_wp, wp), &
                 cmplx(-1.0_wp, 0.0_wp, wp), cmplx(0.5_wp, 1.0_wp, wp), &
                 cmplx(2.0_wp, -0.5_wp, wp), cmplx(1.0_wp, 0.0_wp, wp)], [N,NRHS])

    ! Reference: f77 factorization + f77 solve
    AB_rf = AB
    call spbtrf('U', N, KD, AB_rf, KD+1, info)
    call assert(info == 0, "f77 spbtrf failed")
    B_rf = B
    call spbtrs('U', N, KD, NRHS, AB_rf, KD+1, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 spbtrs failed")

    ! MFI: factor with the wrapper, then solve
    AB_mfi = AB
    call mfi_pbtrf(AB_mfi, info=info_mfi)
    call assert(info_mfi == 0, "mfi_pbtrf failed")
    B_mfi = B
    call mfi_spbtrs(AB_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_spbtrs")

    ! Generic entry point
    B_mfi = B
    call mfi_pbtrs(AB_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_pbtrs")

    ! Lower triangle
    block
        real(REAL32) :: AB_L(KD+1,N), AB_L_rf(KD+1,N), B_L(N,NRHS), B_L_rf(N,NRHS)
        AB_L = 0.0_wp
        AB_L(1,:) = 4.0_wp
        AB_L(2,1:N-1) = cmplx(-1.0_wp, 0.5_wp, wp)
        AB_L_rf = AB_L
        call spbtrf('L', N, KD, AB_L_rf, KD+1, info)
        call assert(info == 0, "f77 spbtrf failed (uplo='L')")
        B_L_rf = B
        call spbtrs('L', N, KD, NRHS, AB_L_rf, KD+1, B_L_rf, N, info_rf)
        call assert(info_rf == 0, "f77 spbtrs failed (uplo='L')")
        call mfi_pbtrf(AB_L, uplo='L', info=info)
        call assert(info == 0, "mfi_pbtrf failed (uplo='L')")
        B_L = B
        call mfi_spbtrs(AB_L, B_L, uplo='L', info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(B_L - B_L_rf) < sqrt(epsilon(1.0_wp))), &
            "uplo='L' results differ for mfi_spbtrs")
    end block

    ! Empty problems
    block
        real(REAL32) :: AB0(0,0), AB_bad(0,2), B0(1,0)
        real(REAL32) :: B_N0(N,0)
        integer :: info0
        call mfi_spbtrs(AB0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_spbtrs")
        call mfi_spbtrs(AB_mfi, B_N0, info=info0)
        call assert(info0 == 0, "nrhs=0 should succeed for mfi_spbtrs")
        call mfi_spbtrs(AB_bad, B_mfi, info=info0)
        call assert(info0 == -1001, "empty band with n>0 not rejected by mfi_spbtrs")
    end block

    ! Short B and invalid uplo must be rejected
    block
        real(REAL32) :: B_bad(1,NRHS)
        B_bad = 0.0_wp
        call mfi_spbtrs(AB_mfi, B_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short b not rejected by mfi_spbtrs")
        call mfi_spbtrs(AB_mfi, B_mfi, uplo='X', info=info_mfi)
        call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_spbtrs")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dpbtrs_gpu
    use f77_lapack, only: dpbtrs, f77_pbtrs, dpbtrf
    use mfi_blas
    use mfi_lapack, only: mfi_pbtrs, mfi_dpbtrs, mfi_pbtrf

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, KD = 1, NRHS = 2
    real(REAL64) :: AB(KD+1,N), AB_rf(KD+1,N), AB_mfi(KD+1,N)
    real(REAL64) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! Positive definite band matrix: diagonal 4, off-diagonal -cmplx(1,0.5)
    AB = 0.0_wp
    AB(KD+1,:) = 4.0_wp
    AB(KD,2:N) = -cmplx(1.0_wp, 0.5_wp, wp)
    B = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                 cmplx(3.0_wp, 0.5_wp, wp), cmplx(4.0_wp, 0.0_wp, wp), &
                 cmplx(-1.0_wp, 0.0_wp, wp), cmplx(0.5_wp, 1.0_wp, wp), &
                 cmplx(2.0_wp, -0.5_wp, wp), cmplx(1.0_wp, 0.0_wp, wp)], [N,NRHS])

    ! Reference: f77 factorization + f77 solve
    AB_rf = AB
    call dpbtrf('U', N, KD, AB_rf, KD+1, info)
    call assert(info == 0, "f77 dpbtrf failed")
    B_rf = B
    call dpbtrs('U', N, KD, NRHS, AB_rf, KD+1, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 dpbtrs failed")

    ! MFI: factor with the wrapper, then solve
    AB_mfi = AB
    call mfi_pbtrf(AB_mfi, info=info_mfi)
    call assert(info_mfi == 0, "mfi_pbtrf failed")
    B_mfi = B
    call mfi_dpbtrs(AB_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dpbtrs")

    ! Generic entry point
    B_mfi = B
    call mfi_pbtrs(AB_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_pbtrs")

    ! Lower triangle
    block
        real(REAL64) :: AB_L(KD+1,N), AB_L_rf(KD+1,N), B_L(N,NRHS), B_L_rf(N,NRHS)
        AB_L = 0.0_wp
        AB_L(1,:) = 4.0_wp
        AB_L(2,1:N-1) = cmplx(-1.0_wp, 0.5_wp, wp)
        AB_L_rf = AB_L
        call dpbtrf('L', N, KD, AB_L_rf, KD+1, info)
        call assert(info == 0, "f77 dpbtrf failed (uplo='L')")
        B_L_rf = B
        call dpbtrs('L', N, KD, NRHS, AB_L_rf, KD+1, B_L_rf, N, info_rf)
        call assert(info_rf == 0, "f77 dpbtrs failed (uplo='L')")
        call mfi_pbtrf(AB_L, uplo='L', info=info)
        call assert(info == 0, "mfi_pbtrf failed (uplo='L')")
        B_L = B
        call mfi_dpbtrs(AB_L, B_L, uplo='L', info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(B_L - B_L_rf) < sqrt(epsilon(1.0_wp))), &
            "uplo='L' results differ for mfi_dpbtrs")
    end block

    ! Empty problems
    block
        real(REAL64) :: AB0(0,0), AB_bad(0,2), B0(1,0)
        real(REAL64) :: B_N0(N,0)
        integer :: info0
        call mfi_dpbtrs(AB0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_dpbtrs")
        call mfi_dpbtrs(AB_mfi, B_N0, info=info0)
        call assert(info0 == 0, "nrhs=0 should succeed for mfi_dpbtrs")
        call mfi_dpbtrs(AB_bad, B_mfi, info=info0)
        call assert(info0 == -1001, "empty band with n>0 not rejected by mfi_dpbtrs")
    end block

    ! Short B and invalid uplo must be rejected
    block
        real(REAL64) :: B_bad(1,NRHS)
        B_bad = 0.0_wp
        call mfi_dpbtrs(AB_mfi, B_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short b not rejected by mfi_dpbtrs")
        call mfi_dpbtrs(AB_mfi, B_mfi, uplo='X', info=info_mfi)
        call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_dpbtrs")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_cpbtrs_gpu
    use f77_lapack, only: cpbtrs, f77_pbtrs, cpbtrf
    use mfi_blas
    use mfi_lapack, only: mfi_pbtrs, mfi_cpbtrs, mfi_pbtrf

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, KD = 1, NRHS = 2
    complex(REAL32) :: AB(KD+1,N), AB_rf(KD+1,N), AB_mfi(KD+1,N)
    complex(REAL32) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! Positive definite band matrix: diagonal 4, off-diagonal -cmplx(1,0.5)
    AB = 0.0_wp
    AB(KD+1,:) = 4.0_wp
    AB(KD,2:N) = -cmplx(1.0_wp, 0.5_wp, wp)
    B = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                 cmplx(3.0_wp, 0.5_wp, wp), cmplx(4.0_wp, 0.0_wp, wp), &
                 cmplx(-1.0_wp, 0.0_wp, wp), cmplx(0.5_wp, 1.0_wp, wp), &
                 cmplx(2.0_wp, -0.5_wp, wp), cmplx(1.0_wp, 0.0_wp, wp)], [N,NRHS])

    ! Reference: f77 factorization + f77 solve
    AB_rf = AB
    call cpbtrf('U', N, KD, AB_rf, KD+1, info)
    call assert(info == 0, "f77 cpbtrf failed")
    B_rf = B
    call cpbtrs('U', N, KD, NRHS, AB_rf, KD+1, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 cpbtrs failed")

    ! MFI: factor with the wrapper, then solve
    AB_mfi = AB
    call mfi_pbtrf(AB_mfi, info=info_mfi)
    call assert(info_mfi == 0, "mfi_pbtrf failed")
    B_mfi = B
    call mfi_cpbtrs(AB_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_cpbtrs")

    ! Generic entry point
    B_mfi = B
    call mfi_pbtrs(AB_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_pbtrs")

    ! Lower triangle
    block
        complex(REAL32) :: AB_L(KD+1,N), AB_L_rf(KD+1,N), B_L(N,NRHS), B_L_rf(N,NRHS)
        AB_L = 0.0_wp
        AB_L(1,:) = 4.0_wp
        AB_L(2,1:N-1) = cmplx(-1.0_wp, 0.5_wp, wp)
        AB_L_rf = AB_L
        call cpbtrf('L', N, KD, AB_L_rf, KD+1, info)
        call assert(info == 0, "f77 cpbtrf failed (uplo='L')")
        B_L_rf = B
        call cpbtrs('L', N, KD, NRHS, AB_L_rf, KD+1, B_L_rf, N, info_rf)
        call assert(info_rf == 0, "f77 cpbtrs failed (uplo='L')")
        call mfi_pbtrf(AB_L, uplo='L', info=info)
        call assert(info == 0, "mfi_pbtrf failed (uplo='L')")
        B_L = B
        call mfi_cpbtrs(AB_L, B_L, uplo='L', info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(B_L - B_L_rf) < sqrt(epsilon(1.0_wp))), &
            "uplo='L' results differ for mfi_cpbtrs")
    end block

    ! Empty problems
    block
        complex(REAL32) :: AB0(0,0), AB_bad(0,2), B0(1,0)
        complex(REAL32) :: B_N0(N,0)
        integer :: info0
        call mfi_cpbtrs(AB0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_cpbtrs")
        call mfi_cpbtrs(AB_mfi, B_N0, info=info0)
        call assert(info0 == 0, "nrhs=0 should succeed for mfi_cpbtrs")
        call mfi_cpbtrs(AB_bad, B_mfi, info=info0)
        call assert(info0 == -1001, "empty band with n>0 not rejected by mfi_cpbtrs")
    end block

    ! Short B and invalid uplo must be rejected
    block
        complex(REAL32) :: B_bad(1,NRHS)
        B_bad = 0.0_wp
        call mfi_cpbtrs(AB_mfi, B_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short b not rejected by mfi_cpbtrs")
        call mfi_cpbtrs(AB_mfi, B_mfi, uplo='X', info=info_mfi)
        call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_cpbtrs")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zpbtrs_gpu
    use f77_lapack, only: zpbtrs, f77_pbtrs, zpbtrf
    use mfi_blas
    use mfi_lapack, only: mfi_pbtrs, mfi_zpbtrs, mfi_pbtrf

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, KD = 1, NRHS = 2
    complex(REAL64) :: AB(KD+1,N), AB_rf(KD+1,N), AB_mfi(KD+1,N)
    complex(REAL64) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! Positive definite band matrix: diagonal 4, off-diagonal -cmplx(1,0.5)
    AB = 0.0_wp
    AB(KD+1,:) = 4.0_wp
    AB(KD,2:N) = -cmplx(1.0_wp, 0.5_wp, wp)
    B = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                 cmplx(3.0_wp, 0.5_wp, wp), cmplx(4.0_wp, 0.0_wp, wp), &
                 cmplx(-1.0_wp, 0.0_wp, wp), cmplx(0.5_wp, 1.0_wp, wp), &
                 cmplx(2.0_wp, -0.5_wp, wp), cmplx(1.0_wp, 0.0_wp, wp)], [N,NRHS])

    ! Reference: f77 factorization + f77 solve
    AB_rf = AB
    call zpbtrf('U', N, KD, AB_rf, KD+1, info)
    call assert(info == 0, "f77 zpbtrf failed")
    B_rf = B
    call zpbtrs('U', N, KD, NRHS, AB_rf, KD+1, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 zpbtrs failed")

    ! MFI: factor with the wrapper, then solve
    AB_mfi = AB
    call mfi_pbtrf(AB_mfi, info=info_mfi)
    call assert(info_mfi == 0, "mfi_pbtrf failed")
    B_mfi = B
    call mfi_zpbtrs(AB_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_zpbtrs")

    ! Generic entry point
    B_mfi = B
    call mfi_pbtrs(AB_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_pbtrs")

    ! Lower triangle
    block
        complex(REAL64) :: AB_L(KD+1,N), AB_L_rf(KD+1,N), B_L(N,NRHS), B_L_rf(N,NRHS)
        AB_L = 0.0_wp
        AB_L(1,:) = 4.0_wp
        AB_L(2,1:N-1) = cmplx(-1.0_wp, 0.5_wp, wp)
        AB_L_rf = AB_L
        call zpbtrf('L', N, KD, AB_L_rf, KD+1, info)
        call assert(info == 0, "f77 zpbtrf failed (uplo='L')")
        B_L_rf = B
        call zpbtrs('L', N, KD, NRHS, AB_L_rf, KD+1, B_L_rf, N, info_rf)
        call assert(info_rf == 0, "f77 zpbtrs failed (uplo='L')")
        call mfi_pbtrf(AB_L, uplo='L', info=info)
        call assert(info == 0, "mfi_pbtrf failed (uplo='L')")
        B_L = B
        call mfi_zpbtrs(AB_L, B_L, uplo='L', info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(B_L - B_L_rf) < sqrt(epsilon(1.0_wp))), &
            "uplo='L' results differ for mfi_zpbtrs")
    end block

    ! Empty problems
    block
        complex(REAL64) :: AB0(0,0), AB_bad(0,2), B0(1,0)
        complex(REAL64) :: B_N0(N,0)
        integer :: info0
        call mfi_zpbtrs(AB0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_zpbtrs")
        call mfi_zpbtrs(AB_mfi, B_N0, info=info0)
        call assert(info0 == 0, "nrhs=0 should succeed for mfi_zpbtrs")
        call mfi_zpbtrs(AB_bad, B_mfi, info=info0)
        call assert(info0 == -1001, "empty band with n>0 not rejected by mfi_zpbtrs")
    end block

    ! Short B and invalid uplo must be rejected
    block
        complex(REAL64) :: B_bad(1,NRHS)
        B_bad = 0.0_wp
        call mfi_zpbtrs(AB_mfi, B_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short b not rejected by mfi_zpbtrs")
        call mfi_zpbtrs(AB_mfi, B_mfi, uplo='X', info=info_mfi)
        call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_zpbtrs")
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


