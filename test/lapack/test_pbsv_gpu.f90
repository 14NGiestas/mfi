  program test_pbsv_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: spbsv, dpbsv, cpbsv, zpbsv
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
 call test_spbsv_gpu 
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
        "testing [31ms[0m mfi_pbsv ([32mGPU[0m) against [31mspbsv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dpbsv_gpu 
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
        "testing [32md[0m mfi_pbsv ([32mGPU[0m) against [32mdpbsv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cpbsv_gpu 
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
        "testing [34mc[0m mfi_pbsv ([32mGPU[0m) against [34mcpbsv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zpbsv_gpu 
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
        "testing [33mz[0m mfi_pbsv ([32mGPU[0m) against [33mzpbsv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_spbsv_gpu
    use f77_lapack, only: spbsv
    use mfi_blas
    use mfi_lapack, only: mfi_pbsv, mfi_spbsv

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, KD = 1, NRHS = 2
    real(REAL32) :: AB(KD+1,N), AB_rf(KD+1,N), AB_mfi(KD+1,N)
    real(REAL32) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Positive definite band matrix: diagonal 4, off-diagonal -cmplx(1,0.5)
    AB = 0.0_wp
    AB(KD+1,:) = 4.0_wp
    AB(KD,2:N) = -cmplx(1.0_wp, 0.5_wp, wp)
    B = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                 cmplx(3.0_wp, 0.5_wp, wp), cmplx(4.0_wp, 0.0_wp, wp), &
                 cmplx(-1.0_wp, 0.0_wp, wp), cmplx(0.5_wp, 1.0_wp, wp), &
                 cmplx(2.0_wp, -0.5_wp, wp), cmplx(1.0_wp, 0.0_wp, wp)], [N,NRHS])

    ! Test f77 interface
    AB_rf = AB
    B_rf = B
    call spbsv('U', N, KD, NRHS, AB_rf, KD+1, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 spbsv failed")

    ! Test mfi interface
    AB_mfi = AB
    B_mfi = B
    call mfi_spbsv(AB_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(AB_mfi - AB_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_spbsv")

    ! Lower triangle, via the generic entry point
    block
        real(REAL32) :: AB_L(KD+1,N), AB_L_rf(KD+1,N), B_L(N,NRHS), B_L_rf(N,NRHS)
        AB_L = 0.0_wp
        AB_L(1,:) = 4.0_wp
        AB_L(2,1:N-1) = cmplx(-1.0_wp, 0.5_wp, wp)
        AB_L_rf = AB_L
        B_L_rf = B
        call spbsv('L', N, KD, NRHS, AB_L_rf, KD+1, B_L_rf, N, info_rf)
        call assert(info_rf == 0, "f77 spbsv failed (uplo='L')")
        B_L = B
        call mfi_pbsv(AB_L, B_L, uplo='L', info=info_mfi)
        call assert(info_mfi == info_rf .and. &
                    all(abs(B_L - B_L_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(AB_L - AB_L_rf) < sqrt(epsilon(1.0_wp))), &
                    "uplo='L' results differ for mfi_pbsv")
    end block

    ! Not positive definite reports info > 0 (same as the reference)
    AB_mfi = 0.0_wp
    AB_mfi(KD+1,:) = -1.0_wp
    AB_rf = AB_mfi
    B_mfi = B
    B_rf = B
    call spbsv('U', N, KD, NRHS, AB_rf, KD+1, B_rf, N, info_rf)
    call mfi_spbsv(AB_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. info_mfi > 0, &
                "non-positive-definite band not reported by mfi_spbsv")

    ! Wider band (KD=2) so kd is not hardcoded to 1
    block
        integer, parameter :: KD2 = 2
        real(REAL32) :: AB2(KD2+1,N), AB2_rf(KD2+1,N), B2(N,NRHS), B2_rf(N,NRHS)
        AB2 = 0.0_wp
        AB2(KD2+1,:) = 6.0_wp
        AB2(KD2,2:N) = -cmplx(1.0_wp, 0.5_wp, wp)
        AB2(KD2-1,3:N) = cmplx(0.5_wp, -0.5_wp, wp)
        AB2_rf = AB2
        B2_rf = B
        call spbsv('U', N, KD2, NRHS, AB2_rf, KD2+1, B2_rf, N, info_rf)
        call assert(info_rf == 0, "f77 spbsv failed (kd=2)")
        B2 = B
        call mfi_spbsv(AB2, B2, info=info_mfi)
        call assert(info_mfi == info_rf .and. &
                    all(abs(B2 - B2_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(AB2 - AB2_rf) < sqrt(epsilon(1.0_wp))), &
                    "kd=2 results differ for mfi_spbsv")
    end block

    ! Empty problems and short buffers
    block
        real(REAL32) :: AB0(1,0), B0(0,0), B_N0(N,0), B_bad(1,NRHS), AB_bad(0,N)
        integer :: info0
        B_bad = 0.0_wp
        call mfi_spbsv(AB0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_spbsv")
        AB_mfi = AB
        call mfi_spbsv(AB_mfi, B_N0, info=info0)
        call assert(info0 == 0, "nrhs=0 should succeed for mfi_spbsv")
        call mfi_spbsv(AB_mfi, B_bad, info=info0)
        call assert(info0 == -1001, "short b not rejected by mfi_spbsv")
        call mfi_spbsv(AB_bad, B_mfi, info=info0)
        call assert(info0 == -1001, "empty band not rejected by mfi_spbsv")
        call mfi_spbsv(AB_mfi, B_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_spbsv")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dpbsv_gpu
    use f77_lapack, only: dpbsv
    use mfi_blas
    use mfi_lapack, only: mfi_pbsv, mfi_dpbsv

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, KD = 1, NRHS = 2
    real(REAL64) :: AB(KD+1,N), AB_rf(KD+1,N), AB_mfi(KD+1,N)
    real(REAL64) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Positive definite band matrix: diagonal 4, off-diagonal -cmplx(1,0.5)
    AB = 0.0_wp
    AB(KD+1,:) = 4.0_wp
    AB(KD,2:N) = -cmplx(1.0_wp, 0.5_wp, wp)
    B = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                 cmplx(3.0_wp, 0.5_wp, wp), cmplx(4.0_wp, 0.0_wp, wp), &
                 cmplx(-1.0_wp, 0.0_wp, wp), cmplx(0.5_wp, 1.0_wp, wp), &
                 cmplx(2.0_wp, -0.5_wp, wp), cmplx(1.0_wp, 0.0_wp, wp)], [N,NRHS])

    ! Test f77 interface
    AB_rf = AB
    B_rf = B
    call dpbsv('U', N, KD, NRHS, AB_rf, KD+1, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 dpbsv failed")

    ! Test mfi interface
    AB_mfi = AB
    B_mfi = B
    call mfi_dpbsv(AB_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(AB_mfi - AB_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dpbsv")

    ! Lower triangle, via the generic entry point
    block
        real(REAL64) :: AB_L(KD+1,N), AB_L_rf(KD+1,N), B_L(N,NRHS), B_L_rf(N,NRHS)
        AB_L = 0.0_wp
        AB_L(1,:) = 4.0_wp
        AB_L(2,1:N-1) = cmplx(-1.0_wp, 0.5_wp, wp)
        AB_L_rf = AB_L
        B_L_rf = B
        call dpbsv('L', N, KD, NRHS, AB_L_rf, KD+1, B_L_rf, N, info_rf)
        call assert(info_rf == 0, "f77 dpbsv failed (uplo='L')")
        B_L = B
        call mfi_pbsv(AB_L, B_L, uplo='L', info=info_mfi)
        call assert(info_mfi == info_rf .and. &
                    all(abs(B_L - B_L_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(AB_L - AB_L_rf) < sqrt(epsilon(1.0_wp))), &
                    "uplo='L' results differ for mfi_pbsv")
    end block

    ! Not positive definite reports info > 0 (same as the reference)
    AB_mfi = 0.0_wp
    AB_mfi(KD+1,:) = -1.0_wp
    AB_rf = AB_mfi
    B_mfi = B
    B_rf = B
    call dpbsv('U', N, KD, NRHS, AB_rf, KD+1, B_rf, N, info_rf)
    call mfi_dpbsv(AB_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. info_mfi > 0, &
                "non-positive-definite band not reported by mfi_dpbsv")

    ! Wider band (KD=2) so kd is not hardcoded to 1
    block
        integer, parameter :: KD2 = 2
        real(REAL64) :: AB2(KD2+1,N), AB2_rf(KD2+1,N), B2(N,NRHS), B2_rf(N,NRHS)
        AB2 = 0.0_wp
        AB2(KD2+1,:) = 6.0_wp
        AB2(KD2,2:N) = -cmplx(1.0_wp, 0.5_wp, wp)
        AB2(KD2-1,3:N) = cmplx(0.5_wp, -0.5_wp, wp)
        AB2_rf = AB2
        B2_rf = B
        call dpbsv('U', N, KD2, NRHS, AB2_rf, KD2+1, B2_rf, N, info_rf)
        call assert(info_rf == 0, "f77 dpbsv failed (kd=2)")
        B2 = B
        call mfi_dpbsv(AB2, B2, info=info_mfi)
        call assert(info_mfi == info_rf .and. &
                    all(abs(B2 - B2_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(AB2 - AB2_rf) < sqrt(epsilon(1.0_wp))), &
                    "kd=2 results differ for mfi_dpbsv")
    end block

    ! Empty problems and short buffers
    block
        real(REAL64) :: AB0(1,0), B0(0,0), B_N0(N,0), B_bad(1,NRHS), AB_bad(0,N)
        integer :: info0
        B_bad = 0.0_wp
        call mfi_dpbsv(AB0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_dpbsv")
        AB_mfi = AB
        call mfi_dpbsv(AB_mfi, B_N0, info=info0)
        call assert(info0 == 0, "nrhs=0 should succeed for mfi_dpbsv")
        call mfi_dpbsv(AB_mfi, B_bad, info=info0)
        call assert(info0 == -1001, "short b not rejected by mfi_dpbsv")
        call mfi_dpbsv(AB_bad, B_mfi, info=info0)
        call assert(info0 == -1001, "empty band not rejected by mfi_dpbsv")
        call mfi_dpbsv(AB_mfi, B_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_dpbsv")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_cpbsv_gpu
    use f77_lapack, only: cpbsv
    use mfi_blas
    use mfi_lapack, only: mfi_pbsv, mfi_cpbsv

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, KD = 1, NRHS = 2
    complex(REAL32) :: AB(KD+1,N), AB_rf(KD+1,N), AB_mfi(KD+1,N)
    complex(REAL32) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Positive definite band matrix: diagonal 4, off-diagonal -cmplx(1,0.5)
    AB = 0.0_wp
    AB(KD+1,:) = 4.0_wp
    AB(KD,2:N) = -cmplx(1.0_wp, 0.5_wp, wp)
    B = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                 cmplx(3.0_wp, 0.5_wp, wp), cmplx(4.0_wp, 0.0_wp, wp), &
                 cmplx(-1.0_wp, 0.0_wp, wp), cmplx(0.5_wp, 1.0_wp, wp), &
                 cmplx(2.0_wp, -0.5_wp, wp), cmplx(1.0_wp, 0.0_wp, wp)], [N,NRHS])

    ! Test f77 interface
    AB_rf = AB
    B_rf = B
    call cpbsv('U', N, KD, NRHS, AB_rf, KD+1, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 cpbsv failed")

    ! Test mfi interface
    AB_mfi = AB
    B_mfi = B
    call mfi_cpbsv(AB_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(AB_mfi - AB_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_cpbsv")

    ! Lower triangle, via the generic entry point
    block
        complex(REAL32) :: AB_L(KD+1,N), AB_L_rf(KD+1,N), B_L(N,NRHS), B_L_rf(N,NRHS)
        AB_L = 0.0_wp
        AB_L(1,:) = 4.0_wp
        AB_L(2,1:N-1) = cmplx(-1.0_wp, 0.5_wp, wp)
        AB_L_rf = AB_L
        B_L_rf = B
        call cpbsv('L', N, KD, NRHS, AB_L_rf, KD+1, B_L_rf, N, info_rf)
        call assert(info_rf == 0, "f77 cpbsv failed (uplo='L')")
        B_L = B
        call mfi_pbsv(AB_L, B_L, uplo='L', info=info_mfi)
        call assert(info_mfi == info_rf .and. &
                    all(abs(B_L - B_L_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(AB_L - AB_L_rf) < sqrt(epsilon(1.0_wp))), &
                    "uplo='L' results differ for mfi_pbsv")
    end block

    ! Not positive definite reports info > 0 (same as the reference)
    AB_mfi = 0.0_wp
    AB_mfi(KD+1,:) = -1.0_wp
    AB_rf = AB_mfi
    B_mfi = B
    B_rf = B
    call cpbsv('U', N, KD, NRHS, AB_rf, KD+1, B_rf, N, info_rf)
    call mfi_cpbsv(AB_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. info_mfi > 0, &
                "non-positive-definite band not reported by mfi_cpbsv")

    ! Wider band (KD=2) so kd is not hardcoded to 1
    block
        integer, parameter :: KD2 = 2
        complex(REAL32) :: AB2(KD2+1,N), AB2_rf(KD2+1,N), B2(N,NRHS), B2_rf(N,NRHS)
        AB2 = 0.0_wp
        AB2(KD2+1,:) = 6.0_wp
        AB2(KD2,2:N) = -cmplx(1.0_wp, 0.5_wp, wp)
        AB2(KD2-1,3:N) = cmplx(0.5_wp, -0.5_wp, wp)
        AB2_rf = AB2
        B2_rf = B
        call cpbsv('U', N, KD2, NRHS, AB2_rf, KD2+1, B2_rf, N, info_rf)
        call assert(info_rf == 0, "f77 cpbsv failed (kd=2)")
        B2 = B
        call mfi_cpbsv(AB2, B2, info=info_mfi)
        call assert(info_mfi == info_rf .and. &
                    all(abs(B2 - B2_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(AB2 - AB2_rf) < sqrt(epsilon(1.0_wp))), &
                    "kd=2 results differ for mfi_cpbsv")
    end block

    ! Empty problems and short buffers
    block
        complex(REAL32) :: AB0(1,0), B0(0,0), B_N0(N,0), B_bad(1,NRHS), AB_bad(0,N)
        integer :: info0
        B_bad = 0.0_wp
        call mfi_cpbsv(AB0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_cpbsv")
        AB_mfi = AB
        call mfi_cpbsv(AB_mfi, B_N0, info=info0)
        call assert(info0 == 0, "nrhs=0 should succeed for mfi_cpbsv")
        call mfi_cpbsv(AB_mfi, B_bad, info=info0)
        call assert(info0 == -1001, "short b not rejected by mfi_cpbsv")
        call mfi_cpbsv(AB_bad, B_mfi, info=info0)
        call assert(info0 == -1001, "empty band not rejected by mfi_cpbsv")
        call mfi_cpbsv(AB_mfi, B_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_cpbsv")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zpbsv_gpu
    use f77_lapack, only: zpbsv
    use mfi_blas
    use mfi_lapack, only: mfi_pbsv, mfi_zpbsv

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, KD = 1, NRHS = 2
    complex(REAL64) :: AB(KD+1,N), AB_rf(KD+1,N), AB_mfi(KD+1,N)
    complex(REAL64) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Positive definite band matrix: diagonal 4, off-diagonal -cmplx(1,0.5)
    AB = 0.0_wp
    AB(KD+1,:) = 4.0_wp
    AB(KD,2:N) = -cmplx(1.0_wp, 0.5_wp, wp)
    B = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                 cmplx(3.0_wp, 0.5_wp, wp), cmplx(4.0_wp, 0.0_wp, wp), &
                 cmplx(-1.0_wp, 0.0_wp, wp), cmplx(0.5_wp, 1.0_wp, wp), &
                 cmplx(2.0_wp, -0.5_wp, wp), cmplx(1.0_wp, 0.0_wp, wp)], [N,NRHS])

    ! Test f77 interface
    AB_rf = AB
    B_rf = B
    call zpbsv('U', N, KD, NRHS, AB_rf, KD+1, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 zpbsv failed")

    ! Test mfi interface
    AB_mfi = AB
    B_mfi = B
    call mfi_zpbsv(AB_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(AB_mfi - AB_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_zpbsv")

    ! Lower triangle, via the generic entry point
    block
        complex(REAL64) :: AB_L(KD+1,N), AB_L_rf(KD+1,N), B_L(N,NRHS), B_L_rf(N,NRHS)
        AB_L = 0.0_wp
        AB_L(1,:) = 4.0_wp
        AB_L(2,1:N-1) = cmplx(-1.0_wp, 0.5_wp, wp)
        AB_L_rf = AB_L
        B_L_rf = B
        call zpbsv('L', N, KD, NRHS, AB_L_rf, KD+1, B_L_rf, N, info_rf)
        call assert(info_rf == 0, "f77 zpbsv failed (uplo='L')")
        B_L = B
        call mfi_pbsv(AB_L, B_L, uplo='L', info=info_mfi)
        call assert(info_mfi == info_rf .and. &
                    all(abs(B_L - B_L_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(AB_L - AB_L_rf) < sqrt(epsilon(1.0_wp))), &
                    "uplo='L' results differ for mfi_pbsv")
    end block

    ! Not positive definite reports info > 0 (same as the reference)
    AB_mfi = 0.0_wp
    AB_mfi(KD+1,:) = -1.0_wp
    AB_rf = AB_mfi
    B_mfi = B
    B_rf = B
    call zpbsv('U', N, KD, NRHS, AB_rf, KD+1, B_rf, N, info_rf)
    call mfi_zpbsv(AB_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. info_mfi > 0, &
                "non-positive-definite band not reported by mfi_zpbsv")

    ! Wider band (KD=2) so kd is not hardcoded to 1
    block
        integer, parameter :: KD2 = 2
        complex(REAL64) :: AB2(KD2+1,N), AB2_rf(KD2+1,N), B2(N,NRHS), B2_rf(N,NRHS)
        AB2 = 0.0_wp
        AB2(KD2+1,:) = 6.0_wp
        AB2(KD2,2:N) = -cmplx(1.0_wp, 0.5_wp, wp)
        AB2(KD2-1,3:N) = cmplx(0.5_wp, -0.5_wp, wp)
        AB2_rf = AB2
        B2_rf = B
        call zpbsv('U', N, KD2, NRHS, AB2_rf, KD2+1, B2_rf, N, info_rf)
        call assert(info_rf == 0, "f77 zpbsv failed (kd=2)")
        B2 = B
        call mfi_zpbsv(AB2, B2, info=info_mfi)
        call assert(info_mfi == info_rf .and. &
                    all(abs(B2 - B2_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(AB2 - AB2_rf) < sqrt(epsilon(1.0_wp))), &
                    "kd=2 results differ for mfi_zpbsv")
    end block

    ! Empty problems and short buffers
    block
        complex(REAL64) :: AB0(1,0), B0(0,0), B_N0(N,0), B_bad(1,NRHS), AB_bad(0,N)
        integer :: info0
        B_bad = 0.0_wp
        call mfi_zpbsv(AB0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_zpbsv")
        AB_mfi = AB
        call mfi_zpbsv(AB_mfi, B_N0, info=info0)
        call assert(info0 == 0, "nrhs=0 should succeed for mfi_zpbsv")
        call mfi_zpbsv(AB_mfi, B_bad, info=info0)
        call assert(info0 == -1001, "short b not rejected by mfi_zpbsv")
        call mfi_zpbsv(AB_bad, B_mfi, info=info0)
        call assert(info0 == -1001, "empty band not rejected by mfi_zpbsv")
        call mfi_zpbsv(AB_mfi, B_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_zpbsv")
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


