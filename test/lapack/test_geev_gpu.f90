  program test_geev_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sgeev, dgeev, cgeev, zgeev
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
 call test_sgeev_gpu 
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
        "testing [31ms[0m mfi_geev ([32mGPU[0m) against [31msgeev[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dgeev_gpu 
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
        "testing [32md[0m mfi_geev ([32mGPU[0m) against [32mdgeev[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cgeev_gpu 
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
        "testing [34mc[0m mfi_geev ([32mGPU[0m) against [34mcgeev[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zgeev_gpu 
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
        "testing [33mz[0m mfi_geev ([32mGPU[0m) against [33mzgeev[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sgeev_gpu
    use f77_lapack, only: sgeev, f77_geev
    use mfi_blas
    use mfi_lapack, only: mfi_geev, mfi_sgeev

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    real(REAL32) :: A(N,N), A_in(N,N)
    real(REAL32) :: VL(N,N), VL_rf(N,N), VR(N,N), VR_rf(N,N)
    real(REAL32) :: WR(N), WR_rf(N), WI(N), WI_rf(N)
    real(REAL32), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    ! General matrix with one real and one complex-conjugate pair of eigenvalues
    A = 0.0_wp
    A(1,2) = cmplx(-1.0_wp, 0.0_wp)
    A(2,1) = cmplx( 1.0_wp, 0.0_wp)
    A(2,3) = cmplx( 0.5_wp, 0.5_wp)
    A(3,2) = cmplx( 0.5_wp, -0.5_wp)
    A(3,3) = cmplx( 2.0_wp, 0.0_wp)

    ! Test f77 interface (all eigenvectors) - workspace query and actual call
    A_in = A
    allocate(work(1))
    lwork = -1
    call sgeev('V', 'V', N, A_in, N, WR_rf, WI_rf, VL_rf, N, VR_rf, N, work, lwork, info)
    call assert(info == 0, "workspace query failed for sgeev")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    call sgeev('V', 'V', N, A_in, N, WR_rf, WI_rf, VL_rf, N, VR_rf, N, work, lwork, info)
    info_rf = info
    deallocate(work)
    call assert(info_rf == 0, "f77 sgeev failed")

    ! Test mfi interface (eigenvalues only)
    A_in = A
    WR = 0.0_wp
    WI = 0.0_wp
    call mfi_sgeev(A_in, WR, WI, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(WR - WR_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(WI - WI_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_sgeev")

    ! Test mfi interface (with left and right eigenvectors)
    A_in = A
    WR = 0.0_wp
    WI = 0.0_wp
    VL = 0.0_wp
    VR = 0.0_wp
    call mfi_geev(A_in, WR, WI, VL, VR, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(WR - WR_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(WI - WI_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(VL - VL_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(VR - VR_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_geev")

    ! JOBVL and JOBVR are independent
    A_in = A
    VL = 0.0_wp
    call mfi_sgeev(A_in, WR, WI, VL, info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(VL - VL_rf) < sqrt(epsilon(1.0_wp))), &
        "VL-only results differ for mfi_sgeev")
    A_in = A
    VR = 0.0_wp
    call mfi_sgeev(A_in, WR, WI, vr=VR, info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(VR - VR_rf) < sqrt(epsilon(1.0_wp))), &
        "VR-only results differ for mfi_sgeev")

    ! The leading dimension comes from the array, not its second extent
    block
        real(REAL32) :: VL_big(N+1,N)
        A_in = A
        VL_big = 0.0_wp
        call mfi_sgeev(A_in, WR, WI, VL_big, info=info_mfi)
        call assert(info_mfi == 0 .and. all(abs(VL_big(1:N,:) - VL_rf) < sqrt(epsilon(1.0_wp))), &
            "leading dimension mishandled by mfi_sgeev")
    end block

    block
        real(REAL32) :: VR_big(N,N+1)
        A_in = A
        VR_big = 0.0_wp
        call mfi_sgeev(A_in, WR, WI, vr=VR_big, info=info_mfi)
        call assert(info_mfi == 0 .and. all(abs(VR_big(:,1:N) - VR_rf) < sqrt(epsilon(1.0_wp))), &
            "leading dimension mishandled for vr by mfi_sgeev")
    end block

    ! Undersized eigenvector buffer must be rejected
    block
        real(REAL32) :: VL_bad(1,1), VL_bad2(N,1)
        VL_bad = 0.0_wp
        VL_bad2 = 0.0_wp
        A_in = A
        call mfi_sgeev(A_in, WR, WI, VL_bad, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "undersized vl not rejected by mfi_sgeev")
        A_in = A
        call mfi_sgeev(A_in, WR, WI, VL_bad2, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "short vl columns not rejected by mfi_sgeev")
        A_in = A
        call mfi_sgeev(A_in, WR, WI, vr=VL_bad, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "undersized vr not rejected by mfi_sgeev")
    end block

    ! A with fewer than n rows must be rejected
    block
        real(REAL32) :: A_bad(N-1,N)
        A_bad = 1.0_wp
        call mfi_sgeev(A_bad, WR, WI, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_bad == 1.0_wp), &
            "short a not rejected by mfi_sgeev")
    end block

    ! n=0 is a valid empty problem
    block
        real(REAL32) :: A0(0,0)
        integer :: info0
        real(REAL32) :: WR0(0), WI0(0)
        call mfi_sgeev(A0, WR0, WI0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_sgeev")
    end block

    ! Short eigenvalue buffer must be rejected
    block
        real(REAL32) :: WR_short(1), WI_short(1)
        WR_short = 0.0_wp
        WI_short = 0.0_wp
        A_in = A
        call mfi_sgeev(A_in, WR_short, WI, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "short wr not rejected by mfi_sgeev")
        A_in = A
        call mfi_sgeev(A_in, WR, WI_short, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "short wi not rejected by mfi_sgeev")
        A_in = A
        call mfi_sgeev(A_in, WR_short, WI_short, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "short eigenvalues not rejected by mfi_sgeev")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dgeev_gpu
    use f77_lapack, only: dgeev, f77_geev
    use mfi_blas
    use mfi_lapack, only: mfi_geev, mfi_dgeev

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    real(REAL64) :: A(N,N), A_in(N,N)
    real(REAL64) :: VL(N,N), VL_rf(N,N), VR(N,N), VR_rf(N,N)
    real(REAL64) :: WR(N), WR_rf(N), WI(N), WI_rf(N)
    real(REAL64), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    ! General matrix with one real and one complex-conjugate pair of eigenvalues
    A = 0.0_wp
    A(1,2) = cmplx(-1.0_wp, 0.0_wp)
    A(2,1) = cmplx( 1.0_wp, 0.0_wp)
    A(2,3) = cmplx( 0.5_wp, 0.5_wp)
    A(3,2) = cmplx( 0.5_wp, -0.5_wp)
    A(3,3) = cmplx( 2.0_wp, 0.0_wp)

    ! Test f77 interface (all eigenvectors) - workspace query and actual call
    A_in = A
    allocate(work(1))
    lwork = -1
    call dgeev('V', 'V', N, A_in, N, WR_rf, WI_rf, VL_rf, N, VR_rf, N, work, lwork, info)
    call assert(info == 0, "workspace query failed for dgeev")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    call dgeev('V', 'V', N, A_in, N, WR_rf, WI_rf, VL_rf, N, VR_rf, N, work, lwork, info)
    info_rf = info
    deallocate(work)
    call assert(info_rf == 0, "f77 dgeev failed")

    ! Test mfi interface (eigenvalues only)
    A_in = A
    WR = 0.0_wp
    WI = 0.0_wp
    call mfi_dgeev(A_in, WR, WI, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(WR - WR_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(WI - WI_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dgeev")

    ! Test mfi interface (with left and right eigenvectors)
    A_in = A
    WR = 0.0_wp
    WI = 0.0_wp
    VL = 0.0_wp
    VR = 0.0_wp
    call mfi_geev(A_in, WR, WI, VL, VR, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(WR - WR_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(WI - WI_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(VL - VL_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(VR - VR_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_geev")

    ! JOBVL and JOBVR are independent
    A_in = A
    VL = 0.0_wp
    call mfi_dgeev(A_in, WR, WI, VL, info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(VL - VL_rf) < sqrt(epsilon(1.0_wp))), &
        "VL-only results differ for mfi_dgeev")
    A_in = A
    VR = 0.0_wp
    call mfi_dgeev(A_in, WR, WI, vr=VR, info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(VR - VR_rf) < sqrt(epsilon(1.0_wp))), &
        "VR-only results differ for mfi_dgeev")

    ! The leading dimension comes from the array, not its second extent
    block
        real(REAL64) :: VL_big(N+1,N)
        A_in = A
        VL_big = 0.0_wp
        call mfi_dgeev(A_in, WR, WI, VL_big, info=info_mfi)
        call assert(info_mfi == 0 .and. all(abs(VL_big(1:N,:) - VL_rf) < sqrt(epsilon(1.0_wp))), &
            "leading dimension mishandled by mfi_dgeev")
    end block

    block
        real(REAL64) :: VR_big(N,N+1)
        A_in = A
        VR_big = 0.0_wp
        call mfi_dgeev(A_in, WR, WI, vr=VR_big, info=info_mfi)
        call assert(info_mfi == 0 .and. all(abs(VR_big(:,1:N) - VR_rf) < sqrt(epsilon(1.0_wp))), &
            "leading dimension mishandled for vr by mfi_dgeev")
    end block

    ! Undersized eigenvector buffer must be rejected
    block
        real(REAL64) :: VL_bad(1,1), VL_bad2(N,1)
        VL_bad = 0.0_wp
        VL_bad2 = 0.0_wp
        A_in = A
        call mfi_dgeev(A_in, WR, WI, VL_bad, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "undersized vl not rejected by mfi_dgeev")
        A_in = A
        call mfi_dgeev(A_in, WR, WI, VL_bad2, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "short vl columns not rejected by mfi_dgeev")
        A_in = A
        call mfi_dgeev(A_in, WR, WI, vr=VL_bad, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "undersized vr not rejected by mfi_dgeev")
    end block

    ! A with fewer than n rows must be rejected
    block
        real(REAL64) :: A_bad(N-1,N)
        A_bad = 1.0_wp
        call mfi_dgeev(A_bad, WR, WI, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_bad == 1.0_wp), &
            "short a not rejected by mfi_dgeev")
    end block

    ! n=0 is a valid empty problem
    block
        real(REAL64) :: A0(0,0)
        integer :: info0
        real(REAL64) :: WR0(0), WI0(0)
        call mfi_dgeev(A0, WR0, WI0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_dgeev")
    end block

    ! Short eigenvalue buffer must be rejected
    block
        real(REAL64) :: WR_short(1), WI_short(1)
        WR_short = 0.0_wp
        WI_short = 0.0_wp
        A_in = A
        call mfi_dgeev(A_in, WR_short, WI, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "short wr not rejected by mfi_dgeev")
        A_in = A
        call mfi_dgeev(A_in, WR, WI_short, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "short wi not rejected by mfi_dgeev")
        A_in = A
        call mfi_dgeev(A_in, WR_short, WI_short, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "short eigenvalues not rejected by mfi_dgeev")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_cgeev_gpu
    use f77_lapack, only: cgeev, f77_geev
    use mfi_blas
    use mfi_lapack, only: mfi_geev, mfi_cgeev

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    complex(REAL32) :: A(N,N), A_in(N,N)
    complex(REAL32) :: VL(N,N), VL_rf(N,N), VR(N,N), VR_rf(N,N)
    complex(REAL32) :: W(N), W_rf(N)
    complex(REAL32), allocatable :: work(:)
    real(REAL32), allocatable :: rwork(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    ! General matrix with one real and one complex-conjugate pair of eigenvalues
    A = 0.0_wp
    A(1,2) = cmplx(-1.0_wp, 0.0_wp)
    A(2,1) = cmplx( 1.0_wp, 0.0_wp)
    A(2,3) = cmplx( 0.5_wp, 0.5_wp)
    A(3,2) = cmplx( 0.5_wp, -0.5_wp)
    A(3,3) = cmplx( 2.0_wp, 0.0_wp)

    ! Test f77 interface (all eigenvectors) - workspace query and actual call
    A_in = A
    allocate(rwork(2*N))
    allocate(work(1))
    lwork = -1
    call cgeev('V', 'V', N, A_in, N, W_rf, VL_rf, N, VR_rf, N, work, lwork, rwork, info)
    call assert(info == 0, "workspace query failed for cgeev")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    call cgeev('V', 'V', N, A_in, N, W_rf, VL_rf, N, VR_rf, N, work, lwork, rwork, info)
    info_rf = info
    deallocate(work)
    deallocate(rwork)
    call assert(info_rf == 0, "f77 cgeev failed")

    ! Test mfi interface (eigenvalues only)
    A_in = A
    W = 0.0_wp
    call mfi_cgeev(A_in, W, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(W - W_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_cgeev")

    ! Test mfi interface (with left and right eigenvectors)
    A_in = A
    W = 0.0_wp
    VL = 0.0_wp
    VR = 0.0_wp
    call mfi_geev(A_in, W, VL, VR, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(W - W_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(VL - VL_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(VR - VR_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_geev")

    ! JOBVL and JOBVR are independent
    A_in = A
    VL = 0.0_wp
    call mfi_cgeev(A_in, W, VL, info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(VL - VL_rf) < sqrt(epsilon(1.0_wp))), &
        "VL-only results differ for mfi_cgeev")
    A_in = A
    VR = 0.0_wp
    call mfi_cgeev(A_in, W, vr=VR, info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(VR - VR_rf) < sqrt(epsilon(1.0_wp))), &
        "VR-only results differ for mfi_cgeev")

    ! The leading dimension comes from the array, not its second extent
    block
        complex(REAL32) :: VL_big(N+1,N)
        A_in = A
        VL_big = 0.0_wp
        call mfi_cgeev(A_in, W, VL_big, info=info_mfi)
        call assert(info_mfi == 0 .and. all(abs(VL_big(1:N,:) - VL_rf) < sqrt(epsilon(1.0_wp))), &
            "leading dimension mishandled by mfi_cgeev")
    end block

    block
        complex(REAL32) :: VR_big(N,N+1)
        A_in = A
        VR_big = 0.0_wp
        call mfi_cgeev(A_in, W, vr=VR_big, info=info_mfi)
        call assert(info_mfi == 0 .and. all(abs(VR_big(:,1:N) - VR_rf) < sqrt(epsilon(1.0_wp))), &
            "leading dimension mishandled for vr by mfi_cgeev")
    end block

    ! Undersized eigenvector buffer must be rejected
    block
        complex(REAL32) :: VL_bad(1,1), VL_bad2(N,1)
        VL_bad = 0.0_wp
        VL_bad2 = 0.0_wp
        A_in = A
        call mfi_cgeev(A_in, W, VL_bad, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "undersized vl not rejected by mfi_cgeev")
        A_in = A
        call mfi_cgeev(A_in, W, VL_bad2, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "short vl columns not rejected by mfi_cgeev")
        A_in = A
        call mfi_cgeev(A_in, W, vr=VL_bad, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "undersized vr not rejected by mfi_cgeev")
    end block

    ! A with fewer than n rows must be rejected
    block
        complex(REAL32) :: A_bad(N-1,N)
        A_bad = 1.0_wp
        call mfi_cgeev(A_bad, W, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_bad == 1.0_wp), &
            "short a not rejected by mfi_cgeev")
    end block

    ! n=0 is a valid empty problem
    block
        complex(REAL32) :: A0(0,0)
        integer :: info0
        complex(REAL32) :: W0(0)
        call mfi_cgeev(A0, W0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_cgeev")
    end block

    ! Short eigenvalue buffer must be rejected
    block
        complex(REAL32) :: W_short(1)
        W_short = 0.0_wp
        A_in = A
        call mfi_cgeev(A_in, W_short, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "short eigenvalues not rejected by mfi_cgeev")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zgeev_gpu
    use f77_lapack, only: zgeev, f77_geev
    use mfi_blas
    use mfi_lapack, only: mfi_geev, mfi_zgeev

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    complex(REAL64) :: A(N,N), A_in(N,N)
    complex(REAL64) :: VL(N,N), VL_rf(N,N), VR(N,N), VR_rf(N,N)
    complex(REAL64) :: W(N), W_rf(N)
    complex(REAL64), allocatable :: work(:)
    real(REAL64), allocatable :: rwork(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    ! General matrix with one real and one complex-conjugate pair of eigenvalues
    A = 0.0_wp
    A(1,2) = cmplx(-1.0_wp, 0.0_wp)
    A(2,1) = cmplx( 1.0_wp, 0.0_wp)
    A(2,3) = cmplx( 0.5_wp, 0.5_wp)
    A(3,2) = cmplx( 0.5_wp, -0.5_wp)
    A(3,3) = cmplx( 2.0_wp, 0.0_wp)

    ! Test f77 interface (all eigenvectors) - workspace query and actual call
    A_in = A
    allocate(rwork(2*N))
    allocate(work(1))
    lwork = -1
    call zgeev('V', 'V', N, A_in, N, W_rf, VL_rf, N, VR_rf, N, work, lwork, rwork, info)
    call assert(info == 0, "workspace query failed for zgeev")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    call zgeev('V', 'V', N, A_in, N, W_rf, VL_rf, N, VR_rf, N, work, lwork, rwork, info)
    info_rf = info
    deallocate(work)
    deallocate(rwork)
    call assert(info_rf == 0, "f77 zgeev failed")

    ! Test mfi interface (eigenvalues only)
    A_in = A
    W = 0.0_wp
    call mfi_zgeev(A_in, W, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(W - W_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_zgeev")

    ! Test mfi interface (with left and right eigenvectors)
    A_in = A
    W = 0.0_wp
    VL = 0.0_wp
    VR = 0.0_wp
    call mfi_geev(A_in, W, VL, VR, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(W - W_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(VL - VL_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(VR - VR_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_geev")

    ! JOBVL and JOBVR are independent
    A_in = A
    VL = 0.0_wp
    call mfi_zgeev(A_in, W, VL, info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(VL - VL_rf) < sqrt(epsilon(1.0_wp))), &
        "VL-only results differ for mfi_zgeev")
    A_in = A
    VR = 0.0_wp
    call mfi_zgeev(A_in, W, vr=VR, info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(VR - VR_rf) < sqrt(epsilon(1.0_wp))), &
        "VR-only results differ for mfi_zgeev")

    ! The leading dimension comes from the array, not its second extent
    block
        complex(REAL64) :: VL_big(N+1,N)
        A_in = A
        VL_big = 0.0_wp
        call mfi_zgeev(A_in, W, VL_big, info=info_mfi)
        call assert(info_mfi == 0 .and. all(abs(VL_big(1:N,:) - VL_rf) < sqrt(epsilon(1.0_wp))), &
            "leading dimension mishandled by mfi_zgeev")
    end block

    block
        complex(REAL64) :: VR_big(N,N+1)
        A_in = A
        VR_big = 0.0_wp
        call mfi_zgeev(A_in, W, vr=VR_big, info=info_mfi)
        call assert(info_mfi == 0 .and. all(abs(VR_big(:,1:N) - VR_rf) < sqrt(epsilon(1.0_wp))), &
            "leading dimension mishandled for vr by mfi_zgeev")
    end block

    ! Undersized eigenvector buffer must be rejected
    block
        complex(REAL64) :: VL_bad(1,1), VL_bad2(N,1)
        VL_bad = 0.0_wp
        VL_bad2 = 0.0_wp
        A_in = A
        call mfi_zgeev(A_in, W, VL_bad, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "undersized vl not rejected by mfi_zgeev")
        A_in = A
        call mfi_zgeev(A_in, W, VL_bad2, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "short vl columns not rejected by mfi_zgeev")
        A_in = A
        call mfi_zgeev(A_in, W, vr=VL_bad, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "undersized vr not rejected by mfi_zgeev")
    end block

    ! A with fewer than n rows must be rejected
    block
        complex(REAL64) :: A_bad(N-1,N)
        A_bad = 1.0_wp
        call mfi_zgeev(A_bad, W, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_bad == 1.0_wp), &
            "short a not rejected by mfi_zgeev")
    end block

    ! n=0 is a valid empty problem
    block
        complex(REAL64) :: A0(0,0)
        integer :: info0
        complex(REAL64) :: W0(0)
        call mfi_zgeev(A0, W0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_zgeev")
    end block

    ! Short eigenvalue buffer must be rejected
    block
        complex(REAL64) :: W_short(1)
        W_short = 0.0_wp
        A_in = A
        call mfi_zgeev(A_in, W_short, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "short eigenvalues not rejected by mfi_zgeev")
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


