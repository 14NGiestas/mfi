  program test_ggev_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sggev, dggev, cggev, zggev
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
 call test_sggev_gpu 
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
        "testing [31ms[0m mfi_ggev ([32mGPU[0m) against [31msggev[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dggev_gpu 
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
        "testing [32md[0m mfi_ggev ([32mGPU[0m) against [32mdggev[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cggev_gpu 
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
        "testing [34mc[0m mfi_ggev ([32mGPU[0m) against [34mcggev[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zggev_gpu 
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
        "testing [33mz[0m mfi_ggev ([32mGPU[0m) against [33mzggev[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sggev_gpu
    use f77_lapack, only: sggev, f77_ggev
    use mfi_blas
    use mfi_lapack, only: mfi_ggev, mfi_sggev

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    real(REAL32) :: A(N,N), A_in(N,N), B(N,N), B_in(N,N)
    real(REAL32) :: VL(N,N), VL_rf(N,N), VR(N,N), VR_rf(N,N)
    real(REAL32) :: ALPHAR(N), ALPHAR_rf(N), ALPHAI(N), ALPHAI_rf(N), BETA(N), BETA_rf(N)
    real(REAL32), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    ! General pencils (A, B) with B nonsingular
    A = reshape([1.0_wp, 0.0_wp, 1.0_wp, &
                 2.0_wp, 3.0_wp, 0.0_wp, &
                 0.0_wp, 1.0_wp, 2.0_wp], [N,N])
    B = reshape([2.0_wp, 1.0_wp, 0.0_wp, &
                 0.0_wp, 1.0_wp, 1.0_wp, &
                 1.0_wp, 0.0_wp, 3.0_wp], [N,N])

    ! Test f77 interface (all eigenvectors) - workspace query and actual call
    A_in = A
    B_in = B
    allocate(work(1))
    lwork = -1
    call sggev('V', 'V', N, A_in, N, B_in, N, ALPHAR_rf, ALPHAI_rf, BETA_rf, VL_rf, N, VR_rf, N, work, lwork, info)
    call assert(info == 0, "workspace query failed for sggev")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    B_in = B
    call sggev('V', 'V', N, A_in, N, B_in, N, ALPHAR_rf, ALPHAI_rf, BETA_rf, VL_rf, N, VR_rf, N, work, lwork, info)
    info_rf = info
    deallocate(work)
    call assert(info_rf == 0, "f77 sggev failed")

    ! Test mfi interface (eigenvalues only)
    A_in = A
    B_in = B
    ALPHAR = 0.0_wp
    ALPHAI = 0.0_wp
    BETA = 0.0_wp
    call mfi_sggev(A_in, B_in, ALPHAR, ALPHAI, BETA, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(ALPHAR - ALPHAR_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(ALPHAI - ALPHAI_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(BETA - BETA_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_sggev")

    ! Test mfi interface (with left and right eigenvectors)
    A_in = A
    B_in = B
    ALPHAR = 0.0_wp
    ALPHAI = 0.0_wp
    BETA = 0.0_wp
    VL = 0.0_wp
    VR = 0.0_wp
    call mfi_ggev(A_in, B_in, ALPHAR, ALPHAI, BETA, VL, VR, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(ALPHAR - ALPHAR_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(ALPHAI - ALPHAI_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(BETA - BETA_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(VL - VL_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(VR - VR_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_ggev")

    ! Undersized eigenvector buffer must be rejected
    block
        real(REAL32) :: VL_bad(1,1)
        VL_bad = 0.0_wp
        A_in = A
        B_in = B
        call mfi_sggev(A_in, B_in, ALPHAR, ALPHAI, BETA, VL_bad, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A) .and. all(B_in == B), &
            "undersized vl not rejected by mfi_sggev")
    end block

    ! JOBVL and JOBVR are independent
    A_in = A
    B_in = B
    VL = 0.0_wp
    call mfi_sggev(A_in, B_in, ALPHAR, ALPHAI, BETA, VL, info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(VL - VL_rf) < sqrt(epsilon(1.0_wp))), &
        "VL-only results differ for mfi_sggev")
    A_in = A
    B_in = B
    VR = 0.0_wp
    call mfi_sggev(A_in, B_in, ALPHAR, ALPHAI, BETA, vr=VR, info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(VR - VR_rf) < sqrt(epsilon(1.0_wp))), &
        "VR-only results differ for mfi_sggev")

    ! The leading dimension comes from the array
    block
        real(REAL32) :: VL_big(N+1,N)
        A_in = A
        B_in = B
        VL_big = 0.0_wp
        call mfi_sggev(A_in, B_in, ALPHAR, ALPHAI, BETA, VL_big, info=info_mfi)
        call assert(info_mfi == 0 .and. all(abs(VL_big(1:N,:) - VL_rf) < sqrt(epsilon(1.0_wp))) .and. &
            all(VL_big(N+1,:) == 0.0_wp), "leading dimension mishandled by mfi_sggev")
    end block

    ! n=0 is a valid empty problem
    block
        real(REAL32) :: A0(0,0), B0(0,0)
        integer :: info0
        real(REAL32) :: AR0(0), AI0(0), BE0(0)
        call mfi_sggev(A0, B0, AR0, AI0, BE0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_sggev")
    end block

    ! A with fewer than n rows must be rejected
    block
        real(REAL32) :: A_bad(N-1,N)
        A_bad = 1.0_wp
        B_in = B
        call mfi_sggev(A_bad, B_in, ALPHAR, ALPHAI, BETA, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_bad == 1.0_wp) .and. all(B_in == B), &
            "short a not rejected by mfi_sggev")
    end block

    ! Short eigenvalue buffer must be rejected
    block
        real(REAL32) :: AR_short(1), AI_full(N), BE_full(N)
        AR_short = 0.0_wp
        AI_full = 0.0_wp
        BE_full = 0.0_wp
        A_in = A
        B_in = B
        call mfi_sggev(A_in, B_in, AR_short, AI_full, BE_full, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A) .and. all(B_in == B), &
            "short eigenvalues not rejected by mfi_sggev")
    end block

    ! n=1 scalar edge
    block
        real(REAL32) :: A1(1,1), B1(1,1)
        integer :: info1
        real(REAL32) :: AR1(1), AI1(1), BE1(1)
        A1 = 2.0_wp
        B1 = 1.0_wp
        call mfi_sggev(A1, B1, AR1, AI1, BE1, info=info1)
        call assert(info1 == 0, "n=1 should succeed for mfi_sggev")
    end block

    ! A singular B yields infinite eigenvalues (beta = 0)
    block
        real(REAL32) :: B_sing(N,N)
        B_sing = B
        B_sing(N,:) = B_sing(1,:)
        A_in = A
        B_in = B_sing
        ALPHAR = 0.0_wp
        ALPHAI = 0.0_wp
        BETA = 0.0_wp
        call mfi_sggev(A_in, B_in, ALPHAR, ALPHAI, BETA, info=info_mfi)
        call assert(info_mfi == 0 .and. any(abs(BETA) < sqrt(epsilon(1.0_wp))), &
            "singular B not handled by mfi_sggev")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dggev_gpu
    use f77_lapack, only: dggev, f77_ggev
    use mfi_blas
    use mfi_lapack, only: mfi_ggev, mfi_dggev

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    real(REAL64) :: A(N,N), A_in(N,N), B(N,N), B_in(N,N)
    real(REAL64) :: VL(N,N), VL_rf(N,N), VR(N,N), VR_rf(N,N)
    real(REAL64) :: ALPHAR(N), ALPHAR_rf(N), ALPHAI(N), ALPHAI_rf(N), BETA(N), BETA_rf(N)
    real(REAL64), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    ! General pencils (A, B) with B nonsingular
    A = reshape([1.0_wp, 0.0_wp, 1.0_wp, &
                 2.0_wp, 3.0_wp, 0.0_wp, &
                 0.0_wp, 1.0_wp, 2.0_wp], [N,N])
    B = reshape([2.0_wp, 1.0_wp, 0.0_wp, &
                 0.0_wp, 1.0_wp, 1.0_wp, &
                 1.0_wp, 0.0_wp, 3.0_wp], [N,N])

    ! Test f77 interface (all eigenvectors) - workspace query and actual call
    A_in = A
    B_in = B
    allocate(work(1))
    lwork = -1
    call dggev('V', 'V', N, A_in, N, B_in, N, ALPHAR_rf, ALPHAI_rf, BETA_rf, VL_rf, N, VR_rf, N, work, lwork, info)
    call assert(info == 0, "workspace query failed for dggev")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    B_in = B
    call dggev('V', 'V', N, A_in, N, B_in, N, ALPHAR_rf, ALPHAI_rf, BETA_rf, VL_rf, N, VR_rf, N, work, lwork, info)
    info_rf = info
    deallocate(work)
    call assert(info_rf == 0, "f77 dggev failed")

    ! Test mfi interface (eigenvalues only)
    A_in = A
    B_in = B
    ALPHAR = 0.0_wp
    ALPHAI = 0.0_wp
    BETA = 0.0_wp
    call mfi_dggev(A_in, B_in, ALPHAR, ALPHAI, BETA, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(ALPHAR - ALPHAR_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(ALPHAI - ALPHAI_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(BETA - BETA_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dggev")

    ! Test mfi interface (with left and right eigenvectors)
    A_in = A
    B_in = B
    ALPHAR = 0.0_wp
    ALPHAI = 0.0_wp
    BETA = 0.0_wp
    VL = 0.0_wp
    VR = 0.0_wp
    call mfi_ggev(A_in, B_in, ALPHAR, ALPHAI, BETA, VL, VR, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(ALPHAR - ALPHAR_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(ALPHAI - ALPHAI_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(BETA - BETA_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(VL - VL_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(VR - VR_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_ggev")

    ! Undersized eigenvector buffer must be rejected
    block
        real(REAL64) :: VL_bad(1,1)
        VL_bad = 0.0_wp
        A_in = A
        B_in = B
        call mfi_dggev(A_in, B_in, ALPHAR, ALPHAI, BETA, VL_bad, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A) .and. all(B_in == B), &
            "undersized vl not rejected by mfi_dggev")
    end block

    ! JOBVL and JOBVR are independent
    A_in = A
    B_in = B
    VL = 0.0_wp
    call mfi_dggev(A_in, B_in, ALPHAR, ALPHAI, BETA, VL, info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(VL - VL_rf) < sqrt(epsilon(1.0_wp))), &
        "VL-only results differ for mfi_dggev")
    A_in = A
    B_in = B
    VR = 0.0_wp
    call mfi_dggev(A_in, B_in, ALPHAR, ALPHAI, BETA, vr=VR, info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(VR - VR_rf) < sqrt(epsilon(1.0_wp))), &
        "VR-only results differ for mfi_dggev")

    ! The leading dimension comes from the array
    block
        real(REAL64) :: VL_big(N+1,N)
        A_in = A
        B_in = B
        VL_big = 0.0_wp
        call mfi_dggev(A_in, B_in, ALPHAR, ALPHAI, BETA, VL_big, info=info_mfi)
        call assert(info_mfi == 0 .and. all(abs(VL_big(1:N,:) - VL_rf) < sqrt(epsilon(1.0_wp))) .and. &
            all(VL_big(N+1,:) == 0.0_wp), "leading dimension mishandled by mfi_dggev")
    end block

    ! n=0 is a valid empty problem
    block
        real(REAL64) :: A0(0,0), B0(0,0)
        integer :: info0
        real(REAL64) :: AR0(0), AI0(0), BE0(0)
        call mfi_dggev(A0, B0, AR0, AI0, BE0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_dggev")
    end block

    ! A with fewer than n rows must be rejected
    block
        real(REAL64) :: A_bad(N-1,N)
        A_bad = 1.0_wp
        B_in = B
        call mfi_dggev(A_bad, B_in, ALPHAR, ALPHAI, BETA, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_bad == 1.0_wp) .and. all(B_in == B), &
            "short a not rejected by mfi_dggev")
    end block

    ! Short eigenvalue buffer must be rejected
    block
        real(REAL64) :: AR_short(1), AI_full(N), BE_full(N)
        AR_short = 0.0_wp
        AI_full = 0.0_wp
        BE_full = 0.0_wp
        A_in = A
        B_in = B
        call mfi_dggev(A_in, B_in, AR_short, AI_full, BE_full, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A) .and. all(B_in == B), &
            "short eigenvalues not rejected by mfi_dggev")
    end block

    ! n=1 scalar edge
    block
        real(REAL64) :: A1(1,1), B1(1,1)
        integer :: info1
        real(REAL64) :: AR1(1), AI1(1), BE1(1)
        A1 = 2.0_wp
        B1 = 1.0_wp
        call mfi_dggev(A1, B1, AR1, AI1, BE1, info=info1)
        call assert(info1 == 0, "n=1 should succeed for mfi_dggev")
    end block

    ! A singular B yields infinite eigenvalues (beta = 0)
    block
        real(REAL64) :: B_sing(N,N)
        B_sing = B
        B_sing(N,:) = B_sing(1,:)
        A_in = A
        B_in = B_sing
        ALPHAR = 0.0_wp
        ALPHAI = 0.0_wp
        BETA = 0.0_wp
        call mfi_dggev(A_in, B_in, ALPHAR, ALPHAI, BETA, info=info_mfi)
        call assert(info_mfi == 0 .and. any(abs(BETA) < sqrt(epsilon(1.0_wp))), &
            "singular B not handled by mfi_dggev")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_cggev_gpu
    use f77_lapack, only: cggev, f77_ggev
    use mfi_blas
    use mfi_lapack, only: mfi_ggev, mfi_cggev

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    complex(REAL32) :: A(N,N), A_in(N,N), B(N,N), B_in(N,N)
    complex(REAL32) :: VL(N,N), VL_rf(N,N), VR(N,N), VR_rf(N,N)
    complex(REAL32) :: ALPHA(N), ALPHA_rf(N), BETA(N), BETA_rf(N)
    real(REAL32), allocatable :: rwork(:)
    complex(REAL32), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    ! General pencils (A, B) with B nonsingular
    A = reshape([1.0_wp, 0.0_wp, 1.0_wp, &
                 2.0_wp, 3.0_wp, 0.0_wp, &
                 0.0_wp, 1.0_wp, 2.0_wp], [N,N])
    B = reshape([2.0_wp, 1.0_wp, 0.0_wp, &
                 0.0_wp, 1.0_wp, 1.0_wp, &
                 1.0_wp, 0.0_wp, 3.0_wp], [N,N])

    ! Test f77 interface (all eigenvectors) - workspace query and actual call
    A_in = A
    B_in = B
    allocate(rwork(8*N))
    allocate(work(1))
    lwork = -1
    call cggev('V', 'V', N, A_in, N, B_in, N, ALPHA_rf, BETA_rf, VL_rf, N, VR_rf, N, work, lwork, rwork, info)
    call assert(info == 0, "workspace query failed for cggev")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    B_in = B
    call cggev('V', 'V', N, A_in, N, B_in, N, ALPHA_rf, BETA_rf, VL_rf, N, VR_rf, N, work, lwork, rwork, info)
    info_rf = info
    deallocate(work)
    deallocate(rwork)
    call assert(info_rf == 0, "f77 cggev failed")

    ! Test mfi interface (eigenvalues only)
    A_in = A
    B_in = B
    ALPHA = 0.0_wp
    BETA = 0.0_wp
    call mfi_cggev(A_in, B_in, ALPHA, BETA, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(ALPHA - ALPHA_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(BETA - BETA_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_cggev")

    ! Test mfi interface (with left and right eigenvectors)
    A_in = A
    B_in = B
    ALPHA = 0.0_wp
    BETA = 0.0_wp
    VL = 0.0_wp
    VR = 0.0_wp
    call mfi_ggev(A_in, B_in, ALPHA, BETA, VL, VR, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(ALPHA - ALPHA_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(BETA - BETA_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(VL - VL_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(VR - VR_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_ggev")

    ! Undersized eigenvector buffer must be rejected
    block
        complex(REAL32) :: VL_bad(1,1)
        VL_bad = 0.0_wp
        A_in = A
        B_in = B
        call mfi_cggev(A_in, B_in, ALPHA, BETA, VL_bad, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A) .and. all(B_in == B), &
            "undersized vl not rejected by mfi_cggev")
    end block

    ! JOBVL and JOBVR are independent
    A_in = A
    B_in = B
    VL = 0.0_wp
    call mfi_cggev(A_in, B_in, ALPHA, BETA, VL, info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(VL - VL_rf) < sqrt(epsilon(1.0_wp))), &
        "VL-only results differ for mfi_cggev")
    A_in = A
    B_in = B
    VR = 0.0_wp
    call mfi_cggev(A_in, B_in, ALPHA, BETA, vr=VR, info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(VR - VR_rf) < sqrt(epsilon(1.0_wp))), &
        "VR-only results differ for mfi_cggev")

    ! The leading dimension comes from the array
    block
        complex(REAL32) :: VL_big(N+1,N)
        A_in = A
        B_in = B
        VL_big = 0.0_wp
        call mfi_cggev(A_in, B_in, ALPHA, BETA, VL_big, info=info_mfi)
        call assert(info_mfi == 0 .and. all(abs(VL_big(1:N,:) - VL_rf) < sqrt(epsilon(1.0_wp))) .and. &
            all(VL_big(N+1,:) == 0.0_wp), "leading dimension mishandled by mfi_cggev")
    end block

    ! n=0 is a valid empty problem
    block
        complex(REAL32) :: A0(0,0), B0(0,0)
        integer :: info0
        complex(REAL32) :: ALPHA0(0), BETA0(0)
        call mfi_cggev(A0, B0, ALPHA0, BETA0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_cggev")
    end block

    ! A with fewer than n rows must be rejected
    block
        complex(REAL32) :: A_bad(N-1,N)
        A_bad = 1.0_wp
        B_in = B
        call mfi_cggev(A_bad, B_in, ALPHA, BETA, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_bad == 1.0_wp) .and. all(B_in == B), &
            "short a not rejected by mfi_cggev")
    end block

    ! Short eigenvalue buffer must be rejected
    block
        complex(REAL32) :: ALPHA_short(1), BETA_full(N)
        ALPHA_short = 0.0_wp
        BETA_full = 0.0_wp
        A_in = A
        B_in = B
        call mfi_cggev(A_in, B_in, ALPHA_short, BETA_full, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A) .and. all(B_in == B), &
            "short eigenvalues not rejected by mfi_cggev")
    end block

    ! n=1 scalar edge
    block
        complex(REAL32) :: A1(1,1), B1(1,1)
        integer :: info1
        complex(REAL32) :: ALPHA1(1), BETA1(1)
        A1 = 2.0_wp
        B1 = 1.0_wp
        call mfi_cggev(A1, B1, ALPHA1, BETA1, info=info1)
        call assert(info1 == 0, "n=1 should succeed for mfi_cggev")
    end block

    ! A singular B yields infinite eigenvalues (beta = 0)
    block
        complex(REAL32) :: B_sing(N,N)
        B_sing = B
        B_sing(N,:) = B_sing(1,:)
        A_in = A
        B_in = B_sing
        ALPHA = 0.0_wp
        BETA = 0.0_wp
        call mfi_cggev(A_in, B_in, ALPHA, BETA, info=info_mfi)
        call assert(info_mfi == 0 .and. any(abs(BETA) < sqrt(epsilon(1.0_wp))), &
            "singular B not handled by mfi_cggev")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zggev_gpu
    use f77_lapack, only: zggev, f77_ggev
    use mfi_blas
    use mfi_lapack, only: mfi_ggev, mfi_zggev

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    complex(REAL64) :: A(N,N), A_in(N,N), B(N,N), B_in(N,N)
    complex(REAL64) :: VL(N,N), VL_rf(N,N), VR(N,N), VR_rf(N,N)
    complex(REAL64) :: ALPHA(N), ALPHA_rf(N), BETA(N), BETA_rf(N)
    real(REAL64), allocatable :: rwork(:)
    complex(REAL64), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    ! General pencils (A, B) with B nonsingular
    A = reshape([1.0_wp, 0.0_wp, 1.0_wp, &
                 2.0_wp, 3.0_wp, 0.0_wp, &
                 0.0_wp, 1.0_wp, 2.0_wp], [N,N])
    B = reshape([2.0_wp, 1.0_wp, 0.0_wp, &
                 0.0_wp, 1.0_wp, 1.0_wp, &
                 1.0_wp, 0.0_wp, 3.0_wp], [N,N])

    ! Test f77 interface (all eigenvectors) - workspace query and actual call
    A_in = A
    B_in = B
    allocate(rwork(8*N))
    allocate(work(1))
    lwork = -1
    call zggev('V', 'V', N, A_in, N, B_in, N, ALPHA_rf, BETA_rf, VL_rf, N, VR_rf, N, work, lwork, rwork, info)
    call assert(info == 0, "workspace query failed for zggev")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    B_in = B
    call zggev('V', 'V', N, A_in, N, B_in, N, ALPHA_rf, BETA_rf, VL_rf, N, VR_rf, N, work, lwork, rwork, info)
    info_rf = info
    deallocate(work)
    deallocate(rwork)
    call assert(info_rf == 0, "f77 zggev failed")

    ! Test mfi interface (eigenvalues only)
    A_in = A
    B_in = B
    ALPHA = 0.0_wp
    BETA = 0.0_wp
    call mfi_zggev(A_in, B_in, ALPHA, BETA, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(ALPHA - ALPHA_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(BETA - BETA_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_zggev")

    ! Test mfi interface (with left and right eigenvectors)
    A_in = A
    B_in = B
    ALPHA = 0.0_wp
    BETA = 0.0_wp
    VL = 0.0_wp
    VR = 0.0_wp
    call mfi_ggev(A_in, B_in, ALPHA, BETA, VL, VR, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(ALPHA - ALPHA_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(BETA - BETA_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(VL - VL_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(VR - VR_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_ggev")

    ! Undersized eigenvector buffer must be rejected
    block
        complex(REAL64) :: VL_bad(1,1)
        VL_bad = 0.0_wp
        A_in = A
        B_in = B
        call mfi_zggev(A_in, B_in, ALPHA, BETA, VL_bad, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A) .and. all(B_in == B), &
            "undersized vl not rejected by mfi_zggev")
    end block

    ! JOBVL and JOBVR are independent
    A_in = A
    B_in = B
    VL = 0.0_wp
    call mfi_zggev(A_in, B_in, ALPHA, BETA, VL, info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(VL - VL_rf) < sqrt(epsilon(1.0_wp))), &
        "VL-only results differ for mfi_zggev")
    A_in = A
    B_in = B
    VR = 0.0_wp
    call mfi_zggev(A_in, B_in, ALPHA, BETA, vr=VR, info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(VR - VR_rf) < sqrt(epsilon(1.0_wp))), &
        "VR-only results differ for mfi_zggev")

    ! The leading dimension comes from the array
    block
        complex(REAL64) :: VL_big(N+1,N)
        A_in = A
        B_in = B
        VL_big = 0.0_wp
        call mfi_zggev(A_in, B_in, ALPHA, BETA, VL_big, info=info_mfi)
        call assert(info_mfi == 0 .and. all(abs(VL_big(1:N,:) - VL_rf) < sqrt(epsilon(1.0_wp))) .and. &
            all(VL_big(N+1,:) == 0.0_wp), "leading dimension mishandled by mfi_zggev")
    end block

    ! n=0 is a valid empty problem
    block
        complex(REAL64) :: A0(0,0), B0(0,0)
        integer :: info0
        complex(REAL64) :: ALPHA0(0), BETA0(0)
        call mfi_zggev(A0, B0, ALPHA0, BETA0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_zggev")
    end block

    ! A with fewer than n rows must be rejected
    block
        complex(REAL64) :: A_bad(N-1,N)
        A_bad = 1.0_wp
        B_in = B
        call mfi_zggev(A_bad, B_in, ALPHA, BETA, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_bad == 1.0_wp) .and. all(B_in == B), &
            "short a not rejected by mfi_zggev")
    end block

    ! Short eigenvalue buffer must be rejected
    block
        complex(REAL64) :: ALPHA_short(1), BETA_full(N)
        ALPHA_short = 0.0_wp
        BETA_full = 0.0_wp
        A_in = A
        B_in = B
        call mfi_zggev(A_in, B_in, ALPHA_short, BETA_full, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A) .and. all(B_in == B), &
            "short eigenvalues not rejected by mfi_zggev")
    end block

    ! n=1 scalar edge
    block
        complex(REAL64) :: A1(1,1), B1(1,1)
        integer :: info1
        complex(REAL64) :: ALPHA1(1), BETA1(1)
        A1 = 2.0_wp
        B1 = 1.0_wp
        call mfi_zggev(A1, B1, ALPHA1, BETA1, info=info1)
        call assert(info1 == 0, "n=1 should succeed for mfi_zggev")
    end block

    ! A singular B yields infinite eigenvalues (beta = 0)
    block
        complex(REAL64) :: B_sing(N,N)
        B_sing = B
        B_sing(N,:) = B_sing(1,:)
        A_in = A
        B_in = B_sing
        ALPHA = 0.0_wp
        BETA = 0.0_wp
        call mfi_zggev(A_in, B_in, ALPHA, BETA, info=info_mfi)
        call assert(info_mfi == 0 .and. any(abs(BETA) < sqrt(epsilon(1.0_wp))), &
            "singular B not handled by mfi_zggev")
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


