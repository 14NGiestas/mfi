  program test_trevc_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: strevc, dtrevc, ctrevc, ztrevc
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
 call test_strevc_gpu 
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
        "testing [31ms[0m mfi_trevc ([32mGPU[0m) against [31mstrevc[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dtrevc_gpu 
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
        "testing [32md[0m mfi_trevc ([32mGPU[0m) against [32mdtrevc[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ctrevc_gpu 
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
        "testing [34mc[0m mfi_trevc ([32mGPU[0m) against [34mctrevc[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ztrevc_gpu 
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
        "testing [33mz[0m mfi_trevc ([32mGPU[0m) against [33mztrevc[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_strevc_gpu
    use f77_lapack, only: strevc
    use mfi_blas
    use mfi_lapack, only: mfi_trevc

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    real(REAL32) :: T(N,N)
    real(REAL32) :: VL(N,N), VL_rf(N,N), VR(N,N), VR_rf(N,N)
    real(REAL32) :: work_rf(3*N)
    real(REAL32) :: T0(N,N)
    logical :: SEL(N)
    real(REAL32) :: tol
    integer :: info, info_rf, info_mfi, M_rf, M_mfi, i

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Quasi-triangular T (one conjugate pair for real types)
    T = 0.0_wp
    T(1,1) = 1.0_wp
    T(1,2) = 2.0_wp
    T(1,3) = 0.5_wp
    T(1,4) = -1.0_wp
    T(2,2) = 2.0_wp
    T(2,3) = 1.0_wp
    T(2,4) = 0.25_wp
    T(3,3) = 2.0_wp
    T(3,4) = 0.75_wp
    T(4,4) = -1.5_wp
    T(3,2) = -1.0_wp

    T0 = T
    ! Reference: all left and right eigenvectors
    VL_rf = 0.0_wp
    VR_rf = 0.0_wp
    do i = 1, N
        VL_rf(i,i) = 1.0_wp
        VR_rf(i,i) = 1.0_wp
    end do
    SEL = .true.
    call strevc('B', 'A', SEL, N, T, N, VL_rf, N, VR_rf, N, N, M_rf, work_rf, info)
    info_rf = info
    call assert(info_rf == 0 .and. M_rf == N, "f77 strevc failed")

    ! mfi: same call (side derived as 'B', howmny 'A')
    VL = 0.0_wp
    VR = 0.0_wp
    do i = 1, N
        VL(i,i) = 1.0_wp
        VR(i,i) = 1.0_wp
    end do
    call mfi_trevc(T, vl=VL, vr=VR, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(VL - VL_rf) <= tol * max(1.0_wp, maxval(abs(VL_rf)))) .and. &
        all(abs(VR - VR_rf) <= tol * max(1.0_wp, maxval(abs(VR_rf)))), &
        "different results for mfi_trevc")

    ! Back-transform (howmny = 'B') with permutation Schur vectors
    VL_rf = 0.0_wp
    VR_rf = 0.0_wp
    VL_rf(1,2) = 1.0_wp
    VL_rf(2,1) = 1.0_wp
    VL_rf(3,3) = 1.0_wp
    VL_rf(4,4) = 1.0_wp
    VR_rf = VL_rf
    call strevc('B', 'B', SEL, N, T, N, VL_rf, N, VR_rf, N, N, M_rf, work_rf, info)
    call assert(info == 0, "f77 strevc failed (howmny = 'B')")
    VL = 0.0_wp
    VR = 0.0_wp
    VL(1,2) = 1.0_wp
    VL(2,1) = 1.0_wp
    VL(3,3) = 1.0_wp
    VL(4,4) = 1.0_wp
    VR = VL
    call mfi_trevc(T, vl=VL, vr=VR, howmny='B', m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(VL - VL_rf) <= tol * max(1.0_wp, maxval(abs(VL_rf)))) .and. &
        all(abs(VR - VR_rf) <= tol * max(1.0_wp, maxval(abs(VR_rf)))), &
        "different results for mfi_trevc (howmny = 'B')")

    ! Selected eigenvectors (howmny defaults to 'S' when select is present)
    SEL = [.false., .false., .true., .true.]
    VL_rf = 0.0_wp
    VR_rf = 0.0_wp
    do i = 1, N
        VL_rf(i,i) = 1.0_wp
        VR_rf(i,i) = 1.0_wp
    end do
    call strevc('B', 'S', SEL, N, T, N, VL_rf, N, VR_rf, N, N, M_rf, work_rf, info)
    call assert(info == 0 .and. M_rf == 3, "f77 strevc failed (selected)")
    ! STREVC may standardize SELECT for the 2x2 pair; reset before the mfi call
    SEL = [.false., .false., .true., .true.]
    VL = 0.0_wp
    VR = 0.0_wp
    do i = 1, N
        VL(i,i) = 1.0_wp
        VR(i,i) = 1.0_wp
    end do
    call mfi_trevc(T, vl=VL, vr=VR, select=SEL, m=M_mfi, info=info_mfi)
    call assert(all(SEL .eqv. [.false., .false., .true., .true.]), &
        "select modified by mfi_trevc")
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(VL(:,1:M_rf) - VL_rf(:,1:M_rf)) <= tol * max(1.0_wp, maxval(abs(VL_rf)))) .and. &
        all(abs(VR(:,1:M_rf) - VR_rf(:,1:M_rf)) <= tol * max(1.0_wp, maxval(abs(VR_rf)))), &
        "different results for mfi_trevc (selected)")

    ! side = 'R' only
    VR_rf = 0.0_wp
    do i = 1, N
        VR_rf(i,i) = 1.0_wp
    end do
    call strevc('R', 'A', SEL, N, T, N, VL_rf, N, VR_rf, N, N, M_rf, work_rf, info)
    call assert(info == 0 .and. M_rf == N, "f77 strevc failed (side = 'R')")
    VR = 0.0_wp
    do i = 1, N
        VR(i,i) = 1.0_wp
    end do
    call mfi_trevc(T, vr=VR, m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(VR - VR_rf) <= tol * max(1.0_wp, maxval(abs(VR_rf)))), &
        "different results for mfi_trevc (side = 'R')")

    ! n = 0
    call mfi_trevc(T(1:0,1:0), vl=VL(1:0,1:0), m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == 0, "n = 0 not handled by mfi_trevc")

    ! Error paths
    M_mfi = -1
    call mfi_trevc(T, m=M_mfi, info=info_mfi)
    call assert(info_mfi == -1001 .and. M_mfi == 0, "no vector array not rejected by mfi_trevc")

    call mfi_trevc(T, vr=VR, side='L', info=info_mfi)
    call assert(info_mfi == -1001, "side = 'L' without vl not rejected by mfi_trevc")

    call mfi_trevc(T, vl=VL, vr=VR, howmny='S', info=info_mfi)
    call assert(info_mfi == -1001, "howmny = 'S' without select not rejected by mfi_trevc")

    call mfi_trevc(T, vl=VL, vr=VR, select=SEL(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short select not rejected by mfi_trevc")

    call mfi_trevc(T(1:N-1,:), vl=VL, vr=VR, info=info_mfi)
    call assert(info_mfi == -1001, "short t not rejected by mfi_trevc")

    call mfi_trevc(T, vl=VL(1:N-1,:), vr=VR, info=info_mfi)
    call assert(info_mfi == -1001, "short vl not rejected by mfi_trevc")

    call assert(all(T == T0), "t modified by mfi_trevc")

    call mfi_force_cpu()
end subroutine
subroutine test_dtrevc_gpu
    use f77_lapack, only: dtrevc
    use mfi_blas
    use mfi_lapack, only: mfi_trevc

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    real(REAL64) :: T(N,N)
    real(REAL64) :: VL(N,N), VL_rf(N,N), VR(N,N), VR_rf(N,N)
    real(REAL64) :: work_rf(3*N)
    real(REAL64) :: T0(N,N)
    logical :: SEL(N)
    real(REAL64) :: tol
    integer :: info, info_rf, info_mfi, M_rf, M_mfi, i

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Quasi-triangular T (one conjugate pair for real types)
    T = 0.0_wp
    T(1,1) = 1.0_wp
    T(1,2) = 2.0_wp
    T(1,3) = 0.5_wp
    T(1,4) = -1.0_wp
    T(2,2) = 2.0_wp
    T(2,3) = 1.0_wp
    T(2,4) = 0.25_wp
    T(3,3) = 2.0_wp
    T(3,4) = 0.75_wp
    T(4,4) = -1.5_wp
    T(3,2) = -1.0_wp

    T0 = T
    ! Reference: all left and right eigenvectors
    VL_rf = 0.0_wp
    VR_rf = 0.0_wp
    do i = 1, N
        VL_rf(i,i) = 1.0_wp
        VR_rf(i,i) = 1.0_wp
    end do
    SEL = .true.
    call dtrevc('B', 'A', SEL, N, T, N, VL_rf, N, VR_rf, N, N, M_rf, work_rf, info)
    info_rf = info
    call assert(info_rf == 0 .and. M_rf == N, "f77 dtrevc failed")

    ! mfi: same call (side derived as 'B', howmny 'A')
    VL = 0.0_wp
    VR = 0.0_wp
    do i = 1, N
        VL(i,i) = 1.0_wp
        VR(i,i) = 1.0_wp
    end do
    call mfi_trevc(T, vl=VL, vr=VR, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(VL - VL_rf) <= tol * max(1.0_wp, maxval(abs(VL_rf)))) .and. &
        all(abs(VR - VR_rf) <= tol * max(1.0_wp, maxval(abs(VR_rf)))), &
        "different results for mfi_trevc")

    ! Back-transform (howmny = 'B') with permutation Schur vectors
    VL_rf = 0.0_wp
    VR_rf = 0.0_wp
    VL_rf(1,2) = 1.0_wp
    VL_rf(2,1) = 1.0_wp
    VL_rf(3,3) = 1.0_wp
    VL_rf(4,4) = 1.0_wp
    VR_rf = VL_rf
    call dtrevc('B', 'B', SEL, N, T, N, VL_rf, N, VR_rf, N, N, M_rf, work_rf, info)
    call assert(info == 0, "f77 dtrevc failed (howmny = 'B')")
    VL = 0.0_wp
    VR = 0.0_wp
    VL(1,2) = 1.0_wp
    VL(2,1) = 1.0_wp
    VL(3,3) = 1.0_wp
    VL(4,4) = 1.0_wp
    VR = VL
    call mfi_trevc(T, vl=VL, vr=VR, howmny='B', m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(VL - VL_rf) <= tol * max(1.0_wp, maxval(abs(VL_rf)))) .and. &
        all(abs(VR - VR_rf) <= tol * max(1.0_wp, maxval(abs(VR_rf)))), &
        "different results for mfi_trevc (howmny = 'B')")

    ! Selected eigenvectors (howmny defaults to 'S' when select is present)
    SEL = [.false., .false., .true., .true.]
    VL_rf = 0.0_wp
    VR_rf = 0.0_wp
    do i = 1, N
        VL_rf(i,i) = 1.0_wp
        VR_rf(i,i) = 1.0_wp
    end do
    call dtrevc('B', 'S', SEL, N, T, N, VL_rf, N, VR_rf, N, N, M_rf, work_rf, info)
    call assert(info == 0 .and. M_rf == 3, "f77 dtrevc failed (selected)")
    ! STREVC may standardize SELECT for the 2x2 pair; reset before the mfi call
    SEL = [.false., .false., .true., .true.]
    VL = 0.0_wp
    VR = 0.0_wp
    do i = 1, N
        VL(i,i) = 1.0_wp
        VR(i,i) = 1.0_wp
    end do
    call mfi_trevc(T, vl=VL, vr=VR, select=SEL, m=M_mfi, info=info_mfi)
    call assert(all(SEL .eqv. [.false., .false., .true., .true.]), &
        "select modified by mfi_trevc")
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(VL(:,1:M_rf) - VL_rf(:,1:M_rf)) <= tol * max(1.0_wp, maxval(abs(VL_rf)))) .and. &
        all(abs(VR(:,1:M_rf) - VR_rf(:,1:M_rf)) <= tol * max(1.0_wp, maxval(abs(VR_rf)))), &
        "different results for mfi_trevc (selected)")

    ! side = 'R' only
    VR_rf = 0.0_wp
    do i = 1, N
        VR_rf(i,i) = 1.0_wp
    end do
    call dtrevc('R', 'A', SEL, N, T, N, VL_rf, N, VR_rf, N, N, M_rf, work_rf, info)
    call assert(info == 0 .and. M_rf == N, "f77 dtrevc failed (side = 'R')")
    VR = 0.0_wp
    do i = 1, N
        VR(i,i) = 1.0_wp
    end do
    call mfi_trevc(T, vr=VR, m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(VR - VR_rf) <= tol * max(1.0_wp, maxval(abs(VR_rf)))), &
        "different results for mfi_trevc (side = 'R')")

    ! n = 0
    call mfi_trevc(T(1:0,1:0), vl=VL(1:0,1:0), m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == 0, "n = 0 not handled by mfi_trevc")

    ! Error paths
    M_mfi = -1
    call mfi_trevc(T, m=M_mfi, info=info_mfi)
    call assert(info_mfi == -1001 .and. M_mfi == 0, "no vector array not rejected by mfi_trevc")

    call mfi_trevc(T, vr=VR, side='L', info=info_mfi)
    call assert(info_mfi == -1001, "side = 'L' without vl not rejected by mfi_trevc")

    call mfi_trevc(T, vl=VL, vr=VR, howmny='S', info=info_mfi)
    call assert(info_mfi == -1001, "howmny = 'S' without select not rejected by mfi_trevc")

    call mfi_trevc(T, vl=VL, vr=VR, select=SEL(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short select not rejected by mfi_trevc")

    call mfi_trevc(T(1:N-1,:), vl=VL, vr=VR, info=info_mfi)
    call assert(info_mfi == -1001, "short t not rejected by mfi_trevc")

    call mfi_trevc(T, vl=VL(1:N-1,:), vr=VR, info=info_mfi)
    call assert(info_mfi == -1001, "short vl not rejected by mfi_trevc")

    call assert(all(T == T0), "t modified by mfi_trevc")

    call mfi_force_cpu()
end subroutine
subroutine test_ctrevc_gpu
    use f77_lapack, only: ctrevc
    use mfi_blas
    use mfi_lapack, only: mfi_trevc

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    complex(REAL32) :: T(N,N)
    complex(REAL32) :: VL(N,N), VL_rf(N,N), VR(N,N), VR_rf(N,N)
    complex(REAL32) :: work_rf(3*N)
    real(REAL32) :: rwork_rf(N)
    complex(REAL32) :: T0(N,N)
    logical :: SEL(N)
    real(REAL32) :: tol
    integer :: info, info_rf, info_mfi, M_rf, M_mfi, i

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Quasi-triangular T (one conjugate pair for real types)
    T = 0.0_wp
    T(1,1) = 1.0_wp
    T(1,2) = 2.0_wp
    T(1,3) = 0.5_wp
    T(1,4) = -1.0_wp
    T(2,2) = 2.0_wp
    T(2,3) = 1.0_wp
    T(2,4) = 0.25_wp
    T(3,3) = 2.0_wp
    T(3,4) = 0.75_wp
    T(4,4) = -1.5_wp
    T(2,2) = cmplx(2.0_wp, 0.5_wp, wp)
    T(3,3) = cmplx(1.5_wp, -0.5_wp, wp)

    T0 = T
    ! Reference: all left and right eigenvectors
    VL_rf = 0.0_wp
    VR_rf = 0.0_wp
    do i = 1, N
        VL_rf(i,i) = 1.0_wp
        VR_rf(i,i) = 1.0_wp
    end do
    SEL = .true.
    call ctrevc('B', 'A', SEL, N, T, N, VL_rf, N, VR_rf, N, N, M_rf, work_rf, rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0 .and. M_rf == N, "f77 ctrevc failed")

    ! mfi: same call (side derived as 'B', howmny 'A')
    VL = 0.0_wp
    VR = 0.0_wp
    do i = 1, N
        VL(i,i) = 1.0_wp
        VR(i,i) = 1.0_wp
    end do
    call mfi_trevc(T, vl=VL, vr=VR, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(VL - VL_rf) <= tol * max(1.0_wp, maxval(abs(VL_rf)))) .and. &
        all(abs(VR - VR_rf) <= tol * max(1.0_wp, maxval(abs(VR_rf)))), &
        "different results for mfi_trevc")

    ! Back-transform (howmny = 'B') with permutation Schur vectors
    VL_rf = 0.0_wp
    VR_rf = 0.0_wp
    VL_rf(1,2) = 1.0_wp
    VL_rf(2,1) = 1.0_wp
    VL_rf(3,3) = 1.0_wp
    VL_rf(4,4) = 1.0_wp
    VR_rf = VL_rf
    call ctrevc('B', 'B', SEL, N, T, N, VL_rf, N, VR_rf, N, N, M_rf, work_rf, rwork_rf, info)
    call assert(info == 0, "f77 ctrevc failed (howmny = 'B')")
    VL = 0.0_wp
    VR = 0.0_wp
    VL(1,2) = 1.0_wp
    VL(2,1) = 1.0_wp
    VL(3,3) = 1.0_wp
    VL(4,4) = 1.0_wp
    VR = VL
    call mfi_trevc(T, vl=VL, vr=VR, howmny='B', m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(VL - VL_rf) <= tol * max(1.0_wp, maxval(abs(VL_rf)))) .and. &
        all(abs(VR - VR_rf) <= tol * max(1.0_wp, maxval(abs(VR_rf)))), &
        "different results for mfi_trevc (howmny = 'B')")

    ! Selected eigenvectors (howmny defaults to 'S' when select is present)
    SEL = [.false., .false., .true., .true.]
    VL_rf = 0.0_wp
    VR_rf = 0.0_wp
    do i = 1, N
        VL_rf(i,i) = 1.0_wp
        VR_rf(i,i) = 1.0_wp
    end do
    call ctrevc('B', 'S', SEL, N, T, N, VL_rf, N, VR_rf, N, N, M_rf, work_rf, rwork_rf, info)
    call assert(info == 0 .and. M_rf == 2, "f77 ctrevc failed (selected)")
    ! STREVC may standardize SELECT for the 2x2 pair; reset before the mfi call
    SEL = [.false., .false., .true., .true.]
    VL = 0.0_wp
    VR = 0.0_wp
    do i = 1, N
        VL(i,i) = 1.0_wp
        VR(i,i) = 1.0_wp
    end do
    call mfi_trevc(T, vl=VL, vr=VR, select=SEL, m=M_mfi, info=info_mfi)
    call assert(all(SEL .eqv. [.false., .false., .true., .true.]), &
        "select modified by mfi_trevc")
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(VL(:,1:M_rf) - VL_rf(:,1:M_rf)) <= tol * max(1.0_wp, maxval(abs(VL_rf)))) .and. &
        all(abs(VR(:,1:M_rf) - VR_rf(:,1:M_rf)) <= tol * max(1.0_wp, maxval(abs(VR_rf)))), &
        "different results for mfi_trevc (selected)")

    ! side = 'R' only
    VR_rf = 0.0_wp
    do i = 1, N
        VR_rf(i,i) = 1.0_wp
    end do
    call ctrevc('R', 'A', SEL, N, T, N, VL_rf, N, VR_rf, N, N, M_rf, work_rf, rwork_rf, info)
    call assert(info == 0 .and. M_rf == N, "f77 ctrevc failed (side = 'R')")
    VR = 0.0_wp
    do i = 1, N
        VR(i,i) = 1.0_wp
    end do
    call mfi_trevc(T, vr=VR, m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(VR - VR_rf) <= tol * max(1.0_wp, maxval(abs(VR_rf)))), &
        "different results for mfi_trevc (side = 'R')")

    ! n = 0
    call mfi_trevc(T(1:0,1:0), vl=VL(1:0,1:0), m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == 0, "n = 0 not handled by mfi_trevc")

    ! Error paths
    M_mfi = -1
    call mfi_trevc(T, m=M_mfi, info=info_mfi)
    call assert(info_mfi == -1001 .and. M_mfi == 0, "no vector array not rejected by mfi_trevc")

    call mfi_trevc(T, vr=VR, side='L', info=info_mfi)
    call assert(info_mfi == -1001, "side = 'L' without vl not rejected by mfi_trevc")

    call mfi_trevc(T, vl=VL, vr=VR, howmny='S', info=info_mfi)
    call assert(info_mfi == -1001, "howmny = 'S' without select not rejected by mfi_trevc")

    call mfi_trevc(T, vl=VL, vr=VR, select=SEL(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short select not rejected by mfi_trevc")

    call mfi_trevc(T(1:N-1,:), vl=VL, vr=VR, info=info_mfi)
    call assert(info_mfi == -1001, "short t not rejected by mfi_trevc")

    call mfi_trevc(T, vl=VL(1:N-1,:), vr=VR, info=info_mfi)
    call assert(info_mfi == -1001, "short vl not rejected by mfi_trevc")

    call assert(all(T == T0), "t modified by mfi_trevc")

    call mfi_force_cpu()
end subroutine
subroutine test_ztrevc_gpu
    use f77_lapack, only: ztrevc
    use mfi_blas
    use mfi_lapack, only: mfi_trevc

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    complex(REAL64) :: T(N,N)
    complex(REAL64) :: VL(N,N), VL_rf(N,N), VR(N,N), VR_rf(N,N)
    complex(REAL64) :: work_rf(3*N)
    real(REAL64) :: rwork_rf(N)
    complex(REAL64) :: T0(N,N)
    logical :: SEL(N)
    real(REAL64) :: tol
    integer :: info, info_rf, info_mfi, M_rf, M_mfi, i

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Quasi-triangular T (one conjugate pair for real types)
    T = 0.0_wp
    T(1,1) = 1.0_wp
    T(1,2) = 2.0_wp
    T(1,3) = 0.5_wp
    T(1,4) = -1.0_wp
    T(2,2) = 2.0_wp
    T(2,3) = 1.0_wp
    T(2,4) = 0.25_wp
    T(3,3) = 2.0_wp
    T(3,4) = 0.75_wp
    T(4,4) = -1.5_wp
    T(2,2) = cmplx(2.0_wp, 0.5_wp, wp)
    T(3,3) = cmplx(1.5_wp, -0.5_wp, wp)

    T0 = T
    ! Reference: all left and right eigenvectors
    VL_rf = 0.0_wp
    VR_rf = 0.0_wp
    do i = 1, N
        VL_rf(i,i) = 1.0_wp
        VR_rf(i,i) = 1.0_wp
    end do
    SEL = .true.
    call ztrevc('B', 'A', SEL, N, T, N, VL_rf, N, VR_rf, N, N, M_rf, work_rf, rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0 .and. M_rf == N, "f77 ztrevc failed")

    ! mfi: same call (side derived as 'B', howmny 'A')
    VL = 0.0_wp
    VR = 0.0_wp
    do i = 1, N
        VL(i,i) = 1.0_wp
        VR(i,i) = 1.0_wp
    end do
    call mfi_trevc(T, vl=VL, vr=VR, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(VL - VL_rf) <= tol * max(1.0_wp, maxval(abs(VL_rf)))) .and. &
        all(abs(VR - VR_rf) <= tol * max(1.0_wp, maxval(abs(VR_rf)))), &
        "different results for mfi_trevc")

    ! Back-transform (howmny = 'B') with permutation Schur vectors
    VL_rf = 0.0_wp
    VR_rf = 0.0_wp
    VL_rf(1,2) = 1.0_wp
    VL_rf(2,1) = 1.0_wp
    VL_rf(3,3) = 1.0_wp
    VL_rf(4,4) = 1.0_wp
    VR_rf = VL_rf
    call ztrevc('B', 'B', SEL, N, T, N, VL_rf, N, VR_rf, N, N, M_rf, work_rf, rwork_rf, info)
    call assert(info == 0, "f77 ztrevc failed (howmny = 'B')")
    VL = 0.0_wp
    VR = 0.0_wp
    VL(1,2) = 1.0_wp
    VL(2,1) = 1.0_wp
    VL(3,3) = 1.0_wp
    VL(4,4) = 1.0_wp
    VR = VL
    call mfi_trevc(T, vl=VL, vr=VR, howmny='B', m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(VL - VL_rf) <= tol * max(1.0_wp, maxval(abs(VL_rf)))) .and. &
        all(abs(VR - VR_rf) <= tol * max(1.0_wp, maxval(abs(VR_rf)))), &
        "different results for mfi_trevc (howmny = 'B')")

    ! Selected eigenvectors (howmny defaults to 'S' when select is present)
    SEL = [.false., .false., .true., .true.]
    VL_rf = 0.0_wp
    VR_rf = 0.0_wp
    do i = 1, N
        VL_rf(i,i) = 1.0_wp
        VR_rf(i,i) = 1.0_wp
    end do
    call ztrevc('B', 'S', SEL, N, T, N, VL_rf, N, VR_rf, N, N, M_rf, work_rf, rwork_rf, info)
    call assert(info == 0 .and. M_rf == 2, "f77 ztrevc failed (selected)")
    ! STREVC may standardize SELECT for the 2x2 pair; reset before the mfi call
    SEL = [.false., .false., .true., .true.]
    VL = 0.0_wp
    VR = 0.0_wp
    do i = 1, N
        VL(i,i) = 1.0_wp
        VR(i,i) = 1.0_wp
    end do
    call mfi_trevc(T, vl=VL, vr=VR, select=SEL, m=M_mfi, info=info_mfi)
    call assert(all(SEL .eqv. [.false., .false., .true., .true.]), &
        "select modified by mfi_trevc")
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(VL(:,1:M_rf) - VL_rf(:,1:M_rf)) <= tol * max(1.0_wp, maxval(abs(VL_rf)))) .and. &
        all(abs(VR(:,1:M_rf) - VR_rf(:,1:M_rf)) <= tol * max(1.0_wp, maxval(abs(VR_rf)))), &
        "different results for mfi_trevc (selected)")

    ! side = 'R' only
    VR_rf = 0.0_wp
    do i = 1, N
        VR_rf(i,i) = 1.0_wp
    end do
    call ztrevc('R', 'A', SEL, N, T, N, VL_rf, N, VR_rf, N, N, M_rf, work_rf, rwork_rf, info)
    call assert(info == 0 .and. M_rf == N, "f77 ztrevc failed (side = 'R')")
    VR = 0.0_wp
    do i = 1, N
        VR(i,i) = 1.0_wp
    end do
    call mfi_trevc(T, vr=VR, m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(VR - VR_rf) <= tol * max(1.0_wp, maxval(abs(VR_rf)))), &
        "different results for mfi_trevc (side = 'R')")

    ! n = 0
    call mfi_trevc(T(1:0,1:0), vl=VL(1:0,1:0), m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == 0, "n = 0 not handled by mfi_trevc")

    ! Error paths
    M_mfi = -1
    call mfi_trevc(T, m=M_mfi, info=info_mfi)
    call assert(info_mfi == -1001 .and. M_mfi == 0, "no vector array not rejected by mfi_trevc")

    call mfi_trevc(T, vr=VR, side='L', info=info_mfi)
    call assert(info_mfi == -1001, "side = 'L' without vl not rejected by mfi_trevc")

    call mfi_trevc(T, vl=VL, vr=VR, howmny='S', info=info_mfi)
    call assert(info_mfi == -1001, "howmny = 'S' without select not rejected by mfi_trevc")

    call mfi_trevc(T, vl=VL, vr=VR, select=SEL(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short select not rejected by mfi_trevc")

    call mfi_trevc(T(1:N-1,:), vl=VL, vr=VR, info=info_mfi)
    call assert(info_mfi == -1001, "short t not rejected by mfi_trevc")

    call mfi_trevc(T, vl=VL(1:N-1,:), vr=VR, info=info_mfi)
    call assert(info_mfi == -1001, "short vl not rejected by mfi_trevc")

    call assert(all(T == T0), "t modified by mfi_trevc")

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


