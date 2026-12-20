  program test_tgevc_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: stgevc, dtgevc, ctgevc, ztgevc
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
 call test_stgevc_gpu 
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
        "testing [31ms[0m mfi_tgevc ([32mGPU[0m) against [31mstgevc[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dtgevc_gpu 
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
        "testing [32md[0m mfi_tgevc ([32mGPU[0m) against [32mdtgevc[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ctgevc_gpu 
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
        "testing [34mc[0m mfi_tgevc ([32mGPU[0m) against [34mctgevc[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ztgevc_gpu 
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
        "testing [33mz[0m mfi_tgevc ([32mGPU[0m) against [33mztgevc[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_stgevc_gpu
    use f77_lapack, only: stgevc
    use mfi_blas
    use mfi_lapack, only: mfi_tgevc

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    real(REAL32) :: S(N,N), P(N,N), S0(N,N), P0(N,N)
    real(REAL32) :: VL(N,N), VL_rf(N,N), VR(N,N), VR_rf(N,N)
    real(REAL32) :: work_rf(6*N)
    logical :: SEL(N)
    real(REAL32) :: tol
    integer :: info, info_rf, info_mfi, M_rf, M_mfi, i

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    S = 0.0_wp
    S(1,1) = 1.0_wp
    S(1,2) = 2.0_wp
    S(1,3) = 0.5_wp
    S(1,4) = -1.0_wp
    S(2,2) = 2.0_wp
    S(2,3) = 1.0_wp
    S(2,4) = 0.25_wp
    S(3,3) = 2.0_wp
    S(3,4) = 0.75_wp
    S(4,4) = -1.5_wp
    P = 0.0_wp
    P(1,1) = 1.0_wp
    P(1,2) = 0.5_wp
    P(1,3) = -0.25_wp
    P(1,4) = 0.75_wp
    P(2,2) = 2.0_wp
    P(2,3) = 0.5_wp
    P(2,4) = 0.25_wp
    P(3,3) = 1.5_wp
    P(3,4) = -0.5_wp
    P(4,4) = 0.5_wp
    S(3,2) = -1.0_wp
    ! Canonical form for a 2x2 block: equal diagonal entries in S and P,
    ! and no superdiagonal entry of P inside the block
    P(2,3) = 0.0_wp
    P(3,3) = P(2,2)
    S0 = S
    P0 = P

    ! Reference: all left and right eigenvectors
    VL_rf = 0.0_wp
    VR_rf = 0.0_wp
    do i = 1, N
        VL_rf(i,i) = 1.0_wp
        VR_rf(i,i) = 1.0_wp
    end do
    SEL = .true.
    call stgevc('B', 'A', SEL, N, S, N, P, N, VL_rf, N, VR_rf, N, N, M_rf, work_rf, info)
    info_rf = info
    call assert(info_rf == 0 .and. M_rf == N, "f77 stgevc failed")

    ! mfi: same call (side derived as 'B', howmny 'A')
    VL = 0.0_wp
    VR = 0.0_wp
    do i = 1, N
        VL(i,i) = 1.0_wp
        VR(i,i) = 1.0_wp
    end do
    call mfi_tgevc(S, P, vl=VL, vr=VR, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(VL - VL_rf) <= tol * max(1.0_wp, maxval(abs(VL_rf)))) .and. &
        all(abs(VR - VR_rf) <= tol * max(1.0_wp, maxval(abs(VR_rf)))), &
        "different results for mfi_tgevc")

    ! Back-transform (howmny = 'B') with permutation matrices
    VL_rf = 0.0_wp
    VR_rf = 0.0_wp
    VL_rf(1,2) = 1.0_wp
    VL_rf(2,1) = 1.0_wp
    VL_rf(3,3) = 1.0_wp
    VL_rf(4,4) = 1.0_wp
    VR_rf = VL_rf
    call stgevc('B', 'B', SEL, N, S, N, P, N, VL_rf, N, VR_rf, N, N, M_rf, work_rf, info)
    call assert(info == 0, "f77 stgevc failed (howmny = 'B')")
    VL = 0.0_wp
    VR = 0.0_wp
    VL(1,2) = 1.0_wp
    VL(2,1) = 1.0_wp
    VL(3,3) = 1.0_wp
    VL(4,4) = 1.0_wp
    VR = VL
    call mfi_tgevc(S, P, vl=VL, vr=VR, howmny='B', m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(VL - VL_rf) <= tol * max(1.0_wp, maxval(abs(VL_rf)))) .and. &
        all(abs(VR - VR_rf) <= tol * max(1.0_wp, maxval(abs(VR_rf)))), &
        "different results for mfi_tgevc (howmny = 'B')")

    ! Selected eigenvectors (howmny defaults to 'S' when select is present)
    SEL = [.false., .false., .true., .true.]
    VL_rf = 0.0_wp
    VR_rf = 0.0_wp
    do i = 1, N
        VL_rf(i,i) = 1.0_wp
        VR_rf(i,i) = 1.0_wp
    end do
    call stgevc('B', 'S', SEL, N, S, N, P, N, VL_rf, N, VR_rf, N, N, M_rf, work_rf, info)
    call assert(info == 0 .and. M_rf == 3, "f77 stgevc failed (selected)")
    SEL = [.false., .false., .true., .true.]
    VL = 0.0_wp
    VR = 0.0_wp
    do i = 1, N
        VL(i,i) = 1.0_wp
        VR(i,i) = 1.0_wp
    end do
    call mfi_tgevc(S, P, vl=VL, vr=VR, select=SEL, m=M_mfi, info=info_mfi)
    call assert(all(SEL .eqv. [.false., .false., .true., .true.]), &
        "select modified by mfi_tgevc")
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(VL(:,1:M_rf) - VL_rf(:,1:M_rf)) <= tol * max(1.0_wp, maxval(abs(VL_rf)))) .and. &
        all(abs(VR(:,1:M_rf) - VR_rf(:,1:M_rf)) <= tol * max(1.0_wp, maxval(abs(VR_rf)))), &
        "different results for mfi_tgevc (selected)")

    ! side = 'R' only
    VR_rf = 0.0_wp
    do i = 1, N
        VR_rf(i,i) = 1.0_wp
    end do
    call stgevc('R', 'A', SEL, N, S, N, P, N, VL_rf, N, VR_rf, N, N, M_rf, work_rf, info)
    call assert(info == 0 .and. M_rf == N, "f77 stgevc failed (side = 'R')")
    VR = 0.0_wp
    do i = 1, N
        VR(i,i) = 1.0_wp
    end do
    call mfi_tgevc(S, P, vr=VR, m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(VR - VR_rf) <= tol * max(1.0_wp, maxval(abs(VR_rf)))), &
        "different results for mfi_tgevc (side = 'R')")

    ! side = 'L' only
    VL_rf = 0.0_wp
    do i = 1, N
        VL_rf(i,i) = 1.0_wp
    end do
    call stgevc('L', 'A', SEL, N, S, N, P, N, VL_rf, N, VR_rf, N, N, M_rf, work_rf, info)
    call assert(info == 0 .and. M_rf == N, "f77 stgevc failed (side = 'L')")
    VL = 0.0_wp
    do i = 1, N
        VL(i,i) = 1.0_wp
    end do
    call mfi_tgevc(S, P, vl=VL, m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(VL - VL_rf) <= tol * max(1.0_wp, maxval(abs(VL_rf)))), &
        "different results for mfi_tgevc (side = 'L')")

    ! n = 0
    call mfi_tgevc(S(1:0,1:0), P(1:0,1:0), vl=VL(1:0,1:0), m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == 0, "n = 0 not handled by mfi_tgevc")

    ! Error paths
    M_mfi = -1
    call mfi_tgevc(S, P, m=M_mfi, info=info_mfi)
    call assert(info_mfi == -1001 .and. M_mfi == 0, "no vector array not rejected by mfi_tgevc")

    call mfi_tgevc(S, P, vr=VR, side='L', info=info_mfi)
    call assert(info_mfi == -1001, "side = 'L' without vl not rejected by mfi_tgevc")

    call mfi_tgevc(S, P, vl=VL, vr=VR, howmny='S', info=info_mfi)
    call assert(info_mfi == -1001, "howmny = 'S' without select not rejected by mfi_tgevc")

    call mfi_tgevc(S, P, vl=VL, vr=VR, select=SEL(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short select not rejected by mfi_tgevc")

    call mfi_tgevc(S(1:N-1,:), P, vl=VL, vr=VR, info=info_mfi)
    call assert(info_mfi == -1001, "short s not rejected by mfi_tgevc")

    call mfi_tgevc(S, P(1:N-1,:), vl=VL, vr=VR, info=info_mfi)
    call assert(info_mfi == -1001, "short p not rejected by mfi_tgevc")

    call mfi_tgevc(S, P, vl=VL(1:N-1,:), vr=VR, info=info_mfi)
    call assert(info_mfi == -1001, "short vl not rejected by mfi_tgevc")

    call assert(all(S == S0) .and. all(P == P0), "s or p modified by mfi_tgevc")

    call mfi_force_cpu()
end subroutine
subroutine test_dtgevc_gpu
    use f77_lapack, only: dtgevc
    use mfi_blas
    use mfi_lapack, only: mfi_tgevc

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    real(REAL64) :: S(N,N), P(N,N), S0(N,N), P0(N,N)
    real(REAL64) :: VL(N,N), VL_rf(N,N), VR(N,N), VR_rf(N,N)
    real(REAL64) :: work_rf(6*N)
    logical :: SEL(N)
    real(REAL64) :: tol
    integer :: info, info_rf, info_mfi, M_rf, M_mfi, i

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    S = 0.0_wp
    S(1,1) = 1.0_wp
    S(1,2) = 2.0_wp
    S(1,3) = 0.5_wp
    S(1,4) = -1.0_wp
    S(2,2) = 2.0_wp
    S(2,3) = 1.0_wp
    S(2,4) = 0.25_wp
    S(3,3) = 2.0_wp
    S(3,4) = 0.75_wp
    S(4,4) = -1.5_wp
    P = 0.0_wp
    P(1,1) = 1.0_wp
    P(1,2) = 0.5_wp
    P(1,3) = -0.25_wp
    P(1,4) = 0.75_wp
    P(2,2) = 2.0_wp
    P(2,3) = 0.5_wp
    P(2,4) = 0.25_wp
    P(3,3) = 1.5_wp
    P(3,4) = -0.5_wp
    P(4,4) = 0.5_wp
    S(3,2) = -1.0_wp
    ! Canonical form for a 2x2 block: equal diagonal entries in S and P,
    ! and no superdiagonal entry of P inside the block
    P(2,3) = 0.0_wp
    P(3,3) = P(2,2)
    S0 = S
    P0 = P

    ! Reference: all left and right eigenvectors
    VL_rf = 0.0_wp
    VR_rf = 0.0_wp
    do i = 1, N
        VL_rf(i,i) = 1.0_wp
        VR_rf(i,i) = 1.0_wp
    end do
    SEL = .true.
    call dtgevc('B', 'A', SEL, N, S, N, P, N, VL_rf, N, VR_rf, N, N, M_rf, work_rf, info)
    info_rf = info
    call assert(info_rf == 0 .and. M_rf == N, "f77 dtgevc failed")

    ! mfi: same call (side derived as 'B', howmny 'A')
    VL = 0.0_wp
    VR = 0.0_wp
    do i = 1, N
        VL(i,i) = 1.0_wp
        VR(i,i) = 1.0_wp
    end do
    call mfi_tgevc(S, P, vl=VL, vr=VR, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(VL - VL_rf) <= tol * max(1.0_wp, maxval(abs(VL_rf)))) .and. &
        all(abs(VR - VR_rf) <= tol * max(1.0_wp, maxval(abs(VR_rf)))), &
        "different results for mfi_tgevc")

    ! Back-transform (howmny = 'B') with permutation matrices
    VL_rf = 0.0_wp
    VR_rf = 0.0_wp
    VL_rf(1,2) = 1.0_wp
    VL_rf(2,1) = 1.0_wp
    VL_rf(3,3) = 1.0_wp
    VL_rf(4,4) = 1.0_wp
    VR_rf = VL_rf
    call dtgevc('B', 'B', SEL, N, S, N, P, N, VL_rf, N, VR_rf, N, N, M_rf, work_rf, info)
    call assert(info == 0, "f77 dtgevc failed (howmny = 'B')")
    VL = 0.0_wp
    VR = 0.0_wp
    VL(1,2) = 1.0_wp
    VL(2,1) = 1.0_wp
    VL(3,3) = 1.0_wp
    VL(4,4) = 1.0_wp
    VR = VL
    call mfi_tgevc(S, P, vl=VL, vr=VR, howmny='B', m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(VL - VL_rf) <= tol * max(1.0_wp, maxval(abs(VL_rf)))) .and. &
        all(abs(VR - VR_rf) <= tol * max(1.0_wp, maxval(abs(VR_rf)))), &
        "different results for mfi_tgevc (howmny = 'B')")

    ! Selected eigenvectors (howmny defaults to 'S' when select is present)
    SEL = [.false., .false., .true., .true.]
    VL_rf = 0.0_wp
    VR_rf = 0.0_wp
    do i = 1, N
        VL_rf(i,i) = 1.0_wp
        VR_rf(i,i) = 1.0_wp
    end do
    call dtgevc('B', 'S', SEL, N, S, N, P, N, VL_rf, N, VR_rf, N, N, M_rf, work_rf, info)
    call assert(info == 0 .and. M_rf == 3, "f77 dtgevc failed (selected)")
    SEL = [.false., .false., .true., .true.]
    VL = 0.0_wp
    VR = 0.0_wp
    do i = 1, N
        VL(i,i) = 1.0_wp
        VR(i,i) = 1.0_wp
    end do
    call mfi_tgevc(S, P, vl=VL, vr=VR, select=SEL, m=M_mfi, info=info_mfi)
    call assert(all(SEL .eqv. [.false., .false., .true., .true.]), &
        "select modified by mfi_tgevc")
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(VL(:,1:M_rf) - VL_rf(:,1:M_rf)) <= tol * max(1.0_wp, maxval(abs(VL_rf)))) .and. &
        all(abs(VR(:,1:M_rf) - VR_rf(:,1:M_rf)) <= tol * max(1.0_wp, maxval(abs(VR_rf)))), &
        "different results for mfi_tgevc (selected)")

    ! side = 'R' only
    VR_rf = 0.0_wp
    do i = 1, N
        VR_rf(i,i) = 1.0_wp
    end do
    call dtgevc('R', 'A', SEL, N, S, N, P, N, VL_rf, N, VR_rf, N, N, M_rf, work_rf, info)
    call assert(info == 0 .and. M_rf == N, "f77 dtgevc failed (side = 'R')")
    VR = 0.0_wp
    do i = 1, N
        VR(i,i) = 1.0_wp
    end do
    call mfi_tgevc(S, P, vr=VR, m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(VR - VR_rf) <= tol * max(1.0_wp, maxval(abs(VR_rf)))), &
        "different results for mfi_tgevc (side = 'R')")

    ! side = 'L' only
    VL_rf = 0.0_wp
    do i = 1, N
        VL_rf(i,i) = 1.0_wp
    end do
    call dtgevc('L', 'A', SEL, N, S, N, P, N, VL_rf, N, VR_rf, N, N, M_rf, work_rf, info)
    call assert(info == 0 .and. M_rf == N, "f77 dtgevc failed (side = 'L')")
    VL = 0.0_wp
    do i = 1, N
        VL(i,i) = 1.0_wp
    end do
    call mfi_tgevc(S, P, vl=VL, m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(VL - VL_rf) <= tol * max(1.0_wp, maxval(abs(VL_rf)))), &
        "different results for mfi_tgevc (side = 'L')")

    ! n = 0
    call mfi_tgevc(S(1:0,1:0), P(1:0,1:0), vl=VL(1:0,1:0), m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == 0, "n = 0 not handled by mfi_tgevc")

    ! Error paths
    M_mfi = -1
    call mfi_tgevc(S, P, m=M_mfi, info=info_mfi)
    call assert(info_mfi == -1001 .and. M_mfi == 0, "no vector array not rejected by mfi_tgevc")

    call mfi_tgevc(S, P, vr=VR, side='L', info=info_mfi)
    call assert(info_mfi == -1001, "side = 'L' without vl not rejected by mfi_tgevc")

    call mfi_tgevc(S, P, vl=VL, vr=VR, howmny='S', info=info_mfi)
    call assert(info_mfi == -1001, "howmny = 'S' without select not rejected by mfi_tgevc")

    call mfi_tgevc(S, P, vl=VL, vr=VR, select=SEL(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short select not rejected by mfi_tgevc")

    call mfi_tgevc(S(1:N-1,:), P, vl=VL, vr=VR, info=info_mfi)
    call assert(info_mfi == -1001, "short s not rejected by mfi_tgevc")

    call mfi_tgevc(S, P(1:N-1,:), vl=VL, vr=VR, info=info_mfi)
    call assert(info_mfi == -1001, "short p not rejected by mfi_tgevc")

    call mfi_tgevc(S, P, vl=VL(1:N-1,:), vr=VR, info=info_mfi)
    call assert(info_mfi == -1001, "short vl not rejected by mfi_tgevc")

    call assert(all(S == S0) .and. all(P == P0), "s or p modified by mfi_tgevc")

    call mfi_force_cpu()
end subroutine
subroutine test_ctgevc_gpu
    use f77_lapack, only: ctgevc
    use mfi_blas
    use mfi_lapack, only: mfi_tgevc

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    complex(REAL32) :: S(N,N), P(N,N), S0(N,N), P0(N,N)
    complex(REAL32) :: VL(N,N), VL_rf(N,N), VR(N,N), VR_rf(N,N)
    complex(REAL32) :: work_rf(6*N)
    real(REAL32) :: rwork_rf(2*N)
    logical :: SEL(N)
    real(REAL32) :: tol
    integer :: info, info_rf, info_mfi, M_rf, M_mfi, i

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    S = 0.0_wp
    S(1,1) = 1.0_wp
    S(1,2) = 2.0_wp
    S(1,3) = 0.5_wp
    S(1,4) = -1.0_wp
    S(2,2) = 2.0_wp
    S(2,3) = 1.0_wp
    S(2,4) = 0.25_wp
    S(3,3) = 2.0_wp
    S(3,4) = 0.75_wp
    S(4,4) = -1.5_wp
    P = 0.0_wp
    P(1,1) = 1.0_wp
    P(1,2) = 0.5_wp
    P(1,3) = -0.25_wp
    P(1,4) = 0.75_wp
    P(2,2) = 2.0_wp
    P(2,3) = 0.5_wp
    P(2,4) = 0.25_wp
    P(3,3) = 1.5_wp
    P(3,4) = -0.5_wp
    P(4,4) = 0.5_wp
    S(2,2) = cmplx(2.0_wp, 0.5_wp, wp)
    S(3,3) = cmplx(1.5_wp, -0.5_wp, wp)
    P(2,2) = 2.5_wp
    S(2,3) = cmplx(1.0_wp, 0.25_wp, wp)
    S0 = S
    P0 = P

    ! Reference: all left and right eigenvectors
    VL_rf = 0.0_wp
    VR_rf = 0.0_wp
    do i = 1, N
        VL_rf(i,i) = 1.0_wp
        VR_rf(i,i) = 1.0_wp
    end do
    SEL = .true.
    call ctgevc('B', 'A', SEL, N, S, N, P, N, VL_rf, N, VR_rf, N, N, M_rf, work_rf, rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0 .and. M_rf == N, "f77 ctgevc failed")

    ! mfi: same call (side derived as 'B', howmny 'A')
    VL = 0.0_wp
    VR = 0.0_wp
    do i = 1, N
        VL(i,i) = 1.0_wp
        VR(i,i) = 1.0_wp
    end do
    call mfi_tgevc(S, P, vl=VL, vr=VR, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(VL - VL_rf) <= tol * max(1.0_wp, maxval(abs(VL_rf)))) .and. &
        all(abs(VR - VR_rf) <= tol * max(1.0_wp, maxval(abs(VR_rf)))), &
        "different results for mfi_tgevc")

    ! Back-transform (howmny = 'B') with permutation matrices
    VL_rf = 0.0_wp
    VR_rf = 0.0_wp
    VL_rf(1,2) = 1.0_wp
    VL_rf(2,1) = 1.0_wp
    VL_rf(3,3) = 1.0_wp
    VL_rf(4,4) = 1.0_wp
    VR_rf = VL_rf
    call ctgevc('B', 'B', SEL, N, S, N, P, N, VL_rf, N, VR_rf, N, N, M_rf, work_rf, rwork_rf, info)
    call assert(info == 0, "f77 ctgevc failed (howmny = 'B')")
    VL = 0.0_wp
    VR = 0.0_wp
    VL(1,2) = 1.0_wp
    VL(2,1) = 1.0_wp
    VL(3,3) = 1.0_wp
    VL(4,4) = 1.0_wp
    VR = VL
    call mfi_tgevc(S, P, vl=VL, vr=VR, howmny='B', m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(VL - VL_rf) <= tol * max(1.0_wp, maxval(abs(VL_rf)))) .and. &
        all(abs(VR - VR_rf) <= tol * max(1.0_wp, maxval(abs(VR_rf)))), &
        "different results for mfi_tgevc (howmny = 'B')")

    ! Selected eigenvectors (howmny defaults to 'S' when select is present)
    SEL = [.false., .false., .true., .true.]
    VL_rf = 0.0_wp
    VR_rf = 0.0_wp
    do i = 1, N
        VL_rf(i,i) = 1.0_wp
        VR_rf(i,i) = 1.0_wp
    end do
    call ctgevc('B', 'S', SEL, N, S, N, P, N, VL_rf, N, VR_rf, N, N, M_rf, work_rf, rwork_rf, info)
    call assert(info == 0 .and. M_rf == 2, "f77 ctgevc failed (selected)")
    SEL = [.false., .false., .true., .true.]
    VL = 0.0_wp
    VR = 0.0_wp
    do i = 1, N
        VL(i,i) = 1.0_wp
        VR(i,i) = 1.0_wp
    end do
    call mfi_tgevc(S, P, vl=VL, vr=VR, select=SEL, m=M_mfi, info=info_mfi)
    call assert(all(SEL .eqv. [.false., .false., .true., .true.]), &
        "select modified by mfi_tgevc")
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(VL(:,1:M_rf) - VL_rf(:,1:M_rf)) <= tol * max(1.0_wp, maxval(abs(VL_rf)))) .and. &
        all(abs(VR(:,1:M_rf) - VR_rf(:,1:M_rf)) <= tol * max(1.0_wp, maxval(abs(VR_rf)))), &
        "different results for mfi_tgevc (selected)")

    ! side = 'R' only
    VR_rf = 0.0_wp
    do i = 1, N
        VR_rf(i,i) = 1.0_wp
    end do
    call ctgevc('R', 'A', SEL, N, S, N, P, N, VL_rf, N, VR_rf, N, N, M_rf, work_rf, rwork_rf, info)
    call assert(info == 0 .and. M_rf == N, "f77 ctgevc failed (side = 'R')")
    VR = 0.0_wp
    do i = 1, N
        VR(i,i) = 1.0_wp
    end do
    call mfi_tgevc(S, P, vr=VR, m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(VR - VR_rf) <= tol * max(1.0_wp, maxval(abs(VR_rf)))), &
        "different results for mfi_tgevc (side = 'R')")

    ! side = 'L' only
    VL_rf = 0.0_wp
    do i = 1, N
        VL_rf(i,i) = 1.0_wp
    end do
    call ctgevc('L', 'A', SEL, N, S, N, P, N, VL_rf, N, VR_rf, N, N, M_rf, work_rf, rwork_rf, info)
    call assert(info == 0 .and. M_rf == N, "f77 ctgevc failed (side = 'L')")
    VL = 0.0_wp
    do i = 1, N
        VL(i,i) = 1.0_wp
    end do
    call mfi_tgevc(S, P, vl=VL, m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(VL - VL_rf) <= tol * max(1.0_wp, maxval(abs(VL_rf)))), &
        "different results for mfi_tgevc (side = 'L')")

    ! n = 0
    call mfi_tgevc(S(1:0,1:0), P(1:0,1:0), vl=VL(1:0,1:0), m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == 0, "n = 0 not handled by mfi_tgevc")

    ! Error paths
    M_mfi = -1
    call mfi_tgevc(S, P, m=M_mfi, info=info_mfi)
    call assert(info_mfi == -1001 .and. M_mfi == 0, "no vector array not rejected by mfi_tgevc")

    call mfi_tgevc(S, P, vr=VR, side='L', info=info_mfi)
    call assert(info_mfi == -1001, "side = 'L' without vl not rejected by mfi_tgevc")

    call mfi_tgevc(S, P, vl=VL, vr=VR, howmny='S', info=info_mfi)
    call assert(info_mfi == -1001, "howmny = 'S' without select not rejected by mfi_tgevc")

    call mfi_tgevc(S, P, vl=VL, vr=VR, select=SEL(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short select not rejected by mfi_tgevc")

    call mfi_tgevc(S(1:N-1,:), P, vl=VL, vr=VR, info=info_mfi)
    call assert(info_mfi == -1001, "short s not rejected by mfi_tgevc")

    call mfi_tgevc(S, P(1:N-1,:), vl=VL, vr=VR, info=info_mfi)
    call assert(info_mfi == -1001, "short p not rejected by mfi_tgevc")

    call mfi_tgevc(S, P, vl=VL(1:N-1,:), vr=VR, info=info_mfi)
    call assert(info_mfi == -1001, "short vl not rejected by mfi_tgevc")

    call assert(all(S == S0) .and. all(P == P0), "s or p modified by mfi_tgevc")

    call mfi_force_cpu()
end subroutine
subroutine test_ztgevc_gpu
    use f77_lapack, only: ztgevc
    use mfi_blas
    use mfi_lapack, only: mfi_tgevc

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    complex(REAL64) :: S(N,N), P(N,N), S0(N,N), P0(N,N)
    complex(REAL64) :: VL(N,N), VL_rf(N,N), VR(N,N), VR_rf(N,N)
    complex(REAL64) :: work_rf(6*N)
    real(REAL64) :: rwork_rf(2*N)
    logical :: SEL(N)
    real(REAL64) :: tol
    integer :: info, info_rf, info_mfi, M_rf, M_mfi, i

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    S = 0.0_wp
    S(1,1) = 1.0_wp
    S(1,2) = 2.0_wp
    S(1,3) = 0.5_wp
    S(1,4) = -1.0_wp
    S(2,2) = 2.0_wp
    S(2,3) = 1.0_wp
    S(2,4) = 0.25_wp
    S(3,3) = 2.0_wp
    S(3,4) = 0.75_wp
    S(4,4) = -1.5_wp
    P = 0.0_wp
    P(1,1) = 1.0_wp
    P(1,2) = 0.5_wp
    P(1,3) = -0.25_wp
    P(1,4) = 0.75_wp
    P(2,2) = 2.0_wp
    P(2,3) = 0.5_wp
    P(2,4) = 0.25_wp
    P(3,3) = 1.5_wp
    P(3,4) = -0.5_wp
    P(4,4) = 0.5_wp
    S(2,2) = cmplx(2.0_wp, 0.5_wp, wp)
    S(3,3) = cmplx(1.5_wp, -0.5_wp, wp)
    P(2,2) = 2.5_wp
    S(2,3) = cmplx(1.0_wp, 0.25_wp, wp)
    S0 = S
    P0 = P

    ! Reference: all left and right eigenvectors
    VL_rf = 0.0_wp
    VR_rf = 0.0_wp
    do i = 1, N
        VL_rf(i,i) = 1.0_wp
        VR_rf(i,i) = 1.0_wp
    end do
    SEL = .true.
    call ztgevc('B', 'A', SEL, N, S, N, P, N, VL_rf, N, VR_rf, N, N, M_rf, work_rf, rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0 .and. M_rf == N, "f77 ztgevc failed")

    ! mfi: same call (side derived as 'B', howmny 'A')
    VL = 0.0_wp
    VR = 0.0_wp
    do i = 1, N
        VL(i,i) = 1.0_wp
        VR(i,i) = 1.0_wp
    end do
    call mfi_tgevc(S, P, vl=VL, vr=VR, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(VL - VL_rf) <= tol * max(1.0_wp, maxval(abs(VL_rf)))) .and. &
        all(abs(VR - VR_rf) <= tol * max(1.0_wp, maxval(abs(VR_rf)))), &
        "different results for mfi_tgevc")

    ! Back-transform (howmny = 'B') with permutation matrices
    VL_rf = 0.0_wp
    VR_rf = 0.0_wp
    VL_rf(1,2) = 1.0_wp
    VL_rf(2,1) = 1.0_wp
    VL_rf(3,3) = 1.0_wp
    VL_rf(4,4) = 1.0_wp
    VR_rf = VL_rf
    call ztgevc('B', 'B', SEL, N, S, N, P, N, VL_rf, N, VR_rf, N, N, M_rf, work_rf, rwork_rf, info)
    call assert(info == 0, "f77 ztgevc failed (howmny = 'B')")
    VL = 0.0_wp
    VR = 0.0_wp
    VL(1,2) = 1.0_wp
    VL(2,1) = 1.0_wp
    VL(3,3) = 1.0_wp
    VL(4,4) = 1.0_wp
    VR = VL
    call mfi_tgevc(S, P, vl=VL, vr=VR, howmny='B', m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(VL - VL_rf) <= tol * max(1.0_wp, maxval(abs(VL_rf)))) .and. &
        all(abs(VR - VR_rf) <= tol * max(1.0_wp, maxval(abs(VR_rf)))), &
        "different results for mfi_tgevc (howmny = 'B')")

    ! Selected eigenvectors (howmny defaults to 'S' when select is present)
    SEL = [.false., .false., .true., .true.]
    VL_rf = 0.0_wp
    VR_rf = 0.0_wp
    do i = 1, N
        VL_rf(i,i) = 1.0_wp
        VR_rf(i,i) = 1.0_wp
    end do
    call ztgevc('B', 'S', SEL, N, S, N, P, N, VL_rf, N, VR_rf, N, N, M_rf, work_rf, rwork_rf, info)
    call assert(info == 0 .and. M_rf == 2, "f77 ztgevc failed (selected)")
    SEL = [.false., .false., .true., .true.]
    VL = 0.0_wp
    VR = 0.0_wp
    do i = 1, N
        VL(i,i) = 1.0_wp
        VR(i,i) = 1.0_wp
    end do
    call mfi_tgevc(S, P, vl=VL, vr=VR, select=SEL, m=M_mfi, info=info_mfi)
    call assert(all(SEL .eqv. [.false., .false., .true., .true.]), &
        "select modified by mfi_tgevc")
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(VL(:,1:M_rf) - VL_rf(:,1:M_rf)) <= tol * max(1.0_wp, maxval(abs(VL_rf)))) .and. &
        all(abs(VR(:,1:M_rf) - VR_rf(:,1:M_rf)) <= tol * max(1.0_wp, maxval(abs(VR_rf)))), &
        "different results for mfi_tgevc (selected)")

    ! side = 'R' only
    VR_rf = 0.0_wp
    do i = 1, N
        VR_rf(i,i) = 1.0_wp
    end do
    call ztgevc('R', 'A', SEL, N, S, N, P, N, VL_rf, N, VR_rf, N, N, M_rf, work_rf, rwork_rf, info)
    call assert(info == 0 .and. M_rf == N, "f77 ztgevc failed (side = 'R')")
    VR = 0.0_wp
    do i = 1, N
        VR(i,i) = 1.0_wp
    end do
    call mfi_tgevc(S, P, vr=VR, m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(VR - VR_rf) <= tol * max(1.0_wp, maxval(abs(VR_rf)))), &
        "different results for mfi_tgevc (side = 'R')")

    ! side = 'L' only
    VL_rf = 0.0_wp
    do i = 1, N
        VL_rf(i,i) = 1.0_wp
    end do
    call ztgevc('L', 'A', SEL, N, S, N, P, N, VL_rf, N, VR_rf, N, N, M_rf, work_rf, rwork_rf, info)
    call assert(info == 0 .and. M_rf == N, "f77 ztgevc failed (side = 'L')")
    VL = 0.0_wp
    do i = 1, N
        VL(i,i) = 1.0_wp
    end do
    call mfi_tgevc(S, P, vl=VL, m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(VL - VL_rf) <= tol * max(1.0_wp, maxval(abs(VL_rf)))), &
        "different results for mfi_tgevc (side = 'L')")

    ! n = 0
    call mfi_tgevc(S(1:0,1:0), P(1:0,1:0), vl=VL(1:0,1:0), m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == 0, "n = 0 not handled by mfi_tgevc")

    ! Error paths
    M_mfi = -1
    call mfi_tgevc(S, P, m=M_mfi, info=info_mfi)
    call assert(info_mfi == -1001 .and. M_mfi == 0, "no vector array not rejected by mfi_tgevc")

    call mfi_tgevc(S, P, vr=VR, side='L', info=info_mfi)
    call assert(info_mfi == -1001, "side = 'L' without vl not rejected by mfi_tgevc")

    call mfi_tgevc(S, P, vl=VL, vr=VR, howmny='S', info=info_mfi)
    call assert(info_mfi == -1001, "howmny = 'S' without select not rejected by mfi_tgevc")

    call mfi_tgevc(S, P, vl=VL, vr=VR, select=SEL(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short select not rejected by mfi_tgevc")

    call mfi_tgevc(S(1:N-1,:), P, vl=VL, vr=VR, info=info_mfi)
    call assert(info_mfi == -1001, "short s not rejected by mfi_tgevc")

    call mfi_tgevc(S, P(1:N-1,:), vl=VL, vr=VR, info=info_mfi)
    call assert(info_mfi == -1001, "short p not rejected by mfi_tgevc")

    call mfi_tgevc(S, P, vl=VL(1:N-1,:), vr=VR, info=info_mfi)
    call assert(info_mfi == -1001, "short vl not rejected by mfi_tgevc")

    call assert(all(S == S0) .and. all(P == P0), "s or p modified by mfi_tgevc")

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


