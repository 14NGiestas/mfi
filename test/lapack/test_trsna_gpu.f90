  program test_trsna_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: strsna, dtrsna, ctrsna, ztrsna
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
 call test_strsna_gpu 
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
        "testing [31ms[0m mfi_trsna ([32mGPU[0m) against [31mstrsna[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dtrsna_gpu 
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
        "testing [32md[0m mfi_trsna ([32mGPU[0m) against [32mdtrsna[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ctrsna_gpu 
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
        "testing [34mc[0m mfi_trsna ([32mGPU[0m) against [34mctrsna[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ztrsna_gpu 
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
        "testing [33mz[0m mfi_trsna ([32mGPU[0m) against [33mztrsna[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_strsna_gpu
    use f77_lapack, only: strsna
    use mfi_blas
    use mfi_lapack, only: mfi_trsna, mfi_trevc

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, LDWORK = N
    real(REAL32) :: T(N,N)
    real(REAL32) :: VL(N,N), VR(N,N), VL0(N,N), VR0(N,N)
    real(REAL32) :: VL_big(N+1,N+1), VR_big(N+1,N+1)
    real(REAL32) :: S(N), S_rf(N), SEP(N), SEP_rf(N)
    real(REAL32) :: work_rf(LDWORK, N+6)
    integer :: iwork_rf(2*(N-1))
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

    ! Eigenvectors of T (needed by JOB = 'E'/'B')
    VL = 0.0_wp
    VR = 0.0_wp
    do i = 1, N
        VL(i,i) = 1.0_wp
        VR(i,i) = 1.0_wp
    end do
    call mfi_trevc(T, vl=VL, vr=VR, info=info)
    call assert(info == 0, "trevc failed")

    ! Reference: eigenvalues and eigenvectors
    SEL = .true.
    call strsna('B', 'A', SEL, N, T, N, VL, N, VR, N, S_rf, SEP_rf, N, M_rf, work_rf, LDWORK, &
                 iwork_rf, info)
    info_rf = info
    call assert(info_rf == 0 .and. M_rf == N, "f77 strsna failed")

    ! mfi: same call (job defaults to 'B')
    S = 0.0_wp
    SEP = 0.0_wp
    call mfi_trsna(T, S, SEP, vl=VL, vr=VR, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(S - S_rf) <= 10*tol*abs(S_rf)) .and. &
        all(abs(SEP - SEP_rf) <= 10*tol*max(abs(SEP_rf), epsilon(1.0_wp))), &
        "different results for mfi_trsna")

    ! mfi: default 'V' when no vectors are given
    S = -1.0_wp
    SEP = 0.0_wp
    call mfi_trsna(T, S, SEP, m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(SEP - SEP_rf) <= 10*tol*max(abs(SEP_rf), epsilon(1.0_wp))), &
        "different results for mfi_trsna (no vectors)")

    ! mfi: JOB = 'E' (eigenvalue condition numbers only)
    S = 0.0_wp
    SEP = -1.0_wp
    call mfi_trsna(T, S, SEP, job='E', vl=VL, vr=VR, m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(S - S_rf) <= 10*tol*abs(S_rf)) .and. all(SEP == 0.0_wp), &
        "different results for mfi_trsna (job = 'E')")

    ! mfi: larger vl/vr are accepted (only the first n x n entries are used)
    VL0 = VL
    VR0 = VR
    VL_big = 0.0_wp
    VR_big = 0.0_wp
    VL_big(1:N,1:N) = VL
    VR_big(1:N,1:N) = VR
    S = 0.0_wp
    SEP = 0.0_wp
    call mfi_trsna(T, S, SEP, vl=VL_big, vr=VR_big, m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(S - S_rf) <= 10*tol*abs(S_rf)) .and. &
        all(abs(SEP - SEP_rf) <= 10*tol*max(abs(SEP_rf), epsilon(1.0_wp))) .and. &
        all(VL == VL0) .and. all(VR == VR0), &
        "different results for mfi_trsna with larger vl/vr")

    ! mfi: JOB = 'V' (eigenvector condition numbers only, no eigenvectors)
    call strsna('V', 'A', SEL, N, T, N, VL, N, VR, N, S_rf, SEP_rf, N, M_rf, work_rf, LDWORK, &
                 iwork_rf, info)
    call assert(info == 0, "f77 strsna failed (job = 'V')")
    SEP = 0.0_wp
    call mfi_trsna(T, S, SEP, job='V', m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(SEP - SEP_rf) <= 10*tol*max(abs(SEP_rf), epsilon(1.0_wp))), &
        "different results for mfi_trsna (job = 'V')")

    ! mfi: selected eigenpairs
    SEL = [.false., .false., .true., .true.]
    call strsna('B', 'S', SEL, N, T, N, VL, N, VR, N, S_rf, SEP_rf, N, M_rf, work_rf, LDWORK, &
                 iwork_rf, info)
    call assert(info == 0, "f77 strsna failed (selected)")
    S = 0.0_wp
    SEP = 0.0_wp
    call mfi_trsna(T, S, SEP, vl=VL, vr=VR, select=SEL, m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(S(1:M_rf) - S_rf(1:M_rf)) <= 10*tol*abs(S_rf(1:M_rf))) .and. &
        all(abs(SEP(1:M_rf) - SEP_rf(1:M_rf)) <= 10*tol*max(abs(SEP_rf(1:M_rf)), epsilon(1.0_wp))), &
        "different results for mfi_trsna (selected)")

    ! Error paths
    call mfi_trsna(T, S(1:N-1), SEP, vl=VL, vr=VR, info=info_mfi)
    call assert(info_mfi == -1001, "short s not rejected by mfi_trsna")
    call mfi_trsna(T, S, SEP(1:N-1), vl=VL, vr=VR, info=info_mfi)
    call assert(info_mfi == -1001, "short sep not rejected by mfi_trsna")
    call mfi_trsna(T, S, SEP, job='E', info=info_mfi)
    call assert(info_mfi == -1001, "job = 'E' without vectors not rejected by mfi_trsna")
    call mfi_trsna(T, S, SEP, job='E', vl=VL, info=info_mfi)
    call assert(info_mfi == -1001, "job = 'E' without vr not rejected by mfi_trsna")
    call mfi_trsna(T, S, SEP, vl=VL(1:N-1,:), vr=VR, info=info_mfi)
    call assert(info_mfi == -1001, "short vl not rejected by mfi_trsna")
    call mfi_trsna(T, S, SEP, vl=VL, vr=VR, select=SEL(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short select not rejected by mfi_trsna")
    call mfi_trsna(T(1:N-1,:), S, SEP, info=info_mfi)
    call assert(info_mfi == -1001, "short t not rejected by mfi_trsna")

    call mfi_trsna(T(1:0,1:0), S(1:0), SEP(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_trsna")

    call mfi_force_cpu()
end subroutine
subroutine test_dtrsna_gpu
    use f77_lapack, only: dtrsna
    use mfi_blas
    use mfi_lapack, only: mfi_trsna, mfi_trevc

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, LDWORK = N
    real(REAL64) :: T(N,N)
    real(REAL64) :: VL(N,N), VR(N,N), VL0(N,N), VR0(N,N)
    real(REAL64) :: VL_big(N+1,N+1), VR_big(N+1,N+1)
    real(REAL64) :: S(N), S_rf(N), SEP(N), SEP_rf(N)
    real(REAL64) :: work_rf(LDWORK, N+6)
    integer :: iwork_rf(2*(N-1))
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

    ! Eigenvectors of T (needed by JOB = 'E'/'B')
    VL = 0.0_wp
    VR = 0.0_wp
    do i = 1, N
        VL(i,i) = 1.0_wp
        VR(i,i) = 1.0_wp
    end do
    call mfi_trevc(T, vl=VL, vr=VR, info=info)
    call assert(info == 0, "trevc failed")

    ! Reference: eigenvalues and eigenvectors
    SEL = .true.
    call dtrsna('B', 'A', SEL, N, T, N, VL, N, VR, N, S_rf, SEP_rf, N, M_rf, work_rf, LDWORK, &
                 iwork_rf, info)
    info_rf = info
    call assert(info_rf == 0 .and. M_rf == N, "f77 dtrsna failed")

    ! mfi: same call (job defaults to 'B')
    S = 0.0_wp
    SEP = 0.0_wp
    call mfi_trsna(T, S, SEP, vl=VL, vr=VR, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(S - S_rf) <= 10*tol*abs(S_rf)) .and. &
        all(abs(SEP - SEP_rf) <= 10*tol*max(abs(SEP_rf), epsilon(1.0_wp))), &
        "different results for mfi_trsna")

    ! mfi: default 'V' when no vectors are given
    S = -1.0_wp
    SEP = 0.0_wp
    call mfi_trsna(T, S, SEP, m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(SEP - SEP_rf) <= 10*tol*max(abs(SEP_rf), epsilon(1.0_wp))), &
        "different results for mfi_trsna (no vectors)")

    ! mfi: JOB = 'E' (eigenvalue condition numbers only)
    S = 0.0_wp
    SEP = -1.0_wp
    call mfi_trsna(T, S, SEP, job='E', vl=VL, vr=VR, m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(S - S_rf) <= 10*tol*abs(S_rf)) .and. all(SEP == 0.0_wp), &
        "different results for mfi_trsna (job = 'E')")

    ! mfi: larger vl/vr are accepted (only the first n x n entries are used)
    VL0 = VL
    VR0 = VR
    VL_big = 0.0_wp
    VR_big = 0.0_wp
    VL_big(1:N,1:N) = VL
    VR_big(1:N,1:N) = VR
    S = 0.0_wp
    SEP = 0.0_wp
    call mfi_trsna(T, S, SEP, vl=VL_big, vr=VR_big, m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(S - S_rf) <= 10*tol*abs(S_rf)) .and. &
        all(abs(SEP - SEP_rf) <= 10*tol*max(abs(SEP_rf), epsilon(1.0_wp))) .and. &
        all(VL == VL0) .and. all(VR == VR0), &
        "different results for mfi_trsna with larger vl/vr")

    ! mfi: JOB = 'V' (eigenvector condition numbers only, no eigenvectors)
    call dtrsna('V', 'A', SEL, N, T, N, VL, N, VR, N, S_rf, SEP_rf, N, M_rf, work_rf, LDWORK, &
                 iwork_rf, info)
    call assert(info == 0, "f77 dtrsna failed (job = 'V')")
    SEP = 0.0_wp
    call mfi_trsna(T, S, SEP, job='V', m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(SEP - SEP_rf) <= 10*tol*max(abs(SEP_rf), epsilon(1.0_wp))), &
        "different results for mfi_trsna (job = 'V')")

    ! mfi: selected eigenpairs
    SEL = [.false., .false., .true., .true.]
    call dtrsna('B', 'S', SEL, N, T, N, VL, N, VR, N, S_rf, SEP_rf, N, M_rf, work_rf, LDWORK, &
                 iwork_rf, info)
    call assert(info == 0, "f77 dtrsna failed (selected)")
    S = 0.0_wp
    SEP = 0.0_wp
    call mfi_trsna(T, S, SEP, vl=VL, vr=VR, select=SEL, m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(S(1:M_rf) - S_rf(1:M_rf)) <= 10*tol*abs(S_rf(1:M_rf))) .and. &
        all(abs(SEP(1:M_rf) - SEP_rf(1:M_rf)) <= 10*tol*max(abs(SEP_rf(1:M_rf)), epsilon(1.0_wp))), &
        "different results for mfi_trsna (selected)")

    ! Error paths
    call mfi_trsna(T, S(1:N-1), SEP, vl=VL, vr=VR, info=info_mfi)
    call assert(info_mfi == -1001, "short s not rejected by mfi_trsna")
    call mfi_trsna(T, S, SEP(1:N-1), vl=VL, vr=VR, info=info_mfi)
    call assert(info_mfi == -1001, "short sep not rejected by mfi_trsna")
    call mfi_trsna(T, S, SEP, job='E', info=info_mfi)
    call assert(info_mfi == -1001, "job = 'E' without vectors not rejected by mfi_trsna")
    call mfi_trsna(T, S, SEP, job='E', vl=VL, info=info_mfi)
    call assert(info_mfi == -1001, "job = 'E' without vr not rejected by mfi_trsna")
    call mfi_trsna(T, S, SEP, vl=VL(1:N-1,:), vr=VR, info=info_mfi)
    call assert(info_mfi == -1001, "short vl not rejected by mfi_trsna")
    call mfi_trsna(T, S, SEP, vl=VL, vr=VR, select=SEL(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short select not rejected by mfi_trsna")
    call mfi_trsna(T(1:N-1,:), S, SEP, info=info_mfi)
    call assert(info_mfi == -1001, "short t not rejected by mfi_trsna")

    call mfi_trsna(T(1:0,1:0), S(1:0), SEP(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_trsna")

    call mfi_force_cpu()
end subroutine
subroutine test_ctrsna_gpu
    use f77_lapack, only: ctrsna
    use mfi_blas
    use mfi_lapack, only: mfi_trsna, mfi_trevc

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, LDWORK = N
    complex(REAL32) :: T(N,N)
    complex(REAL32) :: VL(N,N), VR(N,N), VL0(N,N), VR0(N,N)
    complex(REAL32) :: VL_big(N+1,N+1), VR_big(N+1,N+1)
    real(REAL32) :: S(N), S_rf(N), SEP(N), SEP_rf(N)
    complex(REAL32) :: work_rf(LDWORK, N+6)
    real(REAL32) :: rwork_rf(N)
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

    ! Eigenvectors of T (needed by JOB = 'E'/'B')
    VL = 0.0_wp
    VR = 0.0_wp
    do i = 1, N
        VL(i,i) = 1.0_wp
        VR(i,i) = 1.0_wp
    end do
    call mfi_trevc(T, vl=VL, vr=VR, info=info)
    call assert(info == 0, "trevc failed")

    ! Reference: eigenvalues and eigenvectors
    SEL = .true.
    call ctrsna('B', 'A', SEL, N, T, N, VL, N, VR, N, S_rf, SEP_rf, N, M_rf, work_rf, LDWORK, &
                 rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0 .and. M_rf == N, "f77 ctrsna failed")

    ! mfi: same call (job defaults to 'B')
    S = 0.0_wp
    SEP = 0.0_wp
    call mfi_trsna(T, S, SEP, vl=VL, vr=VR, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(S - S_rf) <= 10*tol*abs(S_rf)) .and. &
        all(abs(SEP - SEP_rf) <= 10*tol*max(abs(SEP_rf), epsilon(1.0_wp))), &
        "different results for mfi_trsna")

    ! mfi: default 'V' when no vectors are given
    S = -1.0_wp
    SEP = 0.0_wp
    call mfi_trsna(T, S, SEP, m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(SEP - SEP_rf) <= 10*tol*max(abs(SEP_rf), epsilon(1.0_wp))), &
        "different results for mfi_trsna (no vectors)")

    ! mfi: JOB = 'E' (eigenvalue condition numbers only)
    S = 0.0_wp
    SEP = -1.0_wp
    call mfi_trsna(T, S, SEP, job='E', vl=VL, vr=VR, m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(S - S_rf) <= 10*tol*abs(S_rf)) .and. all(SEP == 0.0_wp), &
        "different results for mfi_trsna (job = 'E')")

    ! mfi: larger vl/vr are accepted (only the first n x n entries are used)
    VL0 = VL
    VR0 = VR
    VL_big = 0.0_wp
    VR_big = 0.0_wp
    VL_big(1:N,1:N) = VL
    VR_big(1:N,1:N) = VR
    S = 0.0_wp
    SEP = 0.0_wp
    call mfi_trsna(T, S, SEP, vl=VL_big, vr=VR_big, m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(S - S_rf) <= 10*tol*abs(S_rf)) .and. &
        all(abs(SEP - SEP_rf) <= 10*tol*max(abs(SEP_rf), epsilon(1.0_wp))) .and. &
        all(VL == VL0) .and. all(VR == VR0), &
        "different results for mfi_trsna with larger vl/vr")

    ! mfi: JOB = 'V' (eigenvector condition numbers only, no eigenvectors)
    call ctrsna('V', 'A', SEL, N, T, N, VL, N, VR, N, S_rf, SEP_rf, N, M_rf, work_rf, LDWORK, &
                 rwork_rf, info)
    call assert(info == 0, "f77 ctrsna failed (job = 'V')")
    SEP = 0.0_wp
    call mfi_trsna(T, S, SEP, job='V', m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(SEP - SEP_rf) <= 10*tol*max(abs(SEP_rf), epsilon(1.0_wp))), &
        "different results for mfi_trsna (job = 'V')")

    ! mfi: selected eigenpairs
    SEL = [.false., .false., .true., .true.]
    call ctrsna('B', 'S', SEL, N, T, N, VL, N, VR, N, S_rf, SEP_rf, N, M_rf, work_rf, LDWORK, &
                 rwork_rf, info)
    call assert(info == 0, "f77 ctrsna failed (selected)")
    S = 0.0_wp
    SEP = 0.0_wp
    call mfi_trsna(T, S, SEP, vl=VL, vr=VR, select=SEL, m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(S(1:M_rf) - S_rf(1:M_rf)) <= 10*tol*abs(S_rf(1:M_rf))) .and. &
        all(abs(SEP(1:M_rf) - SEP_rf(1:M_rf)) <= 10*tol*max(abs(SEP_rf(1:M_rf)), epsilon(1.0_wp))), &
        "different results for mfi_trsna (selected)")

    ! Error paths
    call mfi_trsna(T, S(1:N-1), SEP, vl=VL, vr=VR, info=info_mfi)
    call assert(info_mfi == -1001, "short s not rejected by mfi_trsna")
    call mfi_trsna(T, S, SEP(1:N-1), vl=VL, vr=VR, info=info_mfi)
    call assert(info_mfi == -1001, "short sep not rejected by mfi_trsna")
    call mfi_trsna(T, S, SEP, job='E', info=info_mfi)
    call assert(info_mfi == -1001, "job = 'E' without vectors not rejected by mfi_trsna")
    call mfi_trsna(T, S, SEP, job='E', vl=VL, info=info_mfi)
    call assert(info_mfi == -1001, "job = 'E' without vr not rejected by mfi_trsna")
    call mfi_trsna(T, S, SEP, vl=VL(1:N-1,:), vr=VR, info=info_mfi)
    call assert(info_mfi == -1001, "short vl not rejected by mfi_trsna")
    call mfi_trsna(T, S, SEP, vl=VL, vr=VR, select=SEL(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short select not rejected by mfi_trsna")
    call mfi_trsna(T(1:N-1,:), S, SEP, info=info_mfi)
    call assert(info_mfi == -1001, "short t not rejected by mfi_trsna")

    call mfi_trsna(T(1:0,1:0), S(1:0), SEP(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_trsna")

    call mfi_force_cpu()
end subroutine
subroutine test_ztrsna_gpu
    use f77_lapack, only: ztrsna
    use mfi_blas
    use mfi_lapack, only: mfi_trsna, mfi_trevc

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, LDWORK = N
    complex(REAL64) :: T(N,N)
    complex(REAL64) :: VL(N,N), VR(N,N), VL0(N,N), VR0(N,N)
    complex(REAL64) :: VL_big(N+1,N+1), VR_big(N+1,N+1)
    real(REAL64) :: S(N), S_rf(N), SEP(N), SEP_rf(N)
    complex(REAL64) :: work_rf(LDWORK, N+6)
    real(REAL64) :: rwork_rf(N)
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

    ! Eigenvectors of T (needed by JOB = 'E'/'B')
    VL = 0.0_wp
    VR = 0.0_wp
    do i = 1, N
        VL(i,i) = 1.0_wp
        VR(i,i) = 1.0_wp
    end do
    call mfi_trevc(T, vl=VL, vr=VR, info=info)
    call assert(info == 0, "trevc failed")

    ! Reference: eigenvalues and eigenvectors
    SEL = .true.
    call ztrsna('B', 'A', SEL, N, T, N, VL, N, VR, N, S_rf, SEP_rf, N, M_rf, work_rf, LDWORK, &
                 rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0 .and. M_rf == N, "f77 ztrsna failed")

    ! mfi: same call (job defaults to 'B')
    S = 0.0_wp
    SEP = 0.0_wp
    call mfi_trsna(T, S, SEP, vl=VL, vr=VR, m=M_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. M_mfi == M_rf .and. &
        all(abs(S - S_rf) <= 10*tol*abs(S_rf)) .and. &
        all(abs(SEP - SEP_rf) <= 10*tol*max(abs(SEP_rf), epsilon(1.0_wp))), &
        "different results for mfi_trsna")

    ! mfi: default 'V' when no vectors are given
    S = -1.0_wp
    SEP = 0.0_wp
    call mfi_trsna(T, S, SEP, m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(SEP - SEP_rf) <= 10*tol*max(abs(SEP_rf), epsilon(1.0_wp))), &
        "different results for mfi_trsna (no vectors)")

    ! mfi: JOB = 'E' (eigenvalue condition numbers only)
    S = 0.0_wp
    SEP = -1.0_wp
    call mfi_trsna(T, S, SEP, job='E', vl=VL, vr=VR, m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(S - S_rf) <= 10*tol*abs(S_rf)) .and. all(SEP == 0.0_wp), &
        "different results for mfi_trsna (job = 'E')")

    ! mfi: larger vl/vr are accepted (only the first n x n entries are used)
    VL0 = VL
    VR0 = VR
    VL_big = 0.0_wp
    VR_big = 0.0_wp
    VL_big(1:N,1:N) = VL
    VR_big(1:N,1:N) = VR
    S = 0.0_wp
    SEP = 0.0_wp
    call mfi_trsna(T, S, SEP, vl=VL_big, vr=VR_big, m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(S - S_rf) <= 10*tol*abs(S_rf)) .and. &
        all(abs(SEP - SEP_rf) <= 10*tol*max(abs(SEP_rf), epsilon(1.0_wp))) .and. &
        all(VL == VL0) .and. all(VR == VR0), &
        "different results for mfi_trsna with larger vl/vr")

    ! mfi: JOB = 'V' (eigenvector condition numbers only, no eigenvectors)
    call ztrsna('V', 'A', SEL, N, T, N, VL, N, VR, N, S_rf, SEP_rf, N, M_rf, work_rf, LDWORK, &
                 rwork_rf, info)
    call assert(info == 0, "f77 ztrsna failed (job = 'V')")
    SEP = 0.0_wp
    call mfi_trsna(T, S, SEP, job='V', m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(SEP - SEP_rf) <= 10*tol*max(abs(SEP_rf), epsilon(1.0_wp))), &
        "different results for mfi_trsna (job = 'V')")

    ! mfi: selected eigenpairs
    SEL = [.false., .false., .true., .true.]
    call ztrsna('B', 'S', SEL, N, T, N, VL, N, VR, N, S_rf, SEP_rf, N, M_rf, work_rf, LDWORK, &
                 rwork_rf, info)
    call assert(info == 0, "f77 ztrsna failed (selected)")
    S = 0.0_wp
    SEP = 0.0_wp
    call mfi_trsna(T, S, SEP, vl=VL, vr=VR, select=SEL, m=M_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. M_mfi == M_rf .and. &
        all(abs(S(1:M_rf) - S_rf(1:M_rf)) <= 10*tol*abs(S_rf(1:M_rf))) .and. &
        all(abs(SEP(1:M_rf) - SEP_rf(1:M_rf)) <= 10*tol*max(abs(SEP_rf(1:M_rf)), epsilon(1.0_wp))), &
        "different results for mfi_trsna (selected)")

    ! Error paths
    call mfi_trsna(T, S(1:N-1), SEP, vl=VL, vr=VR, info=info_mfi)
    call assert(info_mfi == -1001, "short s not rejected by mfi_trsna")
    call mfi_trsna(T, S, SEP(1:N-1), vl=VL, vr=VR, info=info_mfi)
    call assert(info_mfi == -1001, "short sep not rejected by mfi_trsna")
    call mfi_trsna(T, S, SEP, job='E', info=info_mfi)
    call assert(info_mfi == -1001, "job = 'E' without vectors not rejected by mfi_trsna")
    call mfi_trsna(T, S, SEP, job='E', vl=VL, info=info_mfi)
    call assert(info_mfi == -1001, "job = 'E' without vr not rejected by mfi_trsna")
    call mfi_trsna(T, S, SEP, vl=VL(1:N-1,:), vr=VR, info=info_mfi)
    call assert(info_mfi == -1001, "short vl not rejected by mfi_trsna")
    call mfi_trsna(T, S, SEP, vl=VL, vr=VR, select=SEL(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short select not rejected by mfi_trsna")
    call mfi_trsna(T(1:N-1,:), S, SEP, info=info_mfi)
    call assert(info_mfi == -1001, "short t not rejected by mfi_trsna")

    call mfi_trsna(T(1:0,1:0), S(1:0), SEP(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_trsna")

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


