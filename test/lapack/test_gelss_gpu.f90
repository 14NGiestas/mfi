  program test_gelss_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sgelss, dgelss, cgelss, zgelss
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
 call test_sgelss_gpu 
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
        "testing [31ms[0m mfi_gelss ([32mGPU[0m) against [31msgelss[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dgelss_gpu 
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
        "testing [32md[0m mfi_gelss ([32mGPU[0m) against [32mdgelss[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cgelss_gpu 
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
        "testing [34mc[0m mfi_gelss ([32mGPU[0m) against [34mcgelss[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zgelss_gpu 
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
        "testing [33mz[0m mfi_gelss ([32mGPU[0m) against [33mzgelss[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sgelss_gpu
    use f77_lapack, only: sgelss, f77_gelss
    use mfi_blas
    use mfi_lapack, only: mfi_gelss, mfi_sgelss

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 4, N = 2, NRHS = 1
    real(REAL32) :: A(M,N), A_in(M,N), B(M,NRHS), B_in(M,NRHS), B_rf(M,NRHS)
    real(REAL32) :: S(min(M,N)), S_in(min(M,N)), S_rf(min(M,N)), S_short(1)
    real(REAL32) :: rcond
    real(REAL32), allocatable :: rwork(:)
    real(REAL32), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork, rank_ref, rank_mfi

    call mfi_force_gpu()

    ! Overdetermined system: A is 4 x 2, B is 4 x 1
    A = reshape([1.0_wp, 3.0_wp, 5.0_wp, 7.0_wp, &
                 2.0_wp, 4.0_wp, 6.0_wp, 8.0_wp], [M,N])
    B = reshape([1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp], [M,NRHS])
    rcond = -1.0_wp

    ! Test f77 interface - workspace query and actual call
    A_in = A
    B_in = B
    allocate(work(1))
    lwork = -1
    call sgelss(M, N, NRHS, A_in, M, B_in, M, S_in, rcond, rank_ref, work, lwork, info)
    call assert(info == 0, "workspace query failed for sgelss")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    B_in = B
    call sgelss(M, N, NRHS, A_in, M, B_in, M, S_in, rcond, rank_ref, work, lwork, info)
    B_rf = B_in
    S_rf = S_in
    info_rf = info
    deallocate(work)
    call assert(info_rf == 0, "f77 sgelss failed")

    ! Test mfi interface (short form)
    A_in = A
    B_in = B
    S_in = 0.0_wp
    call mfi_sgelss(A_in, B_in, s=S_in, rank=rank_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. rank_mfi == rank_ref .and. &
        all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
        all(abs(S_in - S_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_sgelss")

    ! Test mfi interface (full form)
    A_in = A
    B_in = B
    S_in = 0.0_wp
    call mfi_gelss(A_in, B_in, rcond=rcond, s=S_in, rank=rank_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. rank_mfi == rank_ref .and. &
        all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
        all(abs(S_in - S_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_gelss")

    ! Test mfi interface without S (internal allocation path)
    A_in = A
    B_in = B
    call mfi_sgelss(A_in, B_in, rank=rank_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. rank_mfi == rank_ref .and. &
        all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_sgelss without s")

    ! Test mfi interface with an undersized S (must be rejected, A and B untouched)
    A_in = A
    B_in = B
    S_short = 0.0_wp
    call mfi_sgelss(A_in, B_in, s=S_short, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(A_in == A) .and. all(B_in == B), &
        "undersized s not rejected by mfi_sgelss")

    ! Underdetermined system (M < N): B must have max(M,N) rows
    block
        integer, parameter :: Mu = 2, Nu = 4
        real(REAL32) :: Au(Mu,Nu), Au_in(Mu,Nu), Bu(Nu,NRHS), Bu_in(Nu,NRHS), Bu_rf(Nu,NRHS), B_bad(Mu,NRHS)
        real(REAL32) :: Su(min(Mu,Nu)), Su_rf(min(Mu,Nu))
        real(REAL32), allocatable :: work_u(:)
        real(REAL32), allocatable :: rwork_u(:)
        integer :: info_u, info_u_rf, info_u_mfi, lwork_u, rank_u, rank_u_rf

        Au = reshape([1.0_wp, 3.0_wp, 2.0_wp, 4.0_wp, &
                      2.0_wp, 1.0_wp, 5.0_wp, 3.0_wp], [Mu,Nu])
        Bu = reshape([1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp], [Nu,NRHS])

        Au_in = Au
        Bu_in = Bu
        allocate(work_u(1))
        lwork_u = -1
        call sgelss(Mu, Nu, NRHS, Au_in, Mu, Bu_in, Nu, Su, rcond, rank_u_rf, work_u, lwork_u, info_u)
        call assert(info_u == 0, "workspace query failed for sgelss (underdetermined)")
        lwork_u = int(real(work_u(1), wp))
        deallocate(work_u)
        allocate(work_u(max(1, lwork_u)))
        Au_in = Au
        call sgelss(Mu, Nu, NRHS, Au_in, Mu, Bu_in, Nu, Su, rcond, rank_u_rf, work_u, lwork_u, info_u)
        Bu_rf = Bu_in
        Su_rf = Su
        info_u_rf = info_u
        call assert(info_u_rf == 0, "f77 sgelss failed (underdetermined)")

        Au_in = Au
        call mfi_sgelss(Au_in, Bu, s=Su, rank=rank_u, info=info_u_mfi)
        call assert(info_u_mfi == info_u_rf .and. rank_u == rank_u_rf .and. &
            all(abs(Bu - Bu_rf) < sqrt(epsilon(1.0_wp))) .and. &
            all(abs(Su - Su_rf) < sqrt(epsilon(1.0_wp))), &
            "different results for mfi_sgelss (underdetermined)")

        ! B with fewer than max(M,N) rows must be rejected
        Au_in = Au
        B_bad = 0.0_wp
        call mfi_sgelss(Au_in, B_bad, info=info_u_mfi)
        call assert(info_u_mfi == -1001 .and. all(Au_in == Au), &
            "undersized b not rejected by mfi_sgelss")

        deallocate(work_u)
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dgelss_gpu
    use f77_lapack, only: dgelss, f77_gelss
    use mfi_blas
    use mfi_lapack, only: mfi_gelss, mfi_dgelss

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 4, N = 2, NRHS = 1
    real(REAL64) :: A(M,N), A_in(M,N), B(M,NRHS), B_in(M,NRHS), B_rf(M,NRHS)
    real(REAL64) :: S(min(M,N)), S_in(min(M,N)), S_rf(min(M,N)), S_short(1)
    real(REAL64) :: rcond
    real(REAL64), allocatable :: rwork(:)
    real(REAL64), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork, rank_ref, rank_mfi

    call mfi_force_gpu()

    ! Overdetermined system: A is 4 x 2, B is 4 x 1
    A = reshape([1.0_wp, 3.0_wp, 5.0_wp, 7.0_wp, &
                 2.0_wp, 4.0_wp, 6.0_wp, 8.0_wp], [M,N])
    B = reshape([1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp], [M,NRHS])
    rcond = -1.0_wp

    ! Test f77 interface - workspace query and actual call
    A_in = A
    B_in = B
    allocate(work(1))
    lwork = -1
    call dgelss(M, N, NRHS, A_in, M, B_in, M, S_in, rcond, rank_ref, work, lwork, info)
    call assert(info == 0, "workspace query failed for dgelss")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    B_in = B
    call dgelss(M, N, NRHS, A_in, M, B_in, M, S_in, rcond, rank_ref, work, lwork, info)
    B_rf = B_in
    S_rf = S_in
    info_rf = info
    deallocate(work)
    call assert(info_rf == 0, "f77 dgelss failed")

    ! Test mfi interface (short form)
    A_in = A
    B_in = B
    S_in = 0.0_wp
    call mfi_dgelss(A_in, B_in, s=S_in, rank=rank_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. rank_mfi == rank_ref .and. &
        all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
        all(abs(S_in - S_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_dgelss")

    ! Test mfi interface (full form)
    A_in = A
    B_in = B
    S_in = 0.0_wp
    call mfi_gelss(A_in, B_in, rcond=rcond, s=S_in, rank=rank_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. rank_mfi == rank_ref .and. &
        all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
        all(abs(S_in - S_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_gelss")

    ! Test mfi interface without S (internal allocation path)
    A_in = A
    B_in = B
    call mfi_dgelss(A_in, B_in, rank=rank_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. rank_mfi == rank_ref .and. &
        all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_dgelss without s")

    ! Test mfi interface with an undersized S (must be rejected, A and B untouched)
    A_in = A
    B_in = B
    S_short = 0.0_wp
    call mfi_dgelss(A_in, B_in, s=S_short, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(A_in == A) .and. all(B_in == B), &
        "undersized s not rejected by mfi_dgelss")

    ! Underdetermined system (M < N): B must have max(M,N) rows
    block
        integer, parameter :: Mu = 2, Nu = 4
        real(REAL64) :: Au(Mu,Nu), Au_in(Mu,Nu), Bu(Nu,NRHS), Bu_in(Nu,NRHS), Bu_rf(Nu,NRHS), B_bad(Mu,NRHS)
        real(REAL64) :: Su(min(Mu,Nu)), Su_rf(min(Mu,Nu))
        real(REAL64), allocatable :: work_u(:)
        real(REAL64), allocatable :: rwork_u(:)
        integer :: info_u, info_u_rf, info_u_mfi, lwork_u, rank_u, rank_u_rf

        Au = reshape([1.0_wp, 3.0_wp, 2.0_wp, 4.0_wp, &
                      2.0_wp, 1.0_wp, 5.0_wp, 3.0_wp], [Mu,Nu])
        Bu = reshape([1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp], [Nu,NRHS])

        Au_in = Au
        Bu_in = Bu
        allocate(work_u(1))
        lwork_u = -1
        call dgelss(Mu, Nu, NRHS, Au_in, Mu, Bu_in, Nu, Su, rcond, rank_u_rf, work_u, lwork_u, info_u)
        call assert(info_u == 0, "workspace query failed for dgelss (underdetermined)")
        lwork_u = int(real(work_u(1), wp))
        deallocate(work_u)
        allocate(work_u(max(1, lwork_u)))
        Au_in = Au
        call dgelss(Mu, Nu, NRHS, Au_in, Mu, Bu_in, Nu, Su, rcond, rank_u_rf, work_u, lwork_u, info_u)
        Bu_rf = Bu_in
        Su_rf = Su
        info_u_rf = info_u
        call assert(info_u_rf == 0, "f77 dgelss failed (underdetermined)")

        Au_in = Au
        call mfi_dgelss(Au_in, Bu, s=Su, rank=rank_u, info=info_u_mfi)
        call assert(info_u_mfi == info_u_rf .and. rank_u == rank_u_rf .and. &
            all(abs(Bu - Bu_rf) < sqrt(epsilon(1.0_wp))) .and. &
            all(abs(Su - Su_rf) < sqrt(epsilon(1.0_wp))), &
            "different results for mfi_dgelss (underdetermined)")

        ! B with fewer than max(M,N) rows must be rejected
        Au_in = Au
        B_bad = 0.0_wp
        call mfi_dgelss(Au_in, B_bad, info=info_u_mfi)
        call assert(info_u_mfi == -1001 .and. all(Au_in == Au), &
            "undersized b not rejected by mfi_dgelss")

        deallocate(work_u)
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_cgelss_gpu
    use f77_lapack, only: cgelss, f77_gelss
    use mfi_blas
    use mfi_lapack, only: mfi_gelss, mfi_cgelss

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 4, N = 2, NRHS = 1
    complex(REAL32) :: A(M,N), A_in(M,N), B(M,NRHS), B_in(M,NRHS), B_rf(M,NRHS)
    real(REAL32) :: S(min(M,N)), S_in(min(M,N)), S_rf(min(M,N)), S_short(1)
    real(REAL32) :: rcond
    real(REAL32), allocatable :: rwork(:)
    complex(REAL32), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork, rank_ref, rank_mfi

    call mfi_force_gpu()

    ! Overdetermined system: A is 4 x 2, B is 4 x 1
    A = reshape([1.0_wp, 3.0_wp, 5.0_wp, 7.0_wp, &
                 2.0_wp, 4.0_wp, 6.0_wp, 8.0_wp], [M,N])
    B = reshape([1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp], [M,NRHS])
    rcond = -1.0_wp

    ! Test f77 interface - workspace query and actual call
    A_in = A
    B_in = B
    allocate(rwork(5*min(M,N)))
    allocate(work(1))
    lwork = -1
    call cgelss(M, N, NRHS, A_in, M, B_in, M, S_in, rcond, rank_ref, work, lwork, rwork, info)
    call assert(info == 0, "workspace query failed for cgelss")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    B_in = B
    call cgelss(M, N, NRHS, A_in, M, B_in, M, S_in, rcond, rank_ref, work, lwork, rwork, info)
    B_rf = B_in
    S_rf = S_in
    info_rf = info
    deallocate(work)
    deallocate(rwork)
    call assert(info_rf == 0, "f77 cgelss failed")

    ! Test mfi interface (short form)
    A_in = A
    B_in = B
    S_in = 0.0_wp
    call mfi_cgelss(A_in, B_in, s=S_in, rank=rank_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. rank_mfi == rank_ref .and. &
        all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
        all(abs(S_in - S_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_cgelss")

    ! Test mfi interface (full form)
    A_in = A
    B_in = B
    S_in = 0.0_wp
    call mfi_gelss(A_in, B_in, rcond=rcond, s=S_in, rank=rank_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. rank_mfi == rank_ref .and. &
        all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
        all(abs(S_in - S_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_gelss")

    ! Test mfi interface without S (internal allocation path)
    A_in = A
    B_in = B
    call mfi_cgelss(A_in, B_in, rank=rank_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. rank_mfi == rank_ref .and. &
        all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_cgelss without s")

    ! Test mfi interface with an undersized S (must be rejected, A and B untouched)
    A_in = A
    B_in = B
    S_short = 0.0_wp
    call mfi_cgelss(A_in, B_in, s=S_short, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(A_in == A) .and. all(B_in == B), &
        "undersized s not rejected by mfi_cgelss")

    ! Underdetermined system (M < N): B must have max(M,N) rows
    block
        integer, parameter :: Mu = 2, Nu = 4
        complex(REAL32) :: Au(Mu,Nu), Au_in(Mu,Nu), Bu(Nu,NRHS), Bu_in(Nu,NRHS), Bu_rf(Nu,NRHS), B_bad(Mu,NRHS)
        real(REAL32) :: Su(min(Mu,Nu)), Su_rf(min(Mu,Nu))
        complex(REAL32), allocatable :: work_u(:)
        real(REAL32), allocatable :: rwork_u(:)
        integer :: info_u, info_u_rf, info_u_mfi, lwork_u, rank_u, rank_u_rf

        Au = reshape([1.0_wp, 3.0_wp, 2.0_wp, 4.0_wp, &
                      2.0_wp, 1.0_wp, 5.0_wp, 3.0_wp], [Mu,Nu])
        Bu = reshape([1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp], [Nu,NRHS])

        Au_in = Au
        Bu_in = Bu
        allocate(work_u(1))
        allocate(rwork_u(5*min(Mu,Nu)))
        lwork_u = -1
        call cgelss(Mu, Nu, NRHS, Au_in, Mu, Bu_in, Nu, Su, rcond, rank_u_rf, work_u, lwork_u, rwork_u, info_u)
        call assert(info_u == 0, "workspace query failed for cgelss (underdetermined)")
        lwork_u = int(real(work_u(1), wp))
        deallocate(work_u)
        allocate(work_u(max(1, lwork_u)))
        Au_in = Au
        call cgelss(Mu, Nu, NRHS, Au_in, Mu, Bu_in, Nu, Su, rcond, rank_u_rf, work_u, lwork_u, rwork_u, info_u)
        Bu_rf = Bu_in
        Su_rf = Su
        info_u_rf = info_u
        call assert(info_u_rf == 0, "f77 cgelss failed (underdetermined)")

        Au_in = Au
        call mfi_cgelss(Au_in, Bu, s=Su, rank=rank_u, info=info_u_mfi)
        call assert(info_u_mfi == info_u_rf .and. rank_u == rank_u_rf .and. &
            all(abs(Bu - Bu_rf) < sqrt(epsilon(1.0_wp))) .and. &
            all(abs(Su - Su_rf) < sqrt(epsilon(1.0_wp))), &
            "different results for mfi_cgelss (underdetermined)")

        ! B with fewer than max(M,N) rows must be rejected
        Au_in = Au
        B_bad = 0.0_wp
        call mfi_cgelss(Au_in, B_bad, info=info_u_mfi)
        call assert(info_u_mfi == -1001 .and. all(Au_in == Au), &
            "undersized b not rejected by mfi_cgelss")

        deallocate(work_u)
        deallocate(rwork_u)
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zgelss_gpu
    use f77_lapack, only: zgelss, f77_gelss
    use mfi_blas
    use mfi_lapack, only: mfi_gelss, mfi_zgelss

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 4, N = 2, NRHS = 1
    complex(REAL64) :: A(M,N), A_in(M,N), B(M,NRHS), B_in(M,NRHS), B_rf(M,NRHS)
    real(REAL64) :: S(min(M,N)), S_in(min(M,N)), S_rf(min(M,N)), S_short(1)
    real(REAL64) :: rcond
    real(REAL64), allocatable :: rwork(:)
    complex(REAL64), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork, rank_ref, rank_mfi

    call mfi_force_gpu()

    ! Overdetermined system: A is 4 x 2, B is 4 x 1
    A = reshape([1.0_wp, 3.0_wp, 5.0_wp, 7.0_wp, &
                 2.0_wp, 4.0_wp, 6.0_wp, 8.0_wp], [M,N])
    B = reshape([1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp], [M,NRHS])
    rcond = -1.0_wp

    ! Test f77 interface - workspace query and actual call
    A_in = A
    B_in = B
    allocate(rwork(5*min(M,N)))
    allocate(work(1))
    lwork = -1
    call zgelss(M, N, NRHS, A_in, M, B_in, M, S_in, rcond, rank_ref, work, lwork, rwork, info)
    call assert(info == 0, "workspace query failed for zgelss")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    B_in = B
    call zgelss(M, N, NRHS, A_in, M, B_in, M, S_in, rcond, rank_ref, work, lwork, rwork, info)
    B_rf = B_in
    S_rf = S_in
    info_rf = info
    deallocate(work)
    deallocate(rwork)
    call assert(info_rf == 0, "f77 zgelss failed")

    ! Test mfi interface (short form)
    A_in = A
    B_in = B
    S_in = 0.0_wp
    call mfi_zgelss(A_in, B_in, s=S_in, rank=rank_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. rank_mfi == rank_ref .and. &
        all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
        all(abs(S_in - S_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_zgelss")

    ! Test mfi interface (full form)
    A_in = A
    B_in = B
    S_in = 0.0_wp
    call mfi_gelss(A_in, B_in, rcond=rcond, s=S_in, rank=rank_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. rank_mfi == rank_ref .and. &
        all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
        all(abs(S_in - S_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_gelss")

    ! Test mfi interface without S (internal allocation path)
    A_in = A
    B_in = B
    call mfi_zgelss(A_in, B_in, rank=rank_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. rank_mfi == rank_ref .and. &
        all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_zgelss without s")

    ! Test mfi interface with an undersized S (must be rejected, A and B untouched)
    A_in = A
    B_in = B
    S_short = 0.0_wp
    call mfi_zgelss(A_in, B_in, s=S_short, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(A_in == A) .and. all(B_in == B), &
        "undersized s not rejected by mfi_zgelss")

    ! Underdetermined system (M < N): B must have max(M,N) rows
    block
        integer, parameter :: Mu = 2, Nu = 4
        complex(REAL64) :: Au(Mu,Nu), Au_in(Mu,Nu), Bu(Nu,NRHS), Bu_in(Nu,NRHS), Bu_rf(Nu,NRHS), B_bad(Mu,NRHS)
        real(REAL64) :: Su(min(Mu,Nu)), Su_rf(min(Mu,Nu))
        complex(REAL64), allocatable :: work_u(:)
        real(REAL64), allocatable :: rwork_u(:)
        integer :: info_u, info_u_rf, info_u_mfi, lwork_u, rank_u, rank_u_rf

        Au = reshape([1.0_wp, 3.0_wp, 2.0_wp, 4.0_wp, &
                      2.0_wp, 1.0_wp, 5.0_wp, 3.0_wp], [Mu,Nu])
        Bu = reshape([1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp], [Nu,NRHS])

        Au_in = Au
        Bu_in = Bu
        allocate(work_u(1))
        allocate(rwork_u(5*min(Mu,Nu)))
        lwork_u = -1
        call zgelss(Mu, Nu, NRHS, Au_in, Mu, Bu_in, Nu, Su, rcond, rank_u_rf, work_u, lwork_u, rwork_u, info_u)
        call assert(info_u == 0, "workspace query failed for zgelss (underdetermined)")
        lwork_u = int(real(work_u(1), wp))
        deallocate(work_u)
        allocate(work_u(max(1, lwork_u)))
        Au_in = Au
        call zgelss(Mu, Nu, NRHS, Au_in, Mu, Bu_in, Nu, Su, rcond, rank_u_rf, work_u, lwork_u, rwork_u, info_u)
        Bu_rf = Bu_in
        Su_rf = Su
        info_u_rf = info_u
        call assert(info_u_rf == 0, "f77 zgelss failed (underdetermined)")

        Au_in = Au
        call mfi_zgelss(Au_in, Bu, s=Su, rank=rank_u, info=info_u_mfi)
        call assert(info_u_mfi == info_u_rf .and. rank_u == rank_u_rf .and. &
            all(abs(Bu - Bu_rf) < sqrt(epsilon(1.0_wp))) .and. &
            all(abs(Su - Su_rf) < sqrt(epsilon(1.0_wp))), &
            "different results for mfi_zgelss (underdetermined)")

        ! B with fewer than max(M,N) rows must be rejected
        Au_in = Au
        B_bad = 0.0_wp
        call mfi_zgelss(Au_in, B_bad, info=info_u_mfi)
        call assert(info_u_mfi == -1001 .and. all(Au_in == Au), &
            "undersized b not rejected by mfi_zgelss")

        deallocate(work_u)
        deallocate(rwork_u)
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


