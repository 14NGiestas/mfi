  program test_gelsy_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sgelsy, dgelsy, cgelsy, zgelsy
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
 call test_sgelsy_gpu 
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
        "testing [31ms[0m mfi_gelsy ([32mGPU[0m) against [31msgelsy[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dgelsy_gpu 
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
        "testing [32md[0m mfi_gelsy ([32mGPU[0m) against [32mdgelsy[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cgelsy_gpu 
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
        "testing [34mc[0m mfi_gelsy ([32mGPU[0m) against [34mcgelsy[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zgelsy_gpu 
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
        "testing [33mz[0m mfi_gelsy ([32mGPU[0m) against [33mzgelsy[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sgelsy_gpu
    use f77_lapack, only: sgelsy, f77_gelsy
    use mfi_blas
    use mfi_lapack, only: mfi_gelsy, mfi_sgelsy

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 4, N = 2, NRHS = 1
    real(REAL32) :: A(M,N), A_in(M,N), B(M,NRHS), B_in(M,NRHS), B_rf(M,NRHS), B_bad(1,NRHS)
    real(REAL32) :: A_rd(M,N), B_rd(M,NRHS), B_rf_rd(M,NRHS)
    real(REAL32) :: rcond
    integer :: jpvt(N), jpvt_in(N), info, info_rf, info_mfi, lwork, rank_ref, rank_mfi
    integer :: rank_ref_rd, rank_mfi_rd
    real(REAL32), allocatable :: rwork(:)
    real(REAL32), allocatable :: work(:)

    call mfi_force_gpu()

    ! Overdetermined system: A is 4 x 2, B is 4 x 1
    A = reshape([1.0_wp, 3.0_wp, 5.0_wp, 7.0_wp, &
                 2.0_wp, 4.0_wp, 6.0_wp, 8.0_wp], [M,N])
    B = reshape([1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp], [M,NRHS])
    rcond = epsilon(1.0_wp)*max(M,N)

    ! Test f77 interface - workspace query and actual call
    A_in = A
    B_in = B
    jpvt = 0
    jpvt_in = jpvt
    allocate(work(1))
    lwork = -1
    call sgelsy(M, N, NRHS, A_in, M, B_in, M, jpvt_in, rcond, rank_ref, work, lwork, info)
    call assert(info == 0, "workspace query failed for sgelsy")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    B_in = B
    jpvt_in = jpvt
    call sgelsy(M, N, NRHS, A_in, M, B_in, M, jpvt_in, rcond, rank_ref, work, lwork, info)
    B_rf = B_in
    info_rf = info
    deallocate(work)
    call assert(info_rf == 0, "f77 sgelsy failed")

    ! Test mfi interface (short form)
    A_in = A
    B_in = B
    jpvt_in = jpvt
    call mfi_sgelsy(A_in, B_in, jpvt_in, rank=rank_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. rank_mfi == rank_ref .and. &
        all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_sgelsy")

    ! Test mfi interface (full form)
    A_in = A
    B_in = B
    jpvt_in = jpvt
    call mfi_gelsy(A_in, B_in, jpvt_in, rcond=rcond, rank=rank_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. rank_mfi == rank_ref .and. &
        all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_gelsy")

    ! Test mfi interface without jpvt (internal pivot allocation path)
    A_in = A
    B_in = B
    call mfi_sgelsy(A_in, B_in, rank=rank_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. rank_mfi == rank_ref .and. &
        all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_sgelsy without jpvt")

    ! Rank-deficient system with jpvt omitted: the wrapper must zero the
    ! pivots it allocates internally, matching the reference behaviour.
    A_rd = A
    A_rd(:,2) = 2.0_wp * A_rd(:,1)   ! second column is a multiple of the first
    B_rd = B
    A_in = A_rd
    B_in = B_rd
    jpvt_in = 0
    allocate(work(max(1, lwork)))
    call sgelsy(M, N, NRHS, A_in, M, B_in, M, jpvt_in, rcond, rank_ref_rd, work, lwork, info)
    deallocate(work)
    call assert(info == 0, "f77 sgelsy failed (rank deficient)")
    B_rf_rd = B_in

    A_in = A_rd
    B_in = B_rd
    call mfi_sgelsy(A_in, B_in, rank=rank_mfi_rd, info=info_mfi)
    call assert(rank_mfi_rd == rank_ref_rd .and. &
        all(abs(B_in - B_rf_rd) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_sgelsy (rank deficient, jpvt omitted)")

    ! B with fewer than max(M,N) rows must be rejected
    A_in = A
    B_bad = 0.0_wp
    call mfi_sgelsy(A_in, B_bad, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(A_in == A) .and. all(B_bad == 0.0_wp), &
        "undersized b not rejected by mfi_sgelsy")

    call mfi_force_cpu()
end subroutine
subroutine test_dgelsy_gpu
    use f77_lapack, only: dgelsy, f77_gelsy
    use mfi_blas
    use mfi_lapack, only: mfi_gelsy, mfi_dgelsy

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 4, N = 2, NRHS = 1
    real(REAL64) :: A(M,N), A_in(M,N), B(M,NRHS), B_in(M,NRHS), B_rf(M,NRHS), B_bad(1,NRHS)
    real(REAL64) :: A_rd(M,N), B_rd(M,NRHS), B_rf_rd(M,NRHS)
    real(REAL64) :: rcond
    integer :: jpvt(N), jpvt_in(N), info, info_rf, info_mfi, lwork, rank_ref, rank_mfi
    integer :: rank_ref_rd, rank_mfi_rd
    real(REAL64), allocatable :: rwork(:)
    real(REAL64), allocatable :: work(:)

    call mfi_force_gpu()

    ! Overdetermined system: A is 4 x 2, B is 4 x 1
    A = reshape([1.0_wp, 3.0_wp, 5.0_wp, 7.0_wp, &
                 2.0_wp, 4.0_wp, 6.0_wp, 8.0_wp], [M,N])
    B = reshape([1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp], [M,NRHS])
    rcond = epsilon(1.0_wp)*max(M,N)

    ! Test f77 interface - workspace query and actual call
    A_in = A
    B_in = B
    jpvt = 0
    jpvt_in = jpvt
    allocate(work(1))
    lwork = -1
    call dgelsy(M, N, NRHS, A_in, M, B_in, M, jpvt_in, rcond, rank_ref, work, lwork, info)
    call assert(info == 0, "workspace query failed for dgelsy")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    B_in = B
    jpvt_in = jpvt
    call dgelsy(M, N, NRHS, A_in, M, B_in, M, jpvt_in, rcond, rank_ref, work, lwork, info)
    B_rf = B_in
    info_rf = info
    deallocate(work)
    call assert(info_rf == 0, "f77 dgelsy failed")

    ! Test mfi interface (short form)
    A_in = A
    B_in = B
    jpvt_in = jpvt
    call mfi_dgelsy(A_in, B_in, jpvt_in, rank=rank_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. rank_mfi == rank_ref .and. &
        all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_dgelsy")

    ! Test mfi interface (full form)
    A_in = A
    B_in = B
    jpvt_in = jpvt
    call mfi_gelsy(A_in, B_in, jpvt_in, rcond=rcond, rank=rank_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. rank_mfi == rank_ref .and. &
        all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_gelsy")

    ! Test mfi interface without jpvt (internal pivot allocation path)
    A_in = A
    B_in = B
    call mfi_dgelsy(A_in, B_in, rank=rank_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. rank_mfi == rank_ref .and. &
        all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_dgelsy without jpvt")

    ! Rank-deficient system with jpvt omitted: the wrapper must zero the
    ! pivots it allocates internally, matching the reference behaviour.
    A_rd = A
    A_rd(:,2) = 2.0_wp * A_rd(:,1)   ! second column is a multiple of the first
    B_rd = B
    A_in = A_rd
    B_in = B_rd
    jpvt_in = 0
    allocate(work(max(1, lwork)))
    call dgelsy(M, N, NRHS, A_in, M, B_in, M, jpvt_in, rcond, rank_ref_rd, work, lwork, info)
    deallocate(work)
    call assert(info == 0, "f77 dgelsy failed (rank deficient)")
    B_rf_rd = B_in

    A_in = A_rd
    B_in = B_rd
    call mfi_dgelsy(A_in, B_in, rank=rank_mfi_rd, info=info_mfi)
    call assert(rank_mfi_rd == rank_ref_rd .and. &
        all(abs(B_in - B_rf_rd) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_dgelsy (rank deficient, jpvt omitted)")

    ! B with fewer than max(M,N) rows must be rejected
    A_in = A
    B_bad = 0.0_wp
    call mfi_dgelsy(A_in, B_bad, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(A_in == A) .and. all(B_bad == 0.0_wp), &
        "undersized b not rejected by mfi_dgelsy")

    call mfi_force_cpu()
end subroutine
subroutine test_cgelsy_gpu
    use f77_lapack, only: cgelsy, f77_gelsy
    use mfi_blas
    use mfi_lapack, only: mfi_gelsy, mfi_cgelsy

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 4, N = 2, NRHS = 1
    complex(REAL32) :: A(M,N), A_in(M,N), B(M,NRHS), B_in(M,NRHS), B_rf(M,NRHS), B_bad(1,NRHS)
    complex(REAL32) :: A_rd(M,N), B_rd(M,NRHS), B_rf_rd(M,NRHS)
    real(REAL32) :: rcond
    integer :: jpvt(N), jpvt_in(N), info, info_rf, info_mfi, lwork, rank_ref, rank_mfi
    integer :: rank_ref_rd, rank_mfi_rd
    real(REAL32), allocatable :: rwork(:)
    complex(REAL32), allocatable :: work(:)

    call mfi_force_gpu()

    ! Overdetermined system: A is 4 x 2, B is 4 x 1
    A = reshape([1.0_wp, 3.0_wp, 5.0_wp, 7.0_wp, &
                 2.0_wp, 4.0_wp, 6.0_wp, 8.0_wp], [M,N])
    B = reshape([1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp], [M,NRHS])
    rcond = epsilon(1.0_wp)*max(M,N)

    ! Test f77 interface - workspace query and actual call
    A_in = A
    B_in = B
    jpvt = 0
    jpvt_in = jpvt
    allocate(rwork(2*N))
    allocate(work(1))
    lwork = -1
    call cgelsy(M, N, NRHS, A_in, M, B_in, M, jpvt_in, rcond, rank_ref, work, lwork, rwork, info)
    call assert(info == 0, "workspace query failed for cgelsy")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    B_in = B
    jpvt_in = jpvt
    call cgelsy(M, N, NRHS, A_in, M, B_in, M, jpvt_in, rcond, rank_ref, work, lwork, rwork, info)
    B_rf = B_in
    info_rf = info
    deallocate(work)
    deallocate(rwork)
    call assert(info_rf == 0, "f77 cgelsy failed")

    ! Test mfi interface (short form)
    A_in = A
    B_in = B
    jpvt_in = jpvt
    call mfi_cgelsy(A_in, B_in, jpvt_in, rank=rank_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. rank_mfi == rank_ref .and. &
        all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_cgelsy")

    ! Test mfi interface (full form)
    A_in = A
    B_in = B
    jpvt_in = jpvt
    call mfi_gelsy(A_in, B_in, jpvt_in, rcond=rcond, rank=rank_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. rank_mfi == rank_ref .and. &
        all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_gelsy")

    ! Test mfi interface without jpvt (internal pivot allocation path)
    A_in = A
    B_in = B
    call mfi_cgelsy(A_in, B_in, rank=rank_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. rank_mfi == rank_ref .and. &
        all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_cgelsy without jpvt")

    ! Rank-deficient system with jpvt omitted: the wrapper must zero the
    ! pivots it allocates internally, matching the reference behaviour.
    A_rd = A
    A_rd(:,2) = 2.0_wp * A_rd(:,1)   ! second column is a multiple of the first
    B_rd = B
    A_in = A_rd
    B_in = B_rd
    jpvt_in = 0
    allocate(work(max(1, lwork)))
    allocate(rwork(2*N))
    call cgelsy(M, N, NRHS, A_in, M, B_in, M, jpvt_in, rcond, rank_ref_rd, work, lwork, rwork, info)
    deallocate(rwork)
    deallocate(work)
    call assert(info == 0, "f77 cgelsy failed (rank deficient)")
    B_rf_rd = B_in

    A_in = A_rd
    B_in = B_rd
    call mfi_cgelsy(A_in, B_in, rank=rank_mfi_rd, info=info_mfi)
    call assert(rank_mfi_rd == rank_ref_rd .and. &
        all(abs(B_in - B_rf_rd) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_cgelsy (rank deficient, jpvt omitted)")

    ! B with fewer than max(M,N) rows must be rejected
    A_in = A
    B_bad = 0.0_wp
    call mfi_cgelsy(A_in, B_bad, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(A_in == A) .and. all(B_bad == 0.0_wp), &
        "undersized b not rejected by mfi_cgelsy")

    call mfi_force_cpu()
end subroutine
subroutine test_zgelsy_gpu
    use f77_lapack, only: zgelsy, f77_gelsy
    use mfi_blas
    use mfi_lapack, only: mfi_gelsy, mfi_zgelsy

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 4, N = 2, NRHS = 1
    complex(REAL64) :: A(M,N), A_in(M,N), B(M,NRHS), B_in(M,NRHS), B_rf(M,NRHS), B_bad(1,NRHS)
    complex(REAL64) :: A_rd(M,N), B_rd(M,NRHS), B_rf_rd(M,NRHS)
    real(REAL64) :: rcond
    integer :: jpvt(N), jpvt_in(N), info, info_rf, info_mfi, lwork, rank_ref, rank_mfi
    integer :: rank_ref_rd, rank_mfi_rd
    real(REAL64), allocatable :: rwork(:)
    complex(REAL64), allocatable :: work(:)

    call mfi_force_gpu()

    ! Overdetermined system: A is 4 x 2, B is 4 x 1
    A = reshape([1.0_wp, 3.0_wp, 5.0_wp, 7.0_wp, &
                 2.0_wp, 4.0_wp, 6.0_wp, 8.0_wp], [M,N])
    B = reshape([1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp], [M,NRHS])
    rcond = epsilon(1.0_wp)*max(M,N)

    ! Test f77 interface - workspace query and actual call
    A_in = A
    B_in = B
    jpvt = 0
    jpvt_in = jpvt
    allocate(rwork(2*N))
    allocate(work(1))
    lwork = -1
    call zgelsy(M, N, NRHS, A_in, M, B_in, M, jpvt_in, rcond, rank_ref, work, lwork, rwork, info)
    call assert(info == 0, "workspace query failed for zgelsy")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    B_in = B
    jpvt_in = jpvt
    call zgelsy(M, N, NRHS, A_in, M, B_in, M, jpvt_in, rcond, rank_ref, work, lwork, rwork, info)
    B_rf = B_in
    info_rf = info
    deallocate(work)
    deallocate(rwork)
    call assert(info_rf == 0, "f77 zgelsy failed")

    ! Test mfi interface (short form)
    A_in = A
    B_in = B
    jpvt_in = jpvt
    call mfi_zgelsy(A_in, B_in, jpvt_in, rank=rank_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. rank_mfi == rank_ref .and. &
        all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_zgelsy")

    ! Test mfi interface (full form)
    A_in = A
    B_in = B
    jpvt_in = jpvt
    call mfi_gelsy(A_in, B_in, jpvt_in, rcond=rcond, rank=rank_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. rank_mfi == rank_ref .and. &
        all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_gelsy")

    ! Test mfi interface without jpvt (internal pivot allocation path)
    A_in = A
    B_in = B
    call mfi_zgelsy(A_in, B_in, rank=rank_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. rank_mfi == rank_ref .and. &
        all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_zgelsy without jpvt")

    ! Rank-deficient system with jpvt omitted: the wrapper must zero the
    ! pivots it allocates internally, matching the reference behaviour.
    A_rd = A
    A_rd(:,2) = 2.0_wp * A_rd(:,1)   ! second column is a multiple of the first
    B_rd = B
    A_in = A_rd
    B_in = B_rd
    jpvt_in = 0
    allocate(work(max(1, lwork)))
    allocate(rwork(2*N))
    call zgelsy(M, N, NRHS, A_in, M, B_in, M, jpvt_in, rcond, rank_ref_rd, work, lwork, rwork, info)
    deallocate(rwork)
    deallocate(work)
    call assert(info == 0, "f77 zgelsy failed (rank deficient)")
    B_rf_rd = B_in

    A_in = A_rd
    B_in = B_rd
    call mfi_zgelsy(A_in, B_in, rank=rank_mfi_rd, info=info_mfi)
    call assert(rank_mfi_rd == rank_ref_rd .and. &
        all(abs(B_in - B_rf_rd) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_zgelsy (rank deficient, jpvt omitted)")

    ! B with fewer than max(M,N) rows must be rejected
    A_in = A
    B_bad = 0.0_wp
    call mfi_zgelsy(A_in, B_bad, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(A_in == A) .and. all(B_bad == 0.0_wp), &
        "undersized b not rejected by mfi_zgelsy")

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


