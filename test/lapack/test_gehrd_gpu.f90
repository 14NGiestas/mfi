  program test_gehrd_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sgehrd, dgehrd, cgehrd, zgehrd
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
 call test_sgehrd_gpu 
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
        "testing [31ms[0m mfi_gehrd ([32mGPU[0m) against [31msgehrd[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dgehrd_gpu 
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
        "testing [32md[0m mfi_gehrd ([32mGPU[0m) against [32mdgehrd[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cgehrd_gpu 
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
        "testing [34mc[0m mfi_gehrd ([32mGPU[0m) against [34mcgehrd[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zgehrd_gpu 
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
        "testing [33mz[0m mfi_gehrd ([32mGPU[0m) against [33mzgehrd[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sgehrd_gpu
    use f77_lapack, only: sgehrd, f77_gehrd
    use mfi_blas
    use mfi_lapack, only: mfi_gehrd, mfi_sgehrd

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    real(REAL32) :: A(N,N), A_in(N,N), A_rf(N,N)
    real(REAL32) :: TAU(N-1), TAU_rf(N-1), TAU_mfi(N-1)
    real(REAL32), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    ! General matrix
    A = reshape([1.0_wp, 3.0_wp, 2.0_wp, &
                 4.0_wp, 2.0_wp, 1.0_wp, &
                 2.0_wp, 5.0_wp, 3.0_wp], [N,N])

    ! Test f77 interface - workspace query and actual call
    A_in = A
    allocate(work(1))
    lwork = -1
    call sgehrd(N, 1, N, A_in, N, TAU, work, lwork, info)
    call assert(info == 0, "workspace query failed for sgehrd")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    call sgehrd(N, 1, N, A_in, N, TAU_rf, work, lwork, info_rf)
    A_rf = A_in
    call assert(info_rf == 0, "f77 sgehrd failed")
    deallocate(work)

    ! Test mfi interface (tau present)
    A_in = A
    call mfi_sgehrd(A_in, tau=TAU_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(TAU_mfi - TAU_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_sgehrd")

    ! Generic entry, tau omitted
    A_in = A
    call mfi_gehrd(A_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_gehrd without tau")

    ! Partial range: LAPACK still uses the full tau(n-1)
    block
        real(REAL32) :: A_p(N,N), A_p_rf(N,N)
        real(REAL32) :: TAU_p(N-1), TAU_p_rf(N-1), TAU_p_mfi(N-1)
        real(REAL32), allocatable :: work_p(:)
        integer :: lw, info_p
        A_p = A
        allocate(work_p(1))
        lw = -1
        call sgehrd(N, 2, N, A_p, N, TAU_p, work_p, lw, info)
        call assert(info == 0, "workspace query failed for sgehrd (ilo=2)")
        lw = int(real(work_p(1), wp))
        deallocate(work_p)
        allocate(work_p(max(1, lw)))
        A_p = A
        TAU_p_rf = -99.0_wp
        call sgehrd(N, 2, N, A_p, N, TAU_p_rf, work_p, lw, info_p)
        A_p_rf = A_p
        call assert(info_p == 0, "f77 sgehrd failed (ilo=2)")
        deallocate(work_p)
        A_p = A
        TAU_p_mfi = -99.0_wp
        call mfi_sgehrd(A_p, ilo=2, ihi=N, tau=TAU_p_mfi, info=info_p)
        call assert(info_p == 0 .and. &
                    all(abs(A_p - A_p_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(TAU_p_mfi - TAU_p_rf) < sqrt(epsilon(1.0_wp))), &
                    "partial-range results differ for mfi_sgehrd")
    end block

    ! n=0 is a valid empty problem
    block
        real(REAL32) :: A0(0,0), TAU0(0)
        integer :: info0
        call mfi_sgehrd(A0, tau=TAU0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_sgehrd")
    end block

    ! A partial-range tau shorter than n-1 is still rejected
    block
        real(REAL32) :: TAU_p_short(1)
        integer :: info0
        TAU_p_short = 0.0_wp
        A_in = A
        call mfi_sgehrd(A_in, ilo=2, ihi=3, tau=TAU_p_short, info=info0)
        call assert(info0 == -1001, "short partial tau not rejected by mfi_sgehrd")
    end block

    ! Short tau and invalid ilo/ihi must be rejected (and A left untouched)
    block
        real(REAL32) :: TAU_short(0)
        integer :: info0
        A_in = A
        call mfi_sgehrd(A_in, tau=TAU_short, info=info0)
        call assert(info0 == -1001 .and. all(A_in == A), "short tau not rejected by mfi_sgehrd")
        A_in = A
        call mfi_sgehrd(A_in, ilo=3, ihi=1, info=info0)
        call assert(info0 == -1001 .and. all(A_in == A), "invalid ilo/ihi not rejected by mfi_sgehrd")
        A_in = A
        call mfi_sgehrd(A_in, ilo=0, info=info0)
        call assert(info0 == -1001 .and. all(A_in == A), "ilo<1 not rejected by mfi_sgehrd")
        A_in = A
        call mfi_sgehrd(A_in, ihi=N+1, info=info0)
        call assert(info0 == -1001 .and. all(A_in == A), "ihi>n not rejected by mfi_sgehrd")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dgehrd_gpu
    use f77_lapack, only: dgehrd, f77_gehrd
    use mfi_blas
    use mfi_lapack, only: mfi_gehrd, mfi_dgehrd

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    real(REAL64) :: A(N,N), A_in(N,N), A_rf(N,N)
    real(REAL64) :: TAU(N-1), TAU_rf(N-1), TAU_mfi(N-1)
    real(REAL64), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    ! General matrix
    A = reshape([1.0_wp, 3.0_wp, 2.0_wp, &
                 4.0_wp, 2.0_wp, 1.0_wp, &
                 2.0_wp, 5.0_wp, 3.0_wp], [N,N])

    ! Test f77 interface - workspace query and actual call
    A_in = A
    allocate(work(1))
    lwork = -1
    call dgehrd(N, 1, N, A_in, N, TAU, work, lwork, info)
    call assert(info == 0, "workspace query failed for dgehrd")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    call dgehrd(N, 1, N, A_in, N, TAU_rf, work, lwork, info_rf)
    A_rf = A_in
    call assert(info_rf == 0, "f77 dgehrd failed")
    deallocate(work)

    ! Test mfi interface (tau present)
    A_in = A
    call mfi_dgehrd(A_in, tau=TAU_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(TAU_mfi - TAU_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dgehrd")

    ! Generic entry, tau omitted
    A_in = A
    call mfi_gehrd(A_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_gehrd without tau")

    ! Partial range: LAPACK still uses the full tau(n-1)
    block
        real(REAL64) :: A_p(N,N), A_p_rf(N,N)
        real(REAL64) :: TAU_p(N-1), TAU_p_rf(N-1), TAU_p_mfi(N-1)
        real(REAL64), allocatable :: work_p(:)
        integer :: lw, info_p
        A_p = A
        allocate(work_p(1))
        lw = -1
        call dgehrd(N, 2, N, A_p, N, TAU_p, work_p, lw, info)
        call assert(info == 0, "workspace query failed for dgehrd (ilo=2)")
        lw = int(real(work_p(1), wp))
        deallocate(work_p)
        allocate(work_p(max(1, lw)))
        A_p = A
        TAU_p_rf = -99.0_wp
        call dgehrd(N, 2, N, A_p, N, TAU_p_rf, work_p, lw, info_p)
        A_p_rf = A_p
        call assert(info_p == 0, "f77 dgehrd failed (ilo=2)")
        deallocate(work_p)
        A_p = A
        TAU_p_mfi = -99.0_wp
        call mfi_dgehrd(A_p, ilo=2, ihi=N, tau=TAU_p_mfi, info=info_p)
        call assert(info_p == 0 .and. &
                    all(abs(A_p - A_p_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(TAU_p_mfi - TAU_p_rf) < sqrt(epsilon(1.0_wp))), &
                    "partial-range results differ for mfi_dgehrd")
    end block

    ! n=0 is a valid empty problem
    block
        real(REAL64) :: A0(0,0), TAU0(0)
        integer :: info0
        call mfi_dgehrd(A0, tau=TAU0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_dgehrd")
    end block

    ! A partial-range tau shorter than n-1 is still rejected
    block
        real(REAL64) :: TAU_p_short(1)
        integer :: info0
        TAU_p_short = 0.0_wp
        A_in = A
        call mfi_dgehrd(A_in, ilo=2, ihi=3, tau=TAU_p_short, info=info0)
        call assert(info0 == -1001, "short partial tau not rejected by mfi_dgehrd")
    end block

    ! Short tau and invalid ilo/ihi must be rejected (and A left untouched)
    block
        real(REAL64) :: TAU_short(0)
        integer :: info0
        A_in = A
        call mfi_dgehrd(A_in, tau=TAU_short, info=info0)
        call assert(info0 == -1001 .and. all(A_in == A), "short tau not rejected by mfi_dgehrd")
        A_in = A
        call mfi_dgehrd(A_in, ilo=3, ihi=1, info=info0)
        call assert(info0 == -1001 .and. all(A_in == A), "invalid ilo/ihi not rejected by mfi_dgehrd")
        A_in = A
        call mfi_dgehrd(A_in, ilo=0, info=info0)
        call assert(info0 == -1001 .and. all(A_in == A), "ilo<1 not rejected by mfi_dgehrd")
        A_in = A
        call mfi_dgehrd(A_in, ihi=N+1, info=info0)
        call assert(info0 == -1001 .and. all(A_in == A), "ihi>n not rejected by mfi_dgehrd")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_cgehrd_gpu
    use f77_lapack, only: cgehrd, f77_gehrd
    use mfi_blas
    use mfi_lapack, only: mfi_gehrd, mfi_cgehrd

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    complex(REAL32) :: A(N,N), A_in(N,N), A_rf(N,N)
    complex(REAL32) :: TAU(N-1), TAU_rf(N-1), TAU_mfi(N-1)
    complex(REAL32), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    ! General matrix
    A = reshape([1.0_wp, 3.0_wp, 2.0_wp, &
                 4.0_wp, 2.0_wp, 1.0_wp, &
                 2.0_wp, 5.0_wp, 3.0_wp], [N,N])

    ! Test f77 interface - workspace query and actual call
    A_in = A
    allocate(work(1))
    lwork = -1
    call cgehrd(N, 1, N, A_in, N, TAU, work, lwork, info)
    call assert(info == 0, "workspace query failed for cgehrd")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    call cgehrd(N, 1, N, A_in, N, TAU_rf, work, lwork, info_rf)
    A_rf = A_in
    call assert(info_rf == 0, "f77 cgehrd failed")
    deallocate(work)

    ! Test mfi interface (tau present)
    A_in = A
    call mfi_cgehrd(A_in, tau=TAU_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(TAU_mfi - TAU_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_cgehrd")

    ! Generic entry, tau omitted
    A_in = A
    call mfi_gehrd(A_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_gehrd without tau")

    ! Partial range: LAPACK still uses the full tau(n-1)
    block
        complex(REAL32) :: A_p(N,N), A_p_rf(N,N)
        complex(REAL32) :: TAU_p(N-1), TAU_p_rf(N-1), TAU_p_mfi(N-1)
        complex(REAL32), allocatable :: work_p(:)
        integer :: lw, info_p
        A_p = A
        allocate(work_p(1))
        lw = -1
        call cgehrd(N, 2, N, A_p, N, TAU_p, work_p, lw, info)
        call assert(info == 0, "workspace query failed for cgehrd (ilo=2)")
        lw = int(real(work_p(1), wp))
        deallocate(work_p)
        allocate(work_p(max(1, lw)))
        A_p = A
        TAU_p_rf = -99.0_wp
        call cgehrd(N, 2, N, A_p, N, TAU_p_rf, work_p, lw, info_p)
        A_p_rf = A_p
        call assert(info_p == 0, "f77 cgehrd failed (ilo=2)")
        deallocate(work_p)
        A_p = A
        TAU_p_mfi = -99.0_wp
        call mfi_cgehrd(A_p, ilo=2, ihi=N, tau=TAU_p_mfi, info=info_p)
        call assert(info_p == 0 .and. &
                    all(abs(A_p - A_p_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(TAU_p_mfi - TAU_p_rf) < sqrt(epsilon(1.0_wp))), &
                    "partial-range results differ for mfi_cgehrd")
    end block

    ! n=0 is a valid empty problem
    block
        complex(REAL32) :: A0(0,0), TAU0(0)
        integer :: info0
        call mfi_cgehrd(A0, tau=TAU0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_cgehrd")
    end block

    ! A partial-range tau shorter than n-1 is still rejected
    block
        complex(REAL32) :: TAU_p_short(1)
        integer :: info0
        TAU_p_short = 0.0_wp
        A_in = A
        call mfi_cgehrd(A_in, ilo=2, ihi=3, tau=TAU_p_short, info=info0)
        call assert(info0 == -1001, "short partial tau not rejected by mfi_cgehrd")
    end block

    ! Short tau and invalid ilo/ihi must be rejected (and A left untouched)
    block
        complex(REAL32) :: TAU_short(0)
        integer :: info0
        A_in = A
        call mfi_cgehrd(A_in, tau=TAU_short, info=info0)
        call assert(info0 == -1001 .and. all(A_in == A), "short tau not rejected by mfi_cgehrd")
        A_in = A
        call mfi_cgehrd(A_in, ilo=3, ihi=1, info=info0)
        call assert(info0 == -1001 .and. all(A_in == A), "invalid ilo/ihi not rejected by mfi_cgehrd")
        A_in = A
        call mfi_cgehrd(A_in, ilo=0, info=info0)
        call assert(info0 == -1001 .and. all(A_in == A), "ilo<1 not rejected by mfi_cgehrd")
        A_in = A
        call mfi_cgehrd(A_in, ihi=N+1, info=info0)
        call assert(info0 == -1001 .and. all(A_in == A), "ihi>n not rejected by mfi_cgehrd")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zgehrd_gpu
    use f77_lapack, only: zgehrd, f77_gehrd
    use mfi_blas
    use mfi_lapack, only: mfi_gehrd, mfi_zgehrd

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    complex(REAL64) :: A(N,N), A_in(N,N), A_rf(N,N)
    complex(REAL64) :: TAU(N-1), TAU_rf(N-1), TAU_mfi(N-1)
    complex(REAL64), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    ! General matrix
    A = reshape([1.0_wp, 3.0_wp, 2.0_wp, &
                 4.0_wp, 2.0_wp, 1.0_wp, &
                 2.0_wp, 5.0_wp, 3.0_wp], [N,N])

    ! Test f77 interface - workspace query and actual call
    A_in = A
    allocate(work(1))
    lwork = -1
    call zgehrd(N, 1, N, A_in, N, TAU, work, lwork, info)
    call assert(info == 0, "workspace query failed for zgehrd")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    call zgehrd(N, 1, N, A_in, N, TAU_rf, work, lwork, info_rf)
    A_rf = A_in
    call assert(info_rf == 0, "f77 zgehrd failed")
    deallocate(work)

    ! Test mfi interface (tau present)
    A_in = A
    call mfi_zgehrd(A_in, tau=TAU_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(TAU_mfi - TAU_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_zgehrd")

    ! Generic entry, tau omitted
    A_in = A
    call mfi_gehrd(A_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_gehrd without tau")

    ! Partial range: LAPACK still uses the full tau(n-1)
    block
        complex(REAL64) :: A_p(N,N), A_p_rf(N,N)
        complex(REAL64) :: TAU_p(N-1), TAU_p_rf(N-1), TAU_p_mfi(N-1)
        complex(REAL64), allocatable :: work_p(:)
        integer :: lw, info_p
        A_p = A
        allocate(work_p(1))
        lw = -1
        call zgehrd(N, 2, N, A_p, N, TAU_p, work_p, lw, info)
        call assert(info == 0, "workspace query failed for zgehrd (ilo=2)")
        lw = int(real(work_p(1), wp))
        deallocate(work_p)
        allocate(work_p(max(1, lw)))
        A_p = A
        TAU_p_rf = -99.0_wp
        call zgehrd(N, 2, N, A_p, N, TAU_p_rf, work_p, lw, info_p)
        A_p_rf = A_p
        call assert(info_p == 0, "f77 zgehrd failed (ilo=2)")
        deallocate(work_p)
        A_p = A
        TAU_p_mfi = -99.0_wp
        call mfi_zgehrd(A_p, ilo=2, ihi=N, tau=TAU_p_mfi, info=info_p)
        call assert(info_p == 0 .and. &
                    all(abs(A_p - A_p_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(TAU_p_mfi - TAU_p_rf) < sqrt(epsilon(1.0_wp))), &
                    "partial-range results differ for mfi_zgehrd")
    end block

    ! n=0 is a valid empty problem
    block
        complex(REAL64) :: A0(0,0), TAU0(0)
        integer :: info0
        call mfi_zgehrd(A0, tau=TAU0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_zgehrd")
    end block

    ! A partial-range tau shorter than n-1 is still rejected
    block
        complex(REAL64) :: TAU_p_short(1)
        integer :: info0
        TAU_p_short = 0.0_wp
        A_in = A
        call mfi_zgehrd(A_in, ilo=2, ihi=3, tau=TAU_p_short, info=info0)
        call assert(info0 == -1001, "short partial tau not rejected by mfi_zgehrd")
    end block

    ! Short tau and invalid ilo/ihi must be rejected (and A left untouched)
    block
        complex(REAL64) :: TAU_short(0)
        integer :: info0
        A_in = A
        call mfi_zgehrd(A_in, tau=TAU_short, info=info0)
        call assert(info0 == -1001 .and. all(A_in == A), "short tau not rejected by mfi_zgehrd")
        A_in = A
        call mfi_zgehrd(A_in, ilo=3, ihi=1, info=info0)
        call assert(info0 == -1001 .and. all(A_in == A), "invalid ilo/ihi not rejected by mfi_zgehrd")
        A_in = A
        call mfi_zgehrd(A_in, ilo=0, info=info0)
        call assert(info0 == -1001 .and. all(A_in == A), "ilo<1 not rejected by mfi_zgehrd")
        A_in = A
        call mfi_zgehrd(A_in, ihi=N+1, info=info0)
        call assert(info0 == -1001 .and. all(A_in == A), "ihi>n not rejected by mfi_zgehrd")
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


