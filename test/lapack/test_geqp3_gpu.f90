  program test_geqp3_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sgeqp3, dgeqp3, cgeqp3, zgeqp3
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
 call test_sgeqp3_gpu 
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
        "testing [31ms[0m mfi_geqp3 ([32mGPU[0m) against [31msgeqp3[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dgeqp3_gpu 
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
        "testing [32md[0m mfi_geqp3 ([32mGPU[0m) against [32mdgeqp3[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cgeqp3_gpu 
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
        "testing [34mc[0m mfi_geqp3 ([32mGPU[0m) against [34mcgeqp3[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zgeqp3_gpu 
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
        "testing [33mz[0m mfi_geqp3 ([32mGPU[0m) against [33mzgeqp3[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sgeqp3_gpu
    use mfi_blas
    integer, parameter :: wp = REAL32
    real(REAL32) :: A(4,3), A_w(2,4)
    integer :: info_mfi

    call mfi_force_gpu()

    A = reshape([cmplx(1.0_wp, 0.5_wp, wp), cmplx(4.0_wp, -1.0_wp, wp), &
                 cmplx(7.0_wp, 2.0_wp, wp), cmplx(1.0_wp, 0.0_wp, wp), &
                 cmplx(2.0_wp, 1.0_wp, wp), cmplx(5.0_wp, 0.0_wp, wp), &
                 cmplx(8.0_wp, -1.0_wp, wp), cmplx(0.0_wp, 1.0_wp, wp), &
                 cmplx(3.0_wp, 0.0_wp, wp), cmplx(6.0_wp, -2.0_wp, wp), &
                 cmplx(10.0_wp, 1.0_wp, wp), cmplx(1.0_wp, 0.0_wp, wp)], [4,3])

    ! Tall matrix, free columns
    call check_geqp3_sgeqp3(A, [0, 0, 0])

    ! Pinned columns (a nonzero entry forces that column to the front)
    call check_geqp3_sgeqp3(A, [0, 2, 0])

    ! Wide matrix (m < n)
    A_w = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(3.0_wp, 0.0_wp, wp), &
                   cmplx(2.0_wp, -1.0_wp, wp), cmplx(5.0_wp, 1.0_wp, wp), &
                   cmplx(4.0_wp, 0.0_wp, wp), cmplx(6.0_wp, -1.0_wp, wp), &
                   cmplx(0.0_wp, 2.0_wp, wp), cmplx(1.0_wp, 0.0_wp, wp)], [2,4])
    call check_geqp3_sgeqp3(A_w, [0, 0, 0, 0])

    ! Short tau must be rejected
    block
        real(REAL32) :: A_in(4,3), TAU_short(1)
        A_in = A(1:4,1:3)
        TAU_short = 0.0_wp
        call mfi_sgeqp3(A_in, tau=TAU_short, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "short tau not rejected by mfi_sgeqp3")
    end block

    ! Short jpvt must be rejected
    block
        real(REAL32) :: A_in(4,3)
        integer :: JPVT_bad(1)
        A_in = A(1:4,1:3)
        JPVT_bad = 0
        call mfi_sgeqp3(A_in, JPVT_bad, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "short jpvt not rejected by mfi_sgeqp3")
    end block

    ! n=0 and n=1 are valid
    block
        real(REAL32) :: A0(0,0), A1(1,1), TAU1(1)
        integer :: info0
        call mfi_sgeqp3(A0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_sgeqp3")
        A1 = 2.0_wp
        TAU1 = 0.0_wp
        call mfi_sgeqp3(A1, tau=TAU1, info=info0)
        call assert(info0 == 0, "n=1 should succeed for mfi_sgeqp3")
    end block

    call mfi_force_cpu()
end subroutine

subroutine check_geqp3_sgeqp3(A, JPVT)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: A(:,:)
    integer, intent(in) :: JPVT(:)
    integer :: M, N, K
    real(REAL32) :: A_in(size(A,1),size(A,2)), A_rf(size(A,1),size(A,2))
    real(REAL32) :: TAU_rf(min(size(A,1),size(A,2))), TAU_mfi(min(size(A,1),size(A,2)))
    integer :: JPVT_rf(size(JPVT)), JPVT_mfi(size(JPVT))
    real(REAL32), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork
    M = size(A,1)
    N = size(A,2)
    K = min(M,N)

    A_in = A
    JPVT_rf = JPVT
    allocate(work(1))
    lwork = -1
    call sgeqp3(M, N, A_in, M, JPVT_rf, TAU_rf, work, lwork, info)
    call assert(info == 0, "workspace query failed for sgeqp3")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    JPVT_rf = JPVT
    call sgeqp3(M, N, A_in, M, JPVT_rf, TAU_rf, work, lwork, info)
    A_rf = A_in
    info_rf = info
    deallocate(work)
    call assert(info_rf == 0, "f77 sgeqp3 failed")

    ! jpvt present, tau omitted
    A_in = A
    JPVT_mfi = JPVT
    call mfi_sgeqp3(A_in, JPVT_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(JPVT_mfi == JPVT_rf), "different results for mfi_sgeqp3")

    ! full form
    A_in = A
    JPVT_mfi = JPVT
    TAU_mfi = 0.0_wp
    call mfi_geqp3(A_in, JPVT_mfi, TAU_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(JPVT_mfi == JPVT_rf) .and. &
                all(abs(TAU_mfi - TAU_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_geqp3")

    ! jpvt and tau omitted (internal allocation, JPVT starts at zero)
    if (all(JPVT == 0)) then
        A_in = A
        call mfi_sgeqp3(A_in, info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))), &
                    "different results for mfi_sgeqp3 without jpvt/tau")
    end if
end subroutine
subroutine test_dgeqp3_gpu
    use mfi_blas
    integer, parameter :: wp = REAL64
    real(REAL64) :: A(4,3), A_w(2,4)
    integer :: info_mfi

    call mfi_force_gpu()

    A = reshape([cmplx(1.0_wp, 0.5_wp, wp), cmplx(4.0_wp, -1.0_wp, wp), &
                 cmplx(7.0_wp, 2.0_wp, wp), cmplx(1.0_wp, 0.0_wp, wp), &
                 cmplx(2.0_wp, 1.0_wp, wp), cmplx(5.0_wp, 0.0_wp, wp), &
                 cmplx(8.0_wp, -1.0_wp, wp), cmplx(0.0_wp, 1.0_wp, wp), &
                 cmplx(3.0_wp, 0.0_wp, wp), cmplx(6.0_wp, -2.0_wp, wp), &
                 cmplx(10.0_wp, 1.0_wp, wp), cmplx(1.0_wp, 0.0_wp, wp)], [4,3])

    ! Tall matrix, free columns
    call check_geqp3_dgeqp3(A, [0, 0, 0])

    ! Pinned columns (a nonzero entry forces that column to the front)
    call check_geqp3_dgeqp3(A, [0, 2, 0])

    ! Wide matrix (m < n)
    A_w = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(3.0_wp, 0.0_wp, wp), &
                   cmplx(2.0_wp, -1.0_wp, wp), cmplx(5.0_wp, 1.0_wp, wp), &
                   cmplx(4.0_wp, 0.0_wp, wp), cmplx(6.0_wp, -1.0_wp, wp), &
                   cmplx(0.0_wp, 2.0_wp, wp), cmplx(1.0_wp, 0.0_wp, wp)], [2,4])
    call check_geqp3_dgeqp3(A_w, [0, 0, 0, 0])

    ! Short tau must be rejected
    block
        real(REAL64) :: A_in(4,3), TAU_short(1)
        A_in = A(1:4,1:3)
        TAU_short = 0.0_wp
        call mfi_dgeqp3(A_in, tau=TAU_short, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "short tau not rejected by mfi_dgeqp3")
    end block

    ! Short jpvt must be rejected
    block
        real(REAL64) :: A_in(4,3)
        integer :: JPVT_bad(1)
        A_in = A(1:4,1:3)
        JPVT_bad = 0
        call mfi_dgeqp3(A_in, JPVT_bad, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "short jpvt not rejected by mfi_dgeqp3")
    end block

    ! n=0 and n=1 are valid
    block
        real(REAL64) :: A0(0,0), A1(1,1), TAU1(1)
        integer :: info0
        call mfi_dgeqp3(A0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_dgeqp3")
        A1 = 2.0_wp
        TAU1 = 0.0_wp
        call mfi_dgeqp3(A1, tau=TAU1, info=info0)
        call assert(info0 == 0, "n=1 should succeed for mfi_dgeqp3")
    end block

    call mfi_force_cpu()
end subroutine

subroutine check_geqp3_dgeqp3(A, JPVT)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: A(:,:)
    integer, intent(in) :: JPVT(:)
    integer :: M, N, K
    real(REAL64) :: A_in(size(A,1),size(A,2)), A_rf(size(A,1),size(A,2))
    real(REAL64) :: TAU_rf(min(size(A,1),size(A,2))), TAU_mfi(min(size(A,1),size(A,2)))
    integer :: JPVT_rf(size(JPVT)), JPVT_mfi(size(JPVT))
    real(REAL64), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork
    M = size(A,1)
    N = size(A,2)
    K = min(M,N)

    A_in = A
    JPVT_rf = JPVT
    allocate(work(1))
    lwork = -1
    call dgeqp3(M, N, A_in, M, JPVT_rf, TAU_rf, work, lwork, info)
    call assert(info == 0, "workspace query failed for dgeqp3")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    JPVT_rf = JPVT
    call dgeqp3(M, N, A_in, M, JPVT_rf, TAU_rf, work, lwork, info)
    A_rf = A_in
    info_rf = info
    deallocate(work)
    call assert(info_rf == 0, "f77 dgeqp3 failed")

    ! jpvt present, tau omitted
    A_in = A
    JPVT_mfi = JPVT
    call mfi_dgeqp3(A_in, JPVT_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(JPVT_mfi == JPVT_rf), "different results for mfi_dgeqp3")

    ! full form
    A_in = A
    JPVT_mfi = JPVT
    TAU_mfi = 0.0_wp
    call mfi_geqp3(A_in, JPVT_mfi, TAU_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(JPVT_mfi == JPVT_rf) .and. &
                all(abs(TAU_mfi - TAU_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_geqp3")

    ! jpvt and tau omitted (internal allocation, JPVT starts at zero)
    if (all(JPVT == 0)) then
        A_in = A
        call mfi_dgeqp3(A_in, info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))), &
                    "different results for mfi_dgeqp3 without jpvt/tau")
    end if
end subroutine
subroutine test_cgeqp3_gpu
    use mfi_blas
    integer, parameter :: wp = REAL32
    complex(REAL32) :: A(4,3), A_w(2,4)
    integer :: info_mfi

    call mfi_force_gpu()

    A = reshape([cmplx(1.0_wp, 0.5_wp, wp), cmplx(4.0_wp, -1.0_wp, wp), &
                 cmplx(7.0_wp, 2.0_wp, wp), cmplx(1.0_wp, 0.0_wp, wp), &
                 cmplx(2.0_wp, 1.0_wp, wp), cmplx(5.0_wp, 0.0_wp, wp), &
                 cmplx(8.0_wp, -1.0_wp, wp), cmplx(0.0_wp, 1.0_wp, wp), &
                 cmplx(3.0_wp, 0.0_wp, wp), cmplx(6.0_wp, -2.0_wp, wp), &
                 cmplx(10.0_wp, 1.0_wp, wp), cmplx(1.0_wp, 0.0_wp, wp)], [4,3])

    ! Tall matrix, free columns
    call check_geqp3_cgeqp3(A, [0, 0, 0])

    ! Pinned columns (a nonzero entry forces that column to the front)
    call check_geqp3_cgeqp3(A, [0, 2, 0])

    ! Wide matrix (m < n)
    A_w = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(3.0_wp, 0.0_wp, wp), &
                   cmplx(2.0_wp, -1.0_wp, wp), cmplx(5.0_wp, 1.0_wp, wp), &
                   cmplx(4.0_wp, 0.0_wp, wp), cmplx(6.0_wp, -1.0_wp, wp), &
                   cmplx(0.0_wp, 2.0_wp, wp), cmplx(1.0_wp, 0.0_wp, wp)], [2,4])
    call check_geqp3_cgeqp3(A_w, [0, 0, 0, 0])

    ! Short tau must be rejected
    block
        complex(REAL32) :: A_in(4,3), TAU_short(1)
        A_in = A(1:4,1:3)
        TAU_short = 0.0_wp
        call mfi_cgeqp3(A_in, tau=TAU_short, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "short tau not rejected by mfi_cgeqp3")
    end block

    ! Short jpvt must be rejected
    block
        complex(REAL32) :: A_in(4,3)
        integer :: JPVT_bad(1)
        A_in = A(1:4,1:3)
        JPVT_bad = 0
        call mfi_cgeqp3(A_in, JPVT_bad, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "short jpvt not rejected by mfi_cgeqp3")
    end block

    ! n=0 and n=1 are valid
    block
        complex(REAL32) :: A0(0,0), A1(1,1), TAU1(1)
        integer :: info0
        call mfi_cgeqp3(A0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_cgeqp3")
        A1 = 2.0_wp
        TAU1 = 0.0_wp
        call mfi_cgeqp3(A1, tau=TAU1, info=info0)
        call assert(info0 == 0, "n=1 should succeed for mfi_cgeqp3")
    end block

    call mfi_force_cpu()
end subroutine

subroutine check_geqp3_cgeqp3(A, JPVT)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: A(:,:)
    integer, intent(in) :: JPVT(:)
    integer :: M, N, K
    complex(REAL32) :: A_in(size(A,1),size(A,2)), A_rf(size(A,1),size(A,2))
    complex(REAL32) :: TAU_rf(min(size(A,1),size(A,2))), TAU_mfi(min(size(A,1),size(A,2)))
    integer :: JPVT_rf(size(JPVT)), JPVT_mfi(size(JPVT))
    complex(REAL32), allocatable :: work(:)
    real(REAL32), allocatable :: rwork(:)
    integer :: info, info_rf, info_mfi, lwork
    M = size(A,1)
    N = size(A,2)
    K = min(M,N)

    A_in = A
    JPVT_rf = JPVT
    allocate(rwork(2*N))
    allocate(work(1))
    lwork = -1
    call cgeqp3(M, N, A_in, M, JPVT_rf, TAU_rf, work, lwork, rwork, info)
    call assert(info == 0, "workspace query failed for cgeqp3")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    JPVT_rf = JPVT
    call cgeqp3(M, N, A_in, M, JPVT_rf, TAU_rf, work, lwork, rwork, info)
    A_rf = A_in
    info_rf = info
    deallocate(work)
    deallocate(rwork)
    call assert(info_rf == 0, "f77 cgeqp3 failed")

    ! jpvt present, tau omitted
    A_in = A
    JPVT_mfi = JPVT
    call mfi_cgeqp3(A_in, JPVT_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(JPVT_mfi == JPVT_rf), "different results for mfi_cgeqp3")

    ! full form
    A_in = A
    JPVT_mfi = JPVT
    TAU_mfi = 0.0_wp
    call mfi_geqp3(A_in, JPVT_mfi, TAU_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(JPVT_mfi == JPVT_rf) .and. &
                all(abs(TAU_mfi - TAU_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_geqp3")

    ! jpvt and tau omitted (internal allocation, JPVT starts at zero)
    if (all(JPVT == 0)) then
        A_in = A
        call mfi_cgeqp3(A_in, info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))), &
                    "different results for mfi_cgeqp3 without jpvt/tau")
    end if
end subroutine
subroutine test_zgeqp3_gpu
    use mfi_blas
    integer, parameter :: wp = REAL64
    complex(REAL64) :: A(4,3), A_w(2,4)
    integer :: info_mfi

    call mfi_force_gpu()

    A = reshape([cmplx(1.0_wp, 0.5_wp, wp), cmplx(4.0_wp, -1.0_wp, wp), &
                 cmplx(7.0_wp, 2.0_wp, wp), cmplx(1.0_wp, 0.0_wp, wp), &
                 cmplx(2.0_wp, 1.0_wp, wp), cmplx(5.0_wp, 0.0_wp, wp), &
                 cmplx(8.0_wp, -1.0_wp, wp), cmplx(0.0_wp, 1.0_wp, wp), &
                 cmplx(3.0_wp, 0.0_wp, wp), cmplx(6.0_wp, -2.0_wp, wp), &
                 cmplx(10.0_wp, 1.0_wp, wp), cmplx(1.0_wp, 0.0_wp, wp)], [4,3])

    ! Tall matrix, free columns
    call check_geqp3_zgeqp3(A, [0, 0, 0])

    ! Pinned columns (a nonzero entry forces that column to the front)
    call check_geqp3_zgeqp3(A, [0, 2, 0])

    ! Wide matrix (m < n)
    A_w = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(3.0_wp, 0.0_wp, wp), &
                   cmplx(2.0_wp, -1.0_wp, wp), cmplx(5.0_wp, 1.0_wp, wp), &
                   cmplx(4.0_wp, 0.0_wp, wp), cmplx(6.0_wp, -1.0_wp, wp), &
                   cmplx(0.0_wp, 2.0_wp, wp), cmplx(1.0_wp, 0.0_wp, wp)], [2,4])
    call check_geqp3_zgeqp3(A_w, [0, 0, 0, 0])

    ! Short tau must be rejected
    block
        complex(REAL64) :: A_in(4,3), TAU_short(1)
        A_in = A(1:4,1:3)
        TAU_short = 0.0_wp
        call mfi_zgeqp3(A_in, tau=TAU_short, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "short tau not rejected by mfi_zgeqp3")
    end block

    ! Short jpvt must be rejected
    block
        complex(REAL64) :: A_in(4,3)
        integer :: JPVT_bad(1)
        A_in = A(1:4,1:3)
        JPVT_bad = 0
        call mfi_zgeqp3(A_in, JPVT_bad, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "short jpvt not rejected by mfi_zgeqp3")
    end block

    ! n=0 and n=1 are valid
    block
        complex(REAL64) :: A0(0,0), A1(1,1), TAU1(1)
        integer :: info0
        call mfi_zgeqp3(A0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_zgeqp3")
        A1 = 2.0_wp
        TAU1 = 0.0_wp
        call mfi_zgeqp3(A1, tau=TAU1, info=info0)
        call assert(info0 == 0, "n=1 should succeed for mfi_zgeqp3")
    end block

    call mfi_force_cpu()
end subroutine

subroutine check_geqp3_zgeqp3(A, JPVT)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: A(:,:)
    integer, intent(in) :: JPVT(:)
    integer :: M, N, K
    complex(REAL64) :: A_in(size(A,1),size(A,2)), A_rf(size(A,1),size(A,2))
    complex(REAL64) :: TAU_rf(min(size(A,1),size(A,2))), TAU_mfi(min(size(A,1),size(A,2)))
    integer :: JPVT_rf(size(JPVT)), JPVT_mfi(size(JPVT))
    complex(REAL64), allocatable :: work(:)
    real(REAL64), allocatable :: rwork(:)
    integer :: info, info_rf, info_mfi, lwork
    M = size(A,1)
    N = size(A,2)
    K = min(M,N)

    A_in = A
    JPVT_rf = JPVT
    allocate(rwork(2*N))
    allocate(work(1))
    lwork = -1
    call zgeqp3(M, N, A_in, M, JPVT_rf, TAU_rf, work, lwork, rwork, info)
    call assert(info == 0, "workspace query failed for zgeqp3")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    JPVT_rf = JPVT
    call zgeqp3(M, N, A_in, M, JPVT_rf, TAU_rf, work, lwork, rwork, info)
    A_rf = A_in
    info_rf = info
    deallocate(work)
    deallocate(rwork)
    call assert(info_rf == 0, "f77 zgeqp3 failed")

    ! jpvt present, tau omitted
    A_in = A
    JPVT_mfi = JPVT
    call mfi_zgeqp3(A_in, JPVT_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(JPVT_mfi == JPVT_rf), "different results for mfi_zgeqp3")

    ! full form
    A_in = A
    JPVT_mfi = JPVT
    TAU_mfi = 0.0_wp
    call mfi_geqp3(A_in, JPVT_mfi, TAU_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(JPVT_mfi == JPVT_rf) .and. &
                all(abs(TAU_mfi - TAU_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_geqp3")

    ! jpvt and tau omitted (internal allocation, JPVT starts at zero)
    if (all(JPVT == 0)) then
        A_in = A
        call mfi_zgeqp3(A_in, info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))), &
                    "different results for mfi_zgeqp3 without jpvt/tau")
    end if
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


