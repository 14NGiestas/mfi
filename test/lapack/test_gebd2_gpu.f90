  program test_gebd2_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sgebd2, dgebd2, cgebd2, zgebd2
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
 call test_sgebd2_gpu 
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
        "testing [31ms[0m mfi_gebd2 ([32mGPU[0m) against [31msgebd2[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dgebd2_gpu 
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
        "testing [32md[0m mfi_gebd2 ([32mGPU[0m) against [32mdgebd2[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cgebd2_gpu 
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
        "testing [34mc[0m mfi_gebd2 ([32mGPU[0m) against [34mcgebd2[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zgebd2_gpu 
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
        "testing [33mz[0m mfi_gebd2 ([32mGPU[0m) against [33mzgebd2[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sgebd2_gpu
    use f77_lapack, only: sgebd2
    use mfi_blas
    use mfi_lapack, only: mfi_gebd2

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 5, N = 3, MN = min(M,N)
    real(REAL32) :: A(M,N), A_rf(M,N), A_mfi(M,N)
    real(REAL32) :: D(MN), D_rf(MN), E(MN), E_rf(MN)
    real(REAL32) :: TAUQ(MN), TAUQ_rf(MN), TAUP(MN), TAUP_rf(MN)
    real(REAL32) :: work_rf(max(M,N))
    real(REAL32) :: tol
    integer :: info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    do j = 1, N
        do i = 1, M
            A(i,j) = 1.0_wp / real(i + j, wp)
        end do
    end do

    ! Reference (E has min(m,n)-1 meaningful entries, TAUP min(m,n)-1)
    A_rf = A
    D_rf = 0.0_wp
    E_rf = 0.0_wp
    TAUQ_rf = 0.0_wp
    TAUP_rf = 0.0_wp
    call sgebd2(M, N, A_rf, M, D_rf, E_rf, TAUQ_rf, TAUP_rf, work_rf, info_rf)
    call assert(info_rf == 0, "f77 sgebd2 failed")

    ! mfi
    A_mfi = A
    D = 0.0_wp
    E = 0.0_wp
    TAUQ = 0.0_wp
    TAUP = 0.0_wp
    call mfi_gebd2(A_mfi, D, E, TAUQ, TAUP, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(A_mfi - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))) .and. &
        all(abs(D - D_rf) <= tol * max(1.0_wp, maxval(abs(D_rf)))) .and. &
        all(abs(E(1:MN-1) - E_rf(1:MN-1)) <= tol * max(1.0_wp, maxval(abs(E_rf)))) .and. &
        all(abs(TAUQ - TAUQ_rf) <= tol * max(1.0_wp, maxval(abs(TAUQ_rf)))) .and. &
        all(abs(TAUP(1:MN-1) - TAUP_rf(1:MN-1)) <= tol * max(1.0_wp, maxval(abs(TAUP_rf)))), &
        "different results for mfi_gebd2")

    ! Error paths
    A_mfi = A
    call mfi_gebd2(A_mfi, D(1:MN-1), E, TAUQ, TAUP, info=info_mfi)
    call assert(info_mfi == -1001, "short d not rejected by mfi_gebd2")
    call mfi_gebd2(A_mfi, D, E, TAUQ(1:MN-1), TAUP, info=info_mfi)
    call assert(info_mfi == -1001, "short tauq not rejected by mfi_gebd2")
    call mfi_gebd2(A_mfi, D, E, TAUQ, TAUP(1:MN-1), info=info_mfi)
    call assert(info_mfi == -1001, "short taup not rejected by mfi_gebd2")
    call mfi_gebd2(A_mfi, D, E(1:MN-2), TAUQ, TAUP, info=info_mfi)
    call assert(info_mfi == -1001, "short e not rejected by mfi_gebd2")

    call mfi_gebd2(A(1:0,1:0), D(1:0), E(1:0), TAUQ(1:0), TAUP(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_gebd2")
    call assert(all(abs(A_mfi - A) <= tol * max(1.0_wp, maxval(abs(A)))), &
        "a modified by mfi_gebd2 on error")

    call mfi_force_cpu()
end subroutine
subroutine test_dgebd2_gpu
    use f77_lapack, only: dgebd2
    use mfi_blas
    use mfi_lapack, only: mfi_gebd2

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 5, N = 3, MN = min(M,N)
    real(REAL64) :: A(M,N), A_rf(M,N), A_mfi(M,N)
    real(REAL64) :: D(MN), D_rf(MN), E(MN), E_rf(MN)
    real(REAL64) :: TAUQ(MN), TAUQ_rf(MN), TAUP(MN), TAUP_rf(MN)
    real(REAL64) :: work_rf(max(M,N))
    real(REAL64) :: tol
    integer :: info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    do j = 1, N
        do i = 1, M
            A(i,j) = 1.0_wp / real(i + j, wp)
        end do
    end do

    ! Reference (E has min(m,n)-1 meaningful entries, TAUP min(m,n)-1)
    A_rf = A
    D_rf = 0.0_wp
    E_rf = 0.0_wp
    TAUQ_rf = 0.0_wp
    TAUP_rf = 0.0_wp
    call dgebd2(M, N, A_rf, M, D_rf, E_rf, TAUQ_rf, TAUP_rf, work_rf, info_rf)
    call assert(info_rf == 0, "f77 dgebd2 failed")

    ! mfi
    A_mfi = A
    D = 0.0_wp
    E = 0.0_wp
    TAUQ = 0.0_wp
    TAUP = 0.0_wp
    call mfi_gebd2(A_mfi, D, E, TAUQ, TAUP, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(A_mfi - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))) .and. &
        all(abs(D - D_rf) <= tol * max(1.0_wp, maxval(abs(D_rf)))) .and. &
        all(abs(E(1:MN-1) - E_rf(1:MN-1)) <= tol * max(1.0_wp, maxval(abs(E_rf)))) .and. &
        all(abs(TAUQ - TAUQ_rf) <= tol * max(1.0_wp, maxval(abs(TAUQ_rf)))) .and. &
        all(abs(TAUP(1:MN-1) - TAUP_rf(1:MN-1)) <= tol * max(1.0_wp, maxval(abs(TAUP_rf)))), &
        "different results for mfi_gebd2")

    ! Error paths
    A_mfi = A
    call mfi_gebd2(A_mfi, D(1:MN-1), E, TAUQ, TAUP, info=info_mfi)
    call assert(info_mfi == -1001, "short d not rejected by mfi_gebd2")
    call mfi_gebd2(A_mfi, D, E, TAUQ(1:MN-1), TAUP, info=info_mfi)
    call assert(info_mfi == -1001, "short tauq not rejected by mfi_gebd2")
    call mfi_gebd2(A_mfi, D, E, TAUQ, TAUP(1:MN-1), info=info_mfi)
    call assert(info_mfi == -1001, "short taup not rejected by mfi_gebd2")
    call mfi_gebd2(A_mfi, D, E(1:MN-2), TAUQ, TAUP, info=info_mfi)
    call assert(info_mfi == -1001, "short e not rejected by mfi_gebd2")

    call mfi_gebd2(A(1:0,1:0), D(1:0), E(1:0), TAUQ(1:0), TAUP(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_gebd2")
    call assert(all(abs(A_mfi - A) <= tol * max(1.0_wp, maxval(abs(A)))), &
        "a modified by mfi_gebd2 on error")

    call mfi_force_cpu()
end subroutine
subroutine test_cgebd2_gpu
    use f77_lapack, only: cgebd2
    use mfi_blas
    use mfi_lapack, only: mfi_gebd2

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 5, N = 3, MN = min(M,N)
    complex(REAL32) :: A(M,N), A_rf(M,N), A_mfi(M,N)
    real(REAL32) :: D(MN), D_rf(MN), E(MN), E_rf(MN)
    complex(REAL32) :: TAUQ(MN), TAUQ_rf(MN), TAUP(MN), TAUP_rf(MN)
    complex(REAL32) :: work_rf(max(M,N))
    real(REAL32) :: tol
    integer :: info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    do j = 1, N
        do i = 1, M
            A(i,j) = 1.0_wp / real(i + j, wp)
        end do
    end do
    A(1,2) = cmplx(0.5_wp, 0.25_wp, wp)
    A(3,1) = cmplx(-0.75_wp, 0.5_wp, wp)

    ! Reference (E has min(m,n)-1 meaningful entries, TAUP min(m,n)-1)
    A_rf = A
    D_rf = 0.0_wp
    E_rf = 0.0_wp
    TAUQ_rf = 0.0_wp
    TAUP_rf = 0.0_wp
    call cgebd2(M, N, A_rf, M, D_rf, E_rf, TAUQ_rf, TAUP_rf, work_rf, info_rf)
    call assert(info_rf == 0, "f77 cgebd2 failed")

    ! mfi
    A_mfi = A
    D = 0.0_wp
    E = 0.0_wp
    TAUQ = 0.0_wp
    TAUP = 0.0_wp
    call mfi_gebd2(A_mfi, D, E, TAUQ, TAUP, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(A_mfi - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))) .and. &
        all(abs(D - D_rf) <= tol * max(1.0_wp, maxval(abs(D_rf)))) .and. &
        all(abs(E(1:MN-1) - E_rf(1:MN-1)) <= tol * max(1.0_wp, maxval(abs(E_rf)))) .and. &
        all(abs(TAUQ - TAUQ_rf) <= tol * max(1.0_wp, maxval(abs(TAUQ_rf)))) .and. &
        all(abs(TAUP(1:MN-1) - TAUP_rf(1:MN-1)) <= tol * max(1.0_wp, maxval(abs(TAUP_rf)))), &
        "different results for mfi_gebd2")

    ! Error paths
    A_mfi = A
    call mfi_gebd2(A_mfi, D(1:MN-1), E, TAUQ, TAUP, info=info_mfi)
    call assert(info_mfi == -1001, "short d not rejected by mfi_gebd2")
    call mfi_gebd2(A_mfi, D, E, TAUQ(1:MN-1), TAUP, info=info_mfi)
    call assert(info_mfi == -1001, "short tauq not rejected by mfi_gebd2")
    call mfi_gebd2(A_mfi, D, E, TAUQ, TAUP(1:MN-1), info=info_mfi)
    call assert(info_mfi == -1001, "short taup not rejected by mfi_gebd2")
    call mfi_gebd2(A_mfi, D, E(1:MN-2), TAUQ, TAUP, info=info_mfi)
    call assert(info_mfi == -1001, "short e not rejected by mfi_gebd2")

    call mfi_gebd2(A(1:0,1:0), D(1:0), E(1:0), TAUQ(1:0), TAUP(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_gebd2")
    call assert(all(abs(A_mfi - A) <= tol * max(1.0_wp, maxval(abs(A)))), &
        "a modified by mfi_gebd2 on error")

    call mfi_force_cpu()
end subroutine
subroutine test_zgebd2_gpu
    use f77_lapack, only: zgebd2
    use mfi_blas
    use mfi_lapack, only: mfi_gebd2

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 5, N = 3, MN = min(M,N)
    complex(REAL64) :: A(M,N), A_rf(M,N), A_mfi(M,N)
    real(REAL64) :: D(MN), D_rf(MN), E(MN), E_rf(MN)
    complex(REAL64) :: TAUQ(MN), TAUQ_rf(MN), TAUP(MN), TAUP_rf(MN)
    complex(REAL64) :: work_rf(max(M,N))
    real(REAL64) :: tol
    integer :: info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    do j = 1, N
        do i = 1, M
            A(i,j) = 1.0_wp / real(i + j, wp)
        end do
    end do
    A(1,2) = cmplx(0.5_wp, 0.25_wp, wp)
    A(3,1) = cmplx(-0.75_wp, 0.5_wp, wp)

    ! Reference (E has min(m,n)-1 meaningful entries, TAUP min(m,n)-1)
    A_rf = A
    D_rf = 0.0_wp
    E_rf = 0.0_wp
    TAUQ_rf = 0.0_wp
    TAUP_rf = 0.0_wp
    call zgebd2(M, N, A_rf, M, D_rf, E_rf, TAUQ_rf, TAUP_rf, work_rf, info_rf)
    call assert(info_rf == 0, "f77 zgebd2 failed")

    ! mfi
    A_mfi = A
    D = 0.0_wp
    E = 0.0_wp
    TAUQ = 0.0_wp
    TAUP = 0.0_wp
    call mfi_gebd2(A_mfi, D, E, TAUQ, TAUP, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(A_mfi - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))) .and. &
        all(abs(D - D_rf) <= tol * max(1.0_wp, maxval(abs(D_rf)))) .and. &
        all(abs(E(1:MN-1) - E_rf(1:MN-1)) <= tol * max(1.0_wp, maxval(abs(E_rf)))) .and. &
        all(abs(TAUQ - TAUQ_rf) <= tol * max(1.0_wp, maxval(abs(TAUQ_rf)))) .and. &
        all(abs(TAUP(1:MN-1) - TAUP_rf(1:MN-1)) <= tol * max(1.0_wp, maxval(abs(TAUP_rf)))), &
        "different results for mfi_gebd2")

    ! Error paths
    A_mfi = A
    call mfi_gebd2(A_mfi, D(1:MN-1), E, TAUQ, TAUP, info=info_mfi)
    call assert(info_mfi == -1001, "short d not rejected by mfi_gebd2")
    call mfi_gebd2(A_mfi, D, E, TAUQ(1:MN-1), TAUP, info=info_mfi)
    call assert(info_mfi == -1001, "short tauq not rejected by mfi_gebd2")
    call mfi_gebd2(A_mfi, D, E, TAUQ, TAUP(1:MN-1), info=info_mfi)
    call assert(info_mfi == -1001, "short taup not rejected by mfi_gebd2")
    call mfi_gebd2(A_mfi, D, E(1:MN-2), TAUQ, TAUP, info=info_mfi)
    call assert(info_mfi == -1001, "short e not rejected by mfi_gebd2")

    call mfi_gebd2(A(1:0,1:0), D(1:0), E(1:0), TAUQ(1:0), TAUP(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_gebd2")
    call assert(all(abs(A_mfi - A) <= tol * max(1.0_wp, maxval(abs(A)))), &
        "a modified by mfi_gebd2 on error")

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


