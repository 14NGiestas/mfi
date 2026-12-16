  program test_gebrd_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sgebrd, dgebrd, cgebrd, zgebrd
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
 call test_sgebrd_gpu 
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
        "testing [31ms[0m mfi_gebrd ([32mGPU[0m) against [31msgebrd[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dgebrd_gpu 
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
        "testing [32md[0m mfi_gebrd ([32mGPU[0m) against [32mdgebrd[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cgebrd_gpu 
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
        "testing [34mc[0m mfi_gebrd ([32mGPU[0m) against [34mcgebrd[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zgebrd_gpu 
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
        "testing [33mz[0m mfi_gebrd ([32mGPU[0m) against [33mzgebrd[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sgebrd_gpu
    use f77_lapack, only: sgebrd
    use mfi_blas
    use mfi_lapack, only: mfi_gebrd, mfi_sgebrd

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 4, N = 3, K = min(M,N)
    real(REAL32) :: A(M,N), A_in(M,N), A_rf(M,N)
    real(REAL32) :: D(K), E(K-1), D_rf(K), E_rf(K-1), D_mfi(K), E_mfi(K-1)
    real(REAL32) :: TAUQ(K), TAUP(K), TAUQ_rf(K), TAUP_rf(K), TAUQ_mfi(K), TAUP_mfi(K)
    real(REAL32), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork, i, j

    call mfi_force_gpu()

    do j = 1, N
        do i = 1, M
            A(i,j) = 1.0_wp/(real(i+j, wp))
        end do
    end do

    ! Test f77 interface - workspace query and actual call
    A_in = A
    allocate(work(1))
    lwork = -1
    call sgebrd(M, N, A_in, M, D, E, TAUQ, TAUP, work, lwork, info)
    call assert(info == 0, "workspace query failed for sgebrd")
    lwork = max(1, int(real(work(1), wp)))
    deallocate(work)
    allocate(work(lwork))
    A_in = A
    call sgebrd(M, N, A_in, M, D_rf, E_rf, TAUQ_rf, TAUP_rf, work, lwork, info_rf)
    A_rf = A_in
    call assert(info_rf == 0, "f77 sgebrd failed")
    deallocate(work)

    ! Test mfi interface (taus present)
    A_in = A
    call mfi_sgebrd(A_in, D_mfi, E_mfi, TAUQ_mfi, TAUP_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(D_rf)))) .and. &
                all(abs(E_mfi(1:K-1) - E_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(E_rf)))) .and. &
                all(abs(TAUQ_mfi - TAUQ_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(TAUP_mfi - TAUP_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(A_rf)))), &
                "different results for mfi_sgebrd")

    ! Generic entry, taus omitted
    A_in = A
    call mfi_gebrd(A_in, D_mfi, E_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(D_rf)))) .and. &
                all(abs(E_mfi(1:K-1) - E_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(E_rf)))) .and. &
                all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(A_rf)))), &
                "different results for mfi_gebrd without taus")

    ! Short d and short tau are rejected
    block
        real(REAL32) :: D_bad(1)
        real(REAL32) :: TQ_bad(1)
        integer :: info0
        D_bad = 0.0_wp
        TQ_bad = 0.0_wp
        A_in = A
        call mfi_sgebrd(A_in, D_bad, E_mfi, info=info0)
        call assert(info0 == -1001, "short d not rejected by mfi_sgebrd")
        A_in = A
        call mfi_sgebrd(A_in, D_mfi, E_mfi, tauq=TQ_bad, info=info0)
        call assert(info0 == -1001, "short tauq not rejected by mfi_sgebrd")
    end block

    ! Mixed presence of the taus
    A_in = A
    call mfi_sgebrd(A_in, D_mfi, E_mfi, taup=TAUP_mfi, info=info_mfi)
    call assert(info_mfi == info_rf, "taup-only call failed for mfi_sgebrd")
    A_in = A
    call mfi_sgebrd(A_in, D_mfi, E_mfi, tauq=TAUQ_mfi, info=info_mfi)
    call assert(info_mfi == info_rf, "tauq-only call failed for mfi_sgebrd")

    ! Wide matrix (M < N): TAUQ(K) is a zero sentinel and E is the subdiagonal
    block
        integer, parameter :: M2 = 3, N2 = 5, K2 = min(M2,N2)
        real(REAL32) :: A2(M2,N2), A2_in(M2,N2), A2_rf(M2,N2)
        real(REAL32) :: D2(K2), E2(K2-1), D2_rf(K2), E2_rf(K2-1)
        real(REAL32) :: TQ2(K2), TP2(K2), TQ2_rf(K2), TP2_rf(K2)
        real(REAL32), allocatable :: w2(:)
        integer :: i2, inf2, inf2_rf, lw2
        do j = 1, N2
            do i2 = 1, M2
                A2(i2,j) = 1.0_wp/(real(i2+j, wp))
            end do
        end do
        allocate(w2(1))
        lw2 = -1
        call sgebrd(M2, N2, A2_in, M2, D2, E2, TQ2, TP2, w2, lw2, inf2)
        lw2 = max(1, int(real(w2(1), wp)))
        deallocate(w2)
        allocate(w2(lw2))
        A2_in = A2
        call sgebrd(M2, N2, A2_in, M2, D2_rf, E2_rf, TQ2_rf, TP2_rf, w2, lw2, inf2_rf)
        A2_rf = A2_in
        deallocate(w2)
        call assert(inf2_rf == 0 .and. TQ2_rf(K2) == 0.0_wp, "wide reference sanity failed")
        A2_in = A2
        call mfi_sgebrd(A2_in, D2, E2, TQ2, TP2, info=inf2)
        call assert(inf2 == inf2_rf .and. &
                    all(abs(D2 - D2_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(D2_rf)))) .and. &
                    all(abs(E2(1:K2-1) - E2_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(E2_rf)))) .and. &
                    all(abs(TQ2 - TQ2_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(TP2 - TP2_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(A2_in - A2_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(A2_rf)))), &
                    "wide-matrix results differ for mfi_sgebrd")
    end block

    ! n=0
    block
        real(REAL32) :: A0(0,0), TQ0(0), TP0(0)
        real(REAL32) :: D0(0), E0(0)
        integer :: info0
        call mfi_sgebrd(A0, D0, E0, TQ0, TP0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_sgebrd")
    end block

    ! Boundary-length buffers are rejected
    block
        real(REAL32) :: D_bad(K-1), E_bad(K-2)
        real(REAL32) :: TQ_bad(K-1), TP_bad(K-1)
        integer :: info0
        D_bad = 0.0_wp
        E_bad = 0.0_wp
        TQ_bad = 0.0_wp
        TP_bad = 0.0_wp
        A_in = A
        call mfi_sgebrd(A_in, D_bad, E_mfi, info=info0)
        call assert(info0 == -1001 .and. all(A_in == A), "short d not rejected by mfi_sgebrd")
        A_in = A
        call mfi_sgebrd(A_in, D_mfi, E_bad, info=info0)
        call assert(info0 == -1001, "short e not rejected by mfi_sgebrd")
        A_in = A
        call mfi_sgebrd(A_in, D_mfi, E_mfi, tauq=TQ_bad, info=info0)
        call assert(info0 == -1001, "short tauq not rejected by mfi_sgebrd")
        A_in = A
        call mfi_sgebrd(A_in, D_mfi, E_mfi, taup=TP_bad, info=info0)
        call assert(info0 == -1001, "short taup not rejected by mfi_sgebrd")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dgebrd_gpu
    use f77_lapack, only: dgebrd
    use mfi_blas
    use mfi_lapack, only: mfi_gebrd, mfi_dgebrd

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 4, N = 3, K = min(M,N)
    real(REAL64) :: A(M,N), A_in(M,N), A_rf(M,N)
    real(REAL64) :: D(K), E(K-1), D_rf(K), E_rf(K-1), D_mfi(K), E_mfi(K-1)
    real(REAL64) :: TAUQ(K), TAUP(K), TAUQ_rf(K), TAUP_rf(K), TAUQ_mfi(K), TAUP_mfi(K)
    real(REAL64), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork, i, j

    call mfi_force_gpu()

    do j = 1, N
        do i = 1, M
            A(i,j) = 1.0_wp/(real(i+j, wp))
        end do
    end do

    ! Test f77 interface - workspace query and actual call
    A_in = A
    allocate(work(1))
    lwork = -1
    call dgebrd(M, N, A_in, M, D, E, TAUQ, TAUP, work, lwork, info)
    call assert(info == 0, "workspace query failed for dgebrd")
    lwork = max(1, int(real(work(1), wp)))
    deallocate(work)
    allocate(work(lwork))
    A_in = A
    call dgebrd(M, N, A_in, M, D_rf, E_rf, TAUQ_rf, TAUP_rf, work, lwork, info_rf)
    A_rf = A_in
    call assert(info_rf == 0, "f77 dgebrd failed")
    deallocate(work)

    ! Test mfi interface (taus present)
    A_in = A
    call mfi_dgebrd(A_in, D_mfi, E_mfi, TAUQ_mfi, TAUP_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(D_rf)))) .and. &
                all(abs(E_mfi(1:K-1) - E_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(E_rf)))) .and. &
                all(abs(TAUQ_mfi - TAUQ_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(TAUP_mfi - TAUP_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(A_rf)))), &
                "different results for mfi_dgebrd")

    ! Generic entry, taus omitted
    A_in = A
    call mfi_gebrd(A_in, D_mfi, E_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(D_rf)))) .and. &
                all(abs(E_mfi(1:K-1) - E_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(E_rf)))) .and. &
                all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(A_rf)))), &
                "different results for mfi_gebrd without taus")

    ! Short d and short tau are rejected
    block
        real(REAL64) :: D_bad(1)
        real(REAL64) :: TQ_bad(1)
        integer :: info0
        D_bad = 0.0_wp
        TQ_bad = 0.0_wp
        A_in = A
        call mfi_dgebrd(A_in, D_bad, E_mfi, info=info0)
        call assert(info0 == -1001, "short d not rejected by mfi_dgebrd")
        A_in = A
        call mfi_dgebrd(A_in, D_mfi, E_mfi, tauq=TQ_bad, info=info0)
        call assert(info0 == -1001, "short tauq not rejected by mfi_dgebrd")
    end block

    ! Mixed presence of the taus
    A_in = A
    call mfi_dgebrd(A_in, D_mfi, E_mfi, taup=TAUP_mfi, info=info_mfi)
    call assert(info_mfi == info_rf, "taup-only call failed for mfi_dgebrd")
    A_in = A
    call mfi_dgebrd(A_in, D_mfi, E_mfi, tauq=TAUQ_mfi, info=info_mfi)
    call assert(info_mfi == info_rf, "tauq-only call failed for mfi_dgebrd")

    ! Wide matrix (M < N): TAUQ(K) is a zero sentinel and E is the subdiagonal
    block
        integer, parameter :: M2 = 3, N2 = 5, K2 = min(M2,N2)
        real(REAL64) :: A2(M2,N2), A2_in(M2,N2), A2_rf(M2,N2)
        real(REAL64) :: D2(K2), E2(K2-1), D2_rf(K2), E2_rf(K2-1)
        real(REAL64) :: TQ2(K2), TP2(K2), TQ2_rf(K2), TP2_rf(K2)
        real(REAL64), allocatable :: w2(:)
        integer :: i2, inf2, inf2_rf, lw2
        do j = 1, N2
            do i2 = 1, M2
                A2(i2,j) = 1.0_wp/(real(i2+j, wp))
            end do
        end do
        allocate(w2(1))
        lw2 = -1
        call dgebrd(M2, N2, A2_in, M2, D2, E2, TQ2, TP2, w2, lw2, inf2)
        lw2 = max(1, int(real(w2(1), wp)))
        deallocate(w2)
        allocate(w2(lw2))
        A2_in = A2
        call dgebrd(M2, N2, A2_in, M2, D2_rf, E2_rf, TQ2_rf, TP2_rf, w2, lw2, inf2_rf)
        A2_rf = A2_in
        deallocate(w2)
        call assert(inf2_rf == 0 .and. TQ2_rf(K2) == 0.0_wp, "wide reference sanity failed")
        A2_in = A2
        call mfi_dgebrd(A2_in, D2, E2, TQ2, TP2, info=inf2)
        call assert(inf2 == inf2_rf .and. &
                    all(abs(D2 - D2_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(D2_rf)))) .and. &
                    all(abs(E2(1:K2-1) - E2_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(E2_rf)))) .and. &
                    all(abs(TQ2 - TQ2_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(TP2 - TP2_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(A2_in - A2_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(A2_rf)))), &
                    "wide-matrix results differ for mfi_dgebrd")
    end block

    ! n=0
    block
        real(REAL64) :: A0(0,0), TQ0(0), TP0(0)
        real(REAL64) :: D0(0), E0(0)
        integer :: info0
        call mfi_dgebrd(A0, D0, E0, TQ0, TP0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_dgebrd")
    end block

    ! Boundary-length buffers are rejected
    block
        real(REAL64) :: D_bad(K-1), E_bad(K-2)
        real(REAL64) :: TQ_bad(K-1), TP_bad(K-1)
        integer :: info0
        D_bad = 0.0_wp
        E_bad = 0.0_wp
        TQ_bad = 0.0_wp
        TP_bad = 0.0_wp
        A_in = A
        call mfi_dgebrd(A_in, D_bad, E_mfi, info=info0)
        call assert(info0 == -1001 .and. all(A_in == A), "short d not rejected by mfi_dgebrd")
        A_in = A
        call mfi_dgebrd(A_in, D_mfi, E_bad, info=info0)
        call assert(info0 == -1001, "short e not rejected by mfi_dgebrd")
        A_in = A
        call mfi_dgebrd(A_in, D_mfi, E_mfi, tauq=TQ_bad, info=info0)
        call assert(info0 == -1001, "short tauq not rejected by mfi_dgebrd")
        A_in = A
        call mfi_dgebrd(A_in, D_mfi, E_mfi, taup=TP_bad, info=info0)
        call assert(info0 == -1001, "short taup not rejected by mfi_dgebrd")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_cgebrd_gpu
    use f77_lapack, only: cgebrd
    use mfi_blas
    use mfi_lapack, only: mfi_gebrd, mfi_cgebrd

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 4, N = 3, K = min(M,N)
    complex(REAL32) :: A(M,N), A_in(M,N), A_rf(M,N)
    real(REAL32) :: D(K), E(K-1), D_rf(K), E_rf(K-1), D_mfi(K), E_mfi(K-1)
    complex(REAL32) :: TAUQ(K), TAUP(K), TAUQ_rf(K), TAUP_rf(K), TAUQ_mfi(K), TAUP_mfi(K)
    complex(REAL32), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork, i, j

    call mfi_force_gpu()

    do j = 1, N
        do i = 1, M
            A(i,j) = cmplx(1.0_wp/(real(i+j, wp)), -real(i-j, wp), wp)
        end do
    end do

    ! Test f77 interface - workspace query and actual call
    A_in = A
    allocate(work(1))
    lwork = -1
    call cgebrd(M, N, A_in, M, D, E, TAUQ, TAUP, work, lwork, info)
    call assert(info == 0, "workspace query failed for cgebrd")
    lwork = max(1, int(real(work(1), wp)))
    deallocate(work)
    allocate(work(lwork))
    A_in = A
    call cgebrd(M, N, A_in, M, D_rf, E_rf, TAUQ_rf, TAUP_rf, work, lwork, info_rf)
    A_rf = A_in
    call assert(info_rf == 0, "f77 cgebrd failed")
    deallocate(work)

    ! Test mfi interface (taus present)
    A_in = A
    call mfi_cgebrd(A_in, D_mfi, E_mfi, TAUQ_mfi, TAUP_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(D_rf)))) .and. &
                all(abs(E_mfi(1:K-1) - E_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(E_rf)))) .and. &
                all(abs(TAUQ_mfi - TAUQ_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(TAUP_mfi - TAUP_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(A_rf)))), &
                "different results for mfi_cgebrd")

    ! Generic entry, taus omitted
    A_in = A
    call mfi_gebrd(A_in, D_mfi, E_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(D_rf)))) .and. &
                all(abs(E_mfi(1:K-1) - E_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(E_rf)))) .and. &
                all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(A_rf)))), &
                "different results for mfi_gebrd without taus")

    ! Short d and short tau are rejected
    block
        real(REAL32) :: D_bad(1)
        complex(REAL32) :: TQ_bad(1)
        integer :: info0
        D_bad = 0.0_wp
        TQ_bad = 0.0_wp
        A_in = A
        call mfi_cgebrd(A_in, D_bad, E_mfi, info=info0)
        call assert(info0 == -1001, "short d not rejected by mfi_cgebrd")
        A_in = A
        call mfi_cgebrd(A_in, D_mfi, E_mfi, tauq=TQ_bad, info=info0)
        call assert(info0 == -1001, "short tauq not rejected by mfi_cgebrd")
    end block

    ! Mixed presence of the taus
    A_in = A
    call mfi_cgebrd(A_in, D_mfi, E_mfi, taup=TAUP_mfi, info=info_mfi)
    call assert(info_mfi == info_rf, "taup-only call failed for mfi_cgebrd")
    A_in = A
    call mfi_cgebrd(A_in, D_mfi, E_mfi, tauq=TAUQ_mfi, info=info_mfi)
    call assert(info_mfi == info_rf, "tauq-only call failed for mfi_cgebrd")

    ! Wide matrix (M < N): TAUQ(K) is a zero sentinel and E is the subdiagonal
    block
        integer, parameter :: M2 = 3, N2 = 5, K2 = min(M2,N2)
        complex(REAL32) :: A2(M2,N2), A2_in(M2,N2), A2_rf(M2,N2)
        real(REAL32) :: D2(K2), E2(K2-1), D2_rf(K2), E2_rf(K2-1)
        complex(REAL32) :: TQ2(K2), TP2(K2), TQ2_rf(K2), TP2_rf(K2)
        complex(REAL32), allocatable :: w2(:)
        integer :: i2, inf2, inf2_rf, lw2
        do j = 1, N2
            do i2 = 1, M2
                A2(i2,j) = 1.0_wp/(real(i2+j, wp))
            end do
        end do
        allocate(w2(1))
        lw2 = -1
        call cgebrd(M2, N2, A2_in, M2, D2, E2, TQ2, TP2, w2, lw2, inf2)
        lw2 = max(1, int(real(w2(1), wp)))
        deallocate(w2)
        allocate(w2(lw2))
        A2_in = A2
        call cgebrd(M2, N2, A2_in, M2, D2_rf, E2_rf, TQ2_rf, TP2_rf, w2, lw2, inf2_rf)
        A2_rf = A2_in
        deallocate(w2)
        call assert(inf2_rf == 0 .and. TQ2_rf(K2) == 0.0_wp, "wide reference sanity failed")
        A2_in = A2
        call mfi_cgebrd(A2_in, D2, E2, TQ2, TP2, info=inf2)
        call assert(inf2 == inf2_rf .and. &
                    all(abs(D2 - D2_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(D2_rf)))) .and. &
                    all(abs(E2(1:K2-1) - E2_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(E2_rf)))) .and. &
                    all(abs(TQ2 - TQ2_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(TP2 - TP2_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(A2_in - A2_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(A2_rf)))), &
                    "wide-matrix results differ for mfi_cgebrd")
    end block

    ! n=0
    block
        complex(REAL32) :: A0(0,0), TQ0(0), TP0(0)
        real(REAL32) :: D0(0), E0(0)
        integer :: info0
        call mfi_cgebrd(A0, D0, E0, TQ0, TP0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_cgebrd")
    end block

    ! Boundary-length buffers are rejected
    block
        real(REAL32) :: D_bad(K-1), E_bad(K-2)
        complex(REAL32) :: TQ_bad(K-1), TP_bad(K-1)
        integer :: info0
        D_bad = 0.0_wp
        E_bad = 0.0_wp
        TQ_bad = 0.0_wp
        TP_bad = 0.0_wp
        A_in = A
        call mfi_cgebrd(A_in, D_bad, E_mfi, info=info0)
        call assert(info0 == -1001 .and. all(A_in == A), "short d not rejected by mfi_cgebrd")
        A_in = A
        call mfi_cgebrd(A_in, D_mfi, E_bad, info=info0)
        call assert(info0 == -1001, "short e not rejected by mfi_cgebrd")
        A_in = A
        call mfi_cgebrd(A_in, D_mfi, E_mfi, tauq=TQ_bad, info=info0)
        call assert(info0 == -1001, "short tauq not rejected by mfi_cgebrd")
        A_in = A
        call mfi_cgebrd(A_in, D_mfi, E_mfi, taup=TP_bad, info=info0)
        call assert(info0 == -1001, "short taup not rejected by mfi_cgebrd")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zgebrd_gpu
    use f77_lapack, only: zgebrd
    use mfi_blas
    use mfi_lapack, only: mfi_gebrd, mfi_zgebrd

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 4, N = 3, K = min(M,N)
    complex(REAL64) :: A(M,N), A_in(M,N), A_rf(M,N)
    real(REAL64) :: D(K), E(K-1), D_rf(K), E_rf(K-1), D_mfi(K), E_mfi(K-1)
    complex(REAL64) :: TAUQ(K), TAUP(K), TAUQ_rf(K), TAUP_rf(K), TAUQ_mfi(K), TAUP_mfi(K)
    complex(REAL64), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork, i, j

    call mfi_force_gpu()

    do j = 1, N
        do i = 1, M
            A(i,j) = cmplx(1.0_wp/(real(i+j, wp)), -real(i-j, wp), wp)
        end do
    end do

    ! Test f77 interface - workspace query and actual call
    A_in = A
    allocate(work(1))
    lwork = -1
    call zgebrd(M, N, A_in, M, D, E, TAUQ, TAUP, work, lwork, info)
    call assert(info == 0, "workspace query failed for zgebrd")
    lwork = max(1, int(real(work(1), wp)))
    deallocate(work)
    allocate(work(lwork))
    A_in = A
    call zgebrd(M, N, A_in, M, D_rf, E_rf, TAUQ_rf, TAUP_rf, work, lwork, info_rf)
    A_rf = A_in
    call assert(info_rf == 0, "f77 zgebrd failed")
    deallocate(work)

    ! Test mfi interface (taus present)
    A_in = A
    call mfi_zgebrd(A_in, D_mfi, E_mfi, TAUQ_mfi, TAUP_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(D_rf)))) .and. &
                all(abs(E_mfi(1:K-1) - E_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(E_rf)))) .and. &
                all(abs(TAUQ_mfi - TAUQ_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(TAUP_mfi - TAUP_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(A_rf)))), &
                "different results for mfi_zgebrd")

    ! Generic entry, taus omitted
    A_in = A
    call mfi_gebrd(A_in, D_mfi, E_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(D_rf)))) .and. &
                all(abs(E_mfi(1:K-1) - E_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(E_rf)))) .and. &
                all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(A_rf)))), &
                "different results for mfi_gebrd without taus")

    ! Short d and short tau are rejected
    block
        real(REAL64) :: D_bad(1)
        complex(REAL64) :: TQ_bad(1)
        integer :: info0
        D_bad = 0.0_wp
        TQ_bad = 0.0_wp
        A_in = A
        call mfi_zgebrd(A_in, D_bad, E_mfi, info=info0)
        call assert(info0 == -1001, "short d not rejected by mfi_zgebrd")
        A_in = A
        call mfi_zgebrd(A_in, D_mfi, E_mfi, tauq=TQ_bad, info=info0)
        call assert(info0 == -1001, "short tauq not rejected by mfi_zgebrd")
    end block

    ! Mixed presence of the taus
    A_in = A
    call mfi_zgebrd(A_in, D_mfi, E_mfi, taup=TAUP_mfi, info=info_mfi)
    call assert(info_mfi == info_rf, "taup-only call failed for mfi_zgebrd")
    A_in = A
    call mfi_zgebrd(A_in, D_mfi, E_mfi, tauq=TAUQ_mfi, info=info_mfi)
    call assert(info_mfi == info_rf, "tauq-only call failed for mfi_zgebrd")

    ! Wide matrix (M < N): TAUQ(K) is a zero sentinel and E is the subdiagonal
    block
        integer, parameter :: M2 = 3, N2 = 5, K2 = min(M2,N2)
        complex(REAL64) :: A2(M2,N2), A2_in(M2,N2), A2_rf(M2,N2)
        real(REAL64) :: D2(K2), E2(K2-1), D2_rf(K2), E2_rf(K2-1)
        complex(REAL64) :: TQ2(K2), TP2(K2), TQ2_rf(K2), TP2_rf(K2)
        complex(REAL64), allocatable :: w2(:)
        integer :: i2, inf2, inf2_rf, lw2
        do j = 1, N2
            do i2 = 1, M2
                A2(i2,j) = 1.0_wp/(real(i2+j, wp))
            end do
        end do
        allocate(w2(1))
        lw2 = -1
        call zgebrd(M2, N2, A2_in, M2, D2, E2, TQ2, TP2, w2, lw2, inf2)
        lw2 = max(1, int(real(w2(1), wp)))
        deallocate(w2)
        allocate(w2(lw2))
        A2_in = A2
        call zgebrd(M2, N2, A2_in, M2, D2_rf, E2_rf, TQ2_rf, TP2_rf, w2, lw2, inf2_rf)
        A2_rf = A2_in
        deallocate(w2)
        call assert(inf2_rf == 0 .and. TQ2_rf(K2) == 0.0_wp, "wide reference sanity failed")
        A2_in = A2
        call mfi_zgebrd(A2_in, D2, E2, TQ2, TP2, info=inf2)
        call assert(inf2 == inf2_rf .and. &
                    all(abs(D2 - D2_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(D2_rf)))) .and. &
                    all(abs(E2(1:K2-1) - E2_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(E2_rf)))) .and. &
                    all(abs(TQ2 - TQ2_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(TP2 - TP2_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(A2_in - A2_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(A2_rf)))), &
                    "wide-matrix results differ for mfi_zgebrd")
    end block

    ! n=0
    block
        complex(REAL64) :: A0(0,0), TQ0(0), TP0(0)
        real(REAL64) :: D0(0), E0(0)
        integer :: info0
        call mfi_zgebrd(A0, D0, E0, TQ0, TP0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_zgebrd")
    end block

    ! Boundary-length buffers are rejected
    block
        real(REAL64) :: D_bad(K-1), E_bad(K-2)
        complex(REAL64) :: TQ_bad(K-1), TP_bad(K-1)
        integer :: info0
        D_bad = 0.0_wp
        E_bad = 0.0_wp
        TQ_bad = 0.0_wp
        TP_bad = 0.0_wp
        A_in = A
        call mfi_zgebrd(A_in, D_bad, E_mfi, info=info0)
        call assert(info0 == -1001 .and. all(A_in == A), "short d not rejected by mfi_zgebrd")
        A_in = A
        call mfi_zgebrd(A_in, D_mfi, E_bad, info=info0)
        call assert(info0 == -1001, "short e not rejected by mfi_zgebrd")
        A_in = A
        call mfi_zgebrd(A_in, D_mfi, E_mfi, tauq=TQ_bad, info=info0)
        call assert(info0 == -1001, "short tauq not rejected by mfi_zgebrd")
        A_in = A
        call mfi_zgebrd(A_in, D_mfi, E_mfi, taup=TP_bad, info=info0)
        call assert(info0 == -1001, "short taup not rejected by mfi_zgebrd")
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


