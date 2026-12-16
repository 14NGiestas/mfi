  program test_ungbr_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: cungbr, zungbr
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
 call test_cungbr_gpu 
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
        "testing [34mc[0m mfi_ungbr ([32mGPU[0m) against [34mcungbr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zungbr_gpu 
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
        "testing [33mz[0m mfi_ungbr ([32mGPU[0m) against [33mzungbr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_cungbr_gpu
    use f77_lapack, only: cungbr, cgebrd
    use mfi_blas
    use mfi_lapack, only: mfi_ungbr, mfi_cungbr

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 3, N = 3, K = min(M,N)
    complex(REAL32) :: A(M,N)
    real(REAL32) :: D(K), E(K-1)
    complex(REAL32) :: TAUQ(K), TAUP(K)
    complex(REAL32) :: AQ_rf(M,M), AQ_mfi(M,M), AP_rf(M,N), AP_mfi(M,N)
    complex(REAL32), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork, i, j

    call mfi_force_gpu()

    do j = 1, N
        do i = 1, M
            A(i,j) = 1.0_wp/(real(i+j, wp))
        end do
    end do

    ! Bidiagonal reduction (reference) giving the reflectors and taus
    allocate(work(1))
    lwork = -1
    call cgebrd(M, N, A, M, D, E, TAUQ, TAUP, work, lwork, info)
    call assert(info == 0, "workspace query failed for cgebrd")
    lwork = max(1, int(real(work(1), wp)))
    deallocate(work)
    allocate(work(lwork))
    call cgebrd(M, N, A, M, D, E, TAUQ, TAUP, work, lwork, info)
    call assert(info == 0, "f77 cgebrd failed")

    ! Q (M x M)
    AQ_rf = 0.0_wp
    AQ_rf(:,1:N) = A
    call cungbr('Q', M, M, K, AQ_rf, M, TAUQ, work, lwork, info_rf)
    call assert(info_rf == 0, "f77 cungbr failed (Q)")
    AQ_mfi = 0.0_wp
    AQ_mfi(:,1:N) = A
    call mfi_cungbr(AQ_mfi, TAUQ, vect='Q', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(AQ_mfi - AQ_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(AQ_rf)))), &
                "Q differs for mfi_cungbr")

    ! P (N x N) - re-query the workspace for this branch
    lwork = -1
    call cungbr('P', M, N, K, A, M, TAUP, work, lwork, info)
    call assert(info == 0, "workspace query failed for cungbr (P)")
    lwork = max(1, int(real(work(1), wp)))
    deallocate(work)
    allocate(work(lwork))
    AP_rf = A
    call cungbr('P', M, N, K, AP_rf, M, TAUP, work, lwork, info_rf)
    call assert(info_rf == 0, "f77 cungbr failed (P)")
    AP_mfi = A
    call mfi_cungbr(AP_mfi, TAUP, vect='P', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(AP_mfi(1:N,1:N) - AP_rf(1:N,1:N)) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(AP_rf)))), &
                "P differs for mfi_cungbr")
    deallocate(work)

    ! Invalid vect and a tau shorter than k are rejected
    call mfi_cungbr(AQ_mfi, TAUQ, vect='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid vect not rejected by mfi_cungbr")
    block
        complex(REAL32) :: TAU_short(K-1)
        TAU_short = 0.0_wp
        call mfi_cungbr(AQ_mfi, TAU_short, vect='Q', k=K, info=info_mfi)
        call assert(info_mfi == -1001, "short tau for k not rejected by mfi_cungbr")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zungbr_gpu
    use f77_lapack, only: zungbr, zgebrd
    use mfi_blas
    use mfi_lapack, only: mfi_ungbr, mfi_zungbr

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 3, N = 3, K = min(M,N)
    complex(REAL64) :: A(M,N)
    real(REAL64) :: D(K), E(K-1)
    complex(REAL64) :: TAUQ(K), TAUP(K)
    complex(REAL64) :: AQ_rf(M,M), AQ_mfi(M,M), AP_rf(M,N), AP_mfi(M,N)
    complex(REAL64), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork, i, j

    call mfi_force_gpu()

    do j = 1, N
        do i = 1, M
            A(i,j) = 1.0_wp/(real(i+j, wp))
        end do
    end do

    ! Bidiagonal reduction (reference) giving the reflectors and taus
    allocate(work(1))
    lwork = -1
    call zgebrd(M, N, A, M, D, E, TAUQ, TAUP, work, lwork, info)
    call assert(info == 0, "workspace query failed for zgebrd")
    lwork = max(1, int(real(work(1), wp)))
    deallocate(work)
    allocate(work(lwork))
    call zgebrd(M, N, A, M, D, E, TAUQ, TAUP, work, lwork, info)
    call assert(info == 0, "f77 zgebrd failed")

    ! Q (M x M)
    AQ_rf = 0.0_wp
    AQ_rf(:,1:N) = A
    call zungbr('Q', M, M, K, AQ_rf, M, TAUQ, work, lwork, info_rf)
    call assert(info_rf == 0, "f77 zungbr failed (Q)")
    AQ_mfi = 0.0_wp
    AQ_mfi(:,1:N) = A
    call mfi_zungbr(AQ_mfi, TAUQ, vect='Q', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(AQ_mfi - AQ_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(AQ_rf)))), &
                "Q differs for mfi_zungbr")

    ! P (N x N) - re-query the workspace for this branch
    lwork = -1
    call zungbr('P', M, N, K, A, M, TAUP, work, lwork, info)
    call assert(info == 0, "workspace query failed for zungbr (P)")
    lwork = max(1, int(real(work(1), wp)))
    deallocate(work)
    allocate(work(lwork))
    AP_rf = A
    call zungbr('P', M, N, K, AP_rf, M, TAUP, work, lwork, info_rf)
    call assert(info_rf == 0, "f77 zungbr failed (P)")
    AP_mfi = A
    call mfi_zungbr(AP_mfi, TAUP, vect='P', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(AP_mfi(1:N,1:N) - AP_rf(1:N,1:N)) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(AP_rf)))), &
                "P differs for mfi_zungbr")
    deallocate(work)

    ! Invalid vect and a tau shorter than k are rejected
    call mfi_zungbr(AQ_mfi, TAUQ, vect='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid vect not rejected by mfi_zungbr")
    block
        complex(REAL64) :: TAU_short(K-1)
        TAU_short = 0.0_wp
        call mfi_zungbr(AQ_mfi, TAU_short, vect='Q', k=K, info=info_mfi)
        call assert(info_mfi == -1001, "short tau for k not rejected by mfi_zungbr")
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


