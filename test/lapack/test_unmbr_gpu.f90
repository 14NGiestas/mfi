  program test_unmbr_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: cunmbr, zunmbr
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
 call test_cunmbr_gpu 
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
        "testing [34mc[0m mfi_unmbr ([32mGPU[0m) against [34mcunmbr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zunmbr_gpu 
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
        "testing [33mz[0m mfi_unmbr ([32mGPU[0m) against [33mzunmbr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_cunmbr_gpu
    use f77_lapack, only: cunmbr, cgebrd
    use mfi_blas
    use mfi_lapack, only: mfi_unmbr, mfi_cunmbr

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 4, N = 3, K = min(M,N), NRHS = 2
    complex(REAL32) :: A(M,N)
    real(REAL32) :: D(K), E(K-1)
    complex(REAL32) :: TAUQ(K), TAUP(K)
    complex(REAL32) :: C(M,NRHS), C_rf(M,NRHS), C_mfi(M,NRHS)
    complex(REAL32) :: P(M,N), P_rf(M,N), P_mfi(M,N)
    complex(REAL32), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork, i, j

    call mfi_force_gpu()

    do j = 1, N
        do i = 1, M
            A(i,j) = cmplx(1.0_wp/(real(i+j, wp)), -real(i-j, wp), wp)
        end do
    end do
    do j = 1, NRHS
        do i = 1, M
            C(i,j) = cmplx(real(i - j, wp), real(i + j, wp), wp)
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

    ! Q from the left: C <- Q*C (query ormbr's own workspace first)
    lwork = -1
    call cunmbr('Q', 'L', 'N', M, NRHS, K, A, M, TAUQ, C, M, work, lwork, info)
    call assert(info == 0, "workspace query failed for cunmbr (Q)")
    lwork = max(1, int(real(work(1), wp)))
    deallocate(work)
    allocate(work(lwork))
    C_rf = C
    call cunmbr('Q', 'L', 'N', M, NRHS, K, A, M, TAUQ, C_rf, M, work, lwork, info_rf)
    call assert(info_rf == 0, "f77 cunmbr failed (Q, L)")
    C_mfi = C
    call mfi_cunmbr(A, TAUQ, C_mfi, vect='Q', side='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(C_mfi - C_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(C_rf)))), &
                "Q from the left differs for mfi_cunmbr")

    ! P from the right: P <- P*P^T (or P^H) - C is M x N here
    P = 0.0_wp
    P(1:M,1:NRHS) = C
    P_rf = P
    call cunmbr('P', 'R', 'N', M, N, K, A, M, TAUP, P_rf, M, work, lwork, info_rf)
    call assert(info_rf == 0, "f77 cunmbr failed (P, R)")
    P_mfi = P
    call mfi_unmbr(A, TAUP, P_mfi, vect='P', side='R', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(P_mfi - P_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(P_rf)))), &
                "P from the right differs for mfi_unmbr")
    ! Explicit k with nq < K (only min(nq,k) reflectors are applied)
    block
        complex(REAL32) :: C2(NRHS,NRHS), C2_rf(NRHS,NRHS), C2_mfi(NRHS,NRHS)
        integer :: info2, info2_rf
        C2 = 1.0_wp
        C2_rf = C2
        call cunmbr('Q', 'L', 'N', NRHS, NRHS, K, A, M, TAUQ, C2_rf, NRHS, work, lwork, info2_rf)
        C2_mfi = C2
        call mfi_cunmbr(A, TAUQ, C2_mfi, k=K, info=info2)
        call assert(info2 == info2_rf .and. &
                    all(abs(C2_mfi - C2_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(C2_rf)))), &
                    "explicit-k results differ for mfi_cunmbr")
    end block

    ! Rejection paths
    call mfi_cunmbr(A, TAUQ, C_rf, vect='X', info=info_rf)
    call assert(info_rf == -1001, "invalid vect not rejected by mfi_cunmbr")
    block
        complex(REAL32) :: TAU_short(1)
        TAU_short = 0.0_wp
        call mfi_cunmbr(A, TAU_short, C_rf, k=K, info=info_rf)
        call assert(info_rf == -1001, "short tau for k not rejected by mfi_cunmbr")
    end block

    deallocate(work)

    call mfi_force_cpu()
end subroutine
subroutine test_zunmbr_gpu
    use f77_lapack, only: zunmbr, zgebrd
    use mfi_blas
    use mfi_lapack, only: mfi_unmbr, mfi_zunmbr

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 4, N = 3, K = min(M,N), NRHS = 2
    complex(REAL64) :: A(M,N)
    real(REAL64) :: D(K), E(K-1)
    complex(REAL64) :: TAUQ(K), TAUP(K)
    complex(REAL64) :: C(M,NRHS), C_rf(M,NRHS), C_mfi(M,NRHS)
    complex(REAL64) :: P(M,N), P_rf(M,N), P_mfi(M,N)
    complex(REAL64), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork, i, j

    call mfi_force_gpu()

    do j = 1, N
        do i = 1, M
            A(i,j) = cmplx(1.0_wp/(real(i+j, wp)), -real(i-j, wp), wp)
        end do
    end do
    do j = 1, NRHS
        do i = 1, M
            C(i,j) = cmplx(real(i - j, wp), real(i + j, wp), wp)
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

    ! Q from the left: C <- Q*C (query ormbr's own workspace first)
    lwork = -1
    call zunmbr('Q', 'L', 'N', M, NRHS, K, A, M, TAUQ, C, M, work, lwork, info)
    call assert(info == 0, "workspace query failed for zunmbr (Q)")
    lwork = max(1, int(real(work(1), wp)))
    deallocate(work)
    allocate(work(lwork))
    C_rf = C
    call zunmbr('Q', 'L', 'N', M, NRHS, K, A, M, TAUQ, C_rf, M, work, lwork, info_rf)
    call assert(info_rf == 0, "f77 zunmbr failed (Q, L)")
    C_mfi = C
    call mfi_zunmbr(A, TAUQ, C_mfi, vect='Q', side='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(C_mfi - C_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(C_rf)))), &
                "Q from the left differs for mfi_zunmbr")

    ! P from the right: P <- P*P^T (or P^H) - C is M x N here
    P = 0.0_wp
    P(1:M,1:NRHS) = C
    P_rf = P
    call zunmbr('P', 'R', 'N', M, N, K, A, M, TAUP, P_rf, M, work, lwork, info_rf)
    call assert(info_rf == 0, "f77 zunmbr failed (P, R)")
    P_mfi = P
    call mfi_unmbr(A, TAUP, P_mfi, vect='P', side='R', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(P_mfi - P_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(P_rf)))), &
                "P from the right differs for mfi_unmbr")
    ! Explicit k with nq < K (only min(nq,k) reflectors are applied)
    block
        complex(REAL64) :: C2(NRHS,NRHS), C2_rf(NRHS,NRHS), C2_mfi(NRHS,NRHS)
        integer :: info2, info2_rf
        C2 = 1.0_wp
        C2_rf = C2
        call zunmbr('Q', 'L', 'N', NRHS, NRHS, K, A, M, TAUQ, C2_rf, NRHS, work, lwork, info2_rf)
        C2_mfi = C2
        call mfi_zunmbr(A, TAUQ, C2_mfi, k=K, info=info2)
        call assert(info2 == info2_rf .and. &
                    all(abs(C2_mfi - C2_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(C2_rf)))), &
                    "explicit-k results differ for mfi_zunmbr")
    end block

    ! Rejection paths
    call mfi_zunmbr(A, TAUQ, C_rf, vect='X', info=info_rf)
    call assert(info_rf == -1001, "invalid vect not rejected by mfi_zunmbr")
    block
        complex(REAL64) :: TAU_short(1)
        TAU_short = 0.0_wp
        call mfi_zunmbr(A, TAU_short, C_rf, k=K, info=info_rf)
        call assert(info_rf == -1001, "short tau for k not rejected by mfi_zunmbr")
    end block

    deallocate(work)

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


