  program test_unml2_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: cunml2, zunml2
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
 call test_cunml2_gpu 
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
        "testing [34mc[0m mfi_unml2 ([32mGPU[0m) against [34mcunml2[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zunml2_gpu 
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
        "testing [33mz[0m mfi_unml2 ([32mGPU[0m) against [33mzunml2[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_cunml2_gpu
    use f77_lapack, only: cunml2, cgelqf
    use mfi_blas
    use mfi_lapack, only: mfi_unml2

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 3, N = 5, P = 4, K = min(M,N)
    complex(REAL32) :: A(M,N), A1(M,N), A_q(M,N), TAU(K), TAU_BAD(M+1)
    complex(REAL32) :: C0(M,P), C_rf(M,P), C_mfi(M,P)
    complex(REAL32) :: C0r(P,N), C_rfr(P,N), C_mfir(P,N)
    complex(REAL32) :: work(128)
    real(REAL32) :: tol
    integer :: info, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    do j = 1, N
        do i = 1, M
            A(i,j) = 1.0_wp / real(i + j, wp)
        end do
    end do
    do j = 1, P
        do i = 1, M
            C0(i,j) = real(i, wp) - 0.5_wp * real(j, wp)
        end do
    end do
    do j = 1, N
        do i = 1, P
            C0r(i,j) = real(j, wp) + 0.25_wp * real(i, wp)
        end do
    end do
    A(1,2) = cmplx(0.5_wp, 0.25_wp, wp)
    A(3,1) = cmplx(-0.75_wp, 0.5_wp, wp)
    C0(1,2) = cmplx(0.5_wp, 0.25_wp, wp)

    ! LQ factorization (f77, covered elsewhere)
    A1 = A
    call cgelqf(M, N, A1, M, TAU, work, size(work), info)
    call assert(info == 0, "gelqf failed")
    A_q = A1
    TAU_BAD = 0.0_wp

    ! side = 'L', trans = 'N' (A(:,1:M) supplies the M rows of Q)
    C_rf = C0
    call cunml2('L', 'N', M, P, K, A1, M, TAU, C_rf, M, work, info)
    call assert(info == 0, "f77 cunml2 failed")
    C_mfi = C0
    call mfi_unml2(A1(:,1:M), TAU, C_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(C_mfi - C_rf) <= tol * max(1.0_wp, maxval(abs(C_rf)))), &
        "different results for mfi_unml2")

    ! side = 'L', transposed
    C_rf = C0
    call cunml2('L', 'C', M, P, K, A1, M, TAU, C_rf, M, work, info)
    call assert(info == 0, "f77 cunml2 failed (trans)")
    C_mfi = C0
    call mfi_unml2(A1(:,1:M), TAU, C_mfi, trans='C', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(C_mfi - C_rf) <= tol * max(1.0_wp, maxval(abs(C_rf)))), &
        "different results for mfi_unml2 (trans)")

    ! side = 'R' (Q is N x N, so all N columns of A1 are needed)
    C_rfr = C0r
    call cunml2('R', 'N', P, N, K, A1, M, TAU, C_rfr, P, work, info)
    call assert(info == 0, "f77 cunml2 failed (side = 'R')")
    C_mfir = C0r
    call mfi_unml2(A1, TAU, C_mfir, side='R', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(C_mfir - C_rfr) <= tol * max(1.0_wp, maxval(abs(C_rfr)))), &
        "different results for mfi_unml2 (side = 'R')")
    call assert(all(A1 == A_q), "a modified by mfi_unml2")

    ! Quick return k = 0
    C_mfi = C0
    call mfi_unml2(A1(:,1:M), TAU(1:0), C_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. all(C_mfi == C0), "k = 0 changed c in mfi_unml2")

    ! Error paths
    C_mfi = C0
    call mfi_unml2(A1(:,1:M), TAU, C_mfi, side='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid side not rejected by mfi_unml2")
    call mfi_unml2(A1(:,1:M), TAU, C_mfi, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_unml2")
    call mfi_unml2(A1(:,1:M), TAU_BAD, C_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "k > nq not rejected by mfi_unml2")
    call mfi_unml2(A1(1:2,1:M), TAU, C_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short a rows not rejected by mfi_unml2")
    call mfi_unml2(A1(:,1:2), TAU, C_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short a columns not rejected by mfi_unml2")

    call mfi_force_cpu()
end subroutine
subroutine test_zunml2_gpu
    use f77_lapack, only: zunml2, zgelqf
    use mfi_blas
    use mfi_lapack, only: mfi_unml2

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 3, N = 5, P = 4, K = min(M,N)
    complex(REAL64) :: A(M,N), A1(M,N), A_q(M,N), TAU(K), TAU_BAD(M+1)
    complex(REAL64) :: C0(M,P), C_rf(M,P), C_mfi(M,P)
    complex(REAL64) :: C0r(P,N), C_rfr(P,N), C_mfir(P,N)
    complex(REAL64) :: work(128)
    real(REAL64) :: tol
    integer :: info, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    do j = 1, N
        do i = 1, M
            A(i,j) = 1.0_wp / real(i + j, wp)
        end do
    end do
    do j = 1, P
        do i = 1, M
            C0(i,j) = real(i, wp) - 0.5_wp * real(j, wp)
        end do
    end do
    do j = 1, N
        do i = 1, P
            C0r(i,j) = real(j, wp) + 0.25_wp * real(i, wp)
        end do
    end do
    A(1,2) = cmplx(0.5_wp, 0.25_wp, wp)
    A(3,1) = cmplx(-0.75_wp, 0.5_wp, wp)
    C0(1,2) = cmplx(0.5_wp, 0.25_wp, wp)

    ! LQ factorization (f77, covered elsewhere)
    A1 = A
    call zgelqf(M, N, A1, M, TAU, work, size(work), info)
    call assert(info == 0, "gelqf failed")
    A_q = A1
    TAU_BAD = 0.0_wp

    ! side = 'L', trans = 'N' (A(:,1:M) supplies the M rows of Q)
    C_rf = C0
    call zunml2('L', 'N', M, P, K, A1, M, TAU, C_rf, M, work, info)
    call assert(info == 0, "f77 zunml2 failed")
    C_mfi = C0
    call mfi_unml2(A1(:,1:M), TAU, C_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(C_mfi - C_rf) <= tol * max(1.0_wp, maxval(abs(C_rf)))), &
        "different results for mfi_unml2")

    ! side = 'L', transposed
    C_rf = C0
    call zunml2('L', 'C', M, P, K, A1, M, TAU, C_rf, M, work, info)
    call assert(info == 0, "f77 zunml2 failed (trans)")
    C_mfi = C0
    call mfi_unml2(A1(:,1:M), TAU, C_mfi, trans='C', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(C_mfi - C_rf) <= tol * max(1.0_wp, maxval(abs(C_rf)))), &
        "different results for mfi_unml2 (trans)")

    ! side = 'R' (Q is N x N, so all N columns of A1 are needed)
    C_rfr = C0r
    call zunml2('R', 'N', P, N, K, A1, M, TAU, C_rfr, P, work, info)
    call assert(info == 0, "f77 zunml2 failed (side = 'R')")
    C_mfir = C0r
    call mfi_unml2(A1, TAU, C_mfir, side='R', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(C_mfir - C_rfr) <= tol * max(1.0_wp, maxval(abs(C_rfr)))), &
        "different results for mfi_unml2 (side = 'R')")
    call assert(all(A1 == A_q), "a modified by mfi_unml2")

    ! Quick return k = 0
    C_mfi = C0
    call mfi_unml2(A1(:,1:M), TAU(1:0), C_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. all(C_mfi == C0), "k = 0 changed c in mfi_unml2")

    ! Error paths
    C_mfi = C0
    call mfi_unml2(A1(:,1:M), TAU, C_mfi, side='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid side not rejected by mfi_unml2")
    call mfi_unml2(A1(:,1:M), TAU, C_mfi, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_unml2")
    call mfi_unml2(A1(:,1:M), TAU_BAD, C_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "k > nq not rejected by mfi_unml2")
    call mfi_unml2(A1(1:2,1:M), TAU, C_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short a rows not rejected by mfi_unml2")
    call mfi_unml2(A1(:,1:2), TAU, C_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short a columns not rejected by mfi_unml2")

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


