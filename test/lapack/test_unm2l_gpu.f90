  program test_unm2l_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: cunm2l, zunm2l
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
 call test_cunm2l_gpu 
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
        "testing [34mc[0m mfi_unm2l ([32mGPU[0m) against [34mcunm2l[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zunm2l_gpu 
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
        "testing [33mz[0m mfi_unm2l ([32mGPU[0m) against [33mzunm2l[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_cunm2l_gpu
    use f77_lapack, only: cunm2l, cgeqlf
    use mfi_blas
    use mfi_lapack, only: mfi_unm2l

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 5, N = 3, P = 4, K = min(M,N)
    complex(REAL32) :: A(M,N), A1(M,N), A_q(M,N), TAU(K), TAU_BAD(M+1)
    complex(REAL32) :: C0(M,P), C_rf(M,P), C_mfi(M,P)
    complex(REAL32) :: C0r(P,N), C_rfr(P,N), C_mfir(P,N)
    complex(REAL32) :: work(128)
    real(REAL32) :: tol
    integer :: info, info_rf, info_mfi, i, j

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

    ! QL factorization (f77, covered elsewhere)
    A1 = A
    call cgeqlf(M, N, A1, M, TAU, work, size(work), info)
    call assert(info == 0, "geqlf failed")
    A_q = A1
    TAU_BAD = 0.0_wp

    ! side = 'L', trans = 'N'
    C_rf = C0
    call cunm2l('L', 'N', M, P, K, A1, M, TAU, C_rf, M, work, info)
    info_rf = info
    call assert(info_rf == 0, "f77 cunm2l failed")
    C_mfi = C0
    call mfi_unm2l(A1, TAU, C_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(C_mfi - C_rf) <= tol * max(1.0_wp, maxval(abs(C_rf)))), &
        "different results for mfi_unm2l")

    ! side = 'L', transposed
    C_rf = C0
    call cunm2l('L', 'C', M, P, K, A1, M, TAU, C_rf, M, work, info)
    call assert(info == 0, "f77 cunm2l failed (trans)")
    C_mfi = C0
    call mfi_unm2l(A1, TAU, C_mfi, trans='C', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(C_mfi - C_rf) <= tol * max(1.0_wp, maxval(abs(C_rf)))), &
        "different results for mfi_unm2l (trans)")

    ! side = 'R'
    C_rfr = C0r
    call cunm2l('R', 'N', P, N, K, A1, M, TAU, C_rfr, P, work, info)
    call assert(info == 0, "f77 cunm2l failed (side = 'R')")
    C_mfir = C0r
    call mfi_unm2l(A1, TAU, C_mfir, side='R', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(C_mfir - C_rfr) <= tol * max(1.0_wp, maxval(abs(C_rfr)))), &
        "different results for mfi_unm2l (side = 'R')")

    ! Quick return k = 0
    C_mfi = C0
    call mfi_unm2l(A1, TAU(1:0), C_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. all(C_mfi == C0), "k = 0 changed c in mfi_unm2l")
    call assert(all(A1 == A_q), "a modified by mfi_unm2l")

    ! Error paths
    C_mfi = C0
    call mfi_unm2l(A1, TAU, C_mfi, side='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid side not rejected by mfi_unm2l")
    call mfi_unm2l(A1, TAU_BAD, C_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "k > nq not rejected by mfi_unm2l")
    call mfi_unm2l(A1(1:2,:), TAU, C_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short a rows not rejected by mfi_unm2l")
    call mfi_unm2l(A1(:,1:K-1), TAU, C_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short a columns not rejected by mfi_unm2l")
    call mfi_unm2l(A1, TAU, C_mfi, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_unm2l")

    call mfi_force_cpu()
end subroutine
subroutine test_zunm2l_gpu
    use f77_lapack, only: zunm2l, zgeqlf
    use mfi_blas
    use mfi_lapack, only: mfi_unm2l

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 5, N = 3, P = 4, K = min(M,N)
    complex(REAL64) :: A(M,N), A1(M,N), A_q(M,N), TAU(K), TAU_BAD(M+1)
    complex(REAL64) :: C0(M,P), C_rf(M,P), C_mfi(M,P)
    complex(REAL64) :: C0r(P,N), C_rfr(P,N), C_mfir(P,N)
    complex(REAL64) :: work(128)
    real(REAL64) :: tol
    integer :: info, info_rf, info_mfi, i, j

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

    ! QL factorization (f77, covered elsewhere)
    A1 = A
    call zgeqlf(M, N, A1, M, TAU, work, size(work), info)
    call assert(info == 0, "geqlf failed")
    A_q = A1
    TAU_BAD = 0.0_wp

    ! side = 'L', trans = 'N'
    C_rf = C0
    call zunm2l('L', 'N', M, P, K, A1, M, TAU, C_rf, M, work, info)
    info_rf = info
    call assert(info_rf == 0, "f77 zunm2l failed")
    C_mfi = C0
    call mfi_unm2l(A1, TAU, C_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(C_mfi - C_rf) <= tol * max(1.0_wp, maxval(abs(C_rf)))), &
        "different results for mfi_unm2l")

    ! side = 'L', transposed
    C_rf = C0
    call zunm2l('L', 'C', M, P, K, A1, M, TAU, C_rf, M, work, info)
    call assert(info == 0, "f77 zunm2l failed (trans)")
    C_mfi = C0
    call mfi_unm2l(A1, TAU, C_mfi, trans='C', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(C_mfi - C_rf) <= tol * max(1.0_wp, maxval(abs(C_rf)))), &
        "different results for mfi_unm2l (trans)")

    ! side = 'R'
    C_rfr = C0r
    call zunm2l('R', 'N', P, N, K, A1, M, TAU, C_rfr, P, work, info)
    call assert(info == 0, "f77 zunm2l failed (side = 'R')")
    C_mfir = C0r
    call mfi_unm2l(A1, TAU, C_mfir, side='R', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(C_mfir - C_rfr) <= tol * max(1.0_wp, maxval(abs(C_rfr)))), &
        "different results for mfi_unm2l (side = 'R')")

    ! Quick return k = 0
    C_mfi = C0
    call mfi_unm2l(A1, TAU(1:0), C_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. all(C_mfi == C0), "k = 0 changed c in mfi_unm2l")
    call assert(all(A1 == A_q), "a modified by mfi_unm2l")

    ! Error paths
    C_mfi = C0
    call mfi_unm2l(A1, TAU, C_mfi, side='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid side not rejected by mfi_unm2l")
    call mfi_unm2l(A1, TAU_BAD, C_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "k > nq not rejected by mfi_unm2l")
    call mfi_unm2l(A1(1:2,:), TAU, C_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short a rows not rejected by mfi_unm2l")
    call mfi_unm2l(A1(:,1:K-1), TAU, C_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short a columns not rejected by mfi_unm2l")
    call mfi_unm2l(A1, TAU, C_mfi, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_unm2l")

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


