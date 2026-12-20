  program test_unmr3_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: cunmr3, zunmr3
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
 call test_cunmr3_gpu 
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
        "testing [34mc[0m mfi_unmr3 ([32mGPU[0m) against [34mcunmr3[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zunmr3_gpu 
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
        "testing [33mz[0m mfi_unmr3 ([32mGPU[0m) against [33mzunmr3[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_cunmr3_gpu
    use f77_lapack, only: cunmr3, f77_unmr3, ctzrzf
    use mfi_blas
    use mfi_lapack, only: mfi_unmr3

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 3, N = 5, P = 4, L = N - M
    complex(REAL32) :: A(M,N), A_rz(M,N), A_work(M,N), A_trim(M,L), Tau(M)
    complex(REAL32) :: C0(N,P), C_rf(N,P), C_mfi(N,P)
    complex(REAL32) :: C0r(P,N), C_rfr(P,N), C_mfir(P,N)
    complex(REAL32) :: work(64)
    real(REAL32) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    do j = 1, N
        do i = 1, M
            A(i,j) = 1.0_wp / real(i+j, wp)
        end do
    end do
    do j = 1, P
        do i = 1, N
            C0(i,j) = real(i, wp) - 0.5_wp * real(j, wp)
        end do
    end do

    ! RZ factorization of A (its own f77 interface is covered elsewhere)
    A_rz = A
    call ctzrzf(M, N, A_rz, M, Tau, work, size(work), info)
    call assert(info == 0, "tzrzf failed")

    ! f77 reference
    A_work = A_rz
    C_rf = C0
    call cunmr3('L', 'N', N, P, M, L, A_work, M, Tau, C_rf, N, work, info)
    info_rf = info
    call assert(info_rf == 0, "f77 cunmr3 failed")

    ! mfi: side = 'L', default trans
    A_work = A_rz
    C_mfi = C0
    call mfi_unmr3(A_work, Tau, C_mfi, L, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(C_mfi - C_rf) <= tol * max(1.0_wp, maxval(abs(C_rf)))), &
        "different results for mfi_unmr3 (side = 'L')")

    ! Round trip: Q^H Q = I
    A_work = A_rz
    call mfi_unmr3(A_work, Tau, C_mfi, L, trans='C', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(C_mfi - C0) <= tol * max(1.0_wp, maxval(abs(C0)))), &
        "mfi_unmr3: Q^H Q is not the identity")

    ! Smaller meaningful part l = 1
    A_work = A_rz
    C_rf = C0
    call cunmr3('L', 'N', N, P, M, 1, A_work, M, Tau, C_rf, N, work, info)
    call assert(info == 0, "f77 cunmr3 failed (l = 1)")
    A_work = A_rz
    C_mfi = C0
    call mfi_unmr3(A_work, Tau, C_mfi, 1, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(C_mfi - C_rf) <= tol * max(1.0_wp, maxval(abs(C_rf)))), &
        "different results for mfi_unmr3 (l = 1)")

    ! side = 'R'
    do j = 1, N
        do i = 1, P
            C0r(i,j) = real(j, wp) + 0.25_wp * real(i, wp)
        end do
    end do
    A_work = A_rz
    C_rfr = C0r
    call cunmr3('R', 'N', P, N, M, L, A_work, M, Tau, C_rfr, P, work, info)
    call assert(info == 0, "f77 cunmr3 failed (side = 'R')")
    A_work = A_rz
    C_mfir = C0r
    call mfi_unmr3(A_work, Tau, C_mfir, L, side='R', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(C_mfir - C_rfr) <= tol * max(1.0_wp, maxval(abs(C_rfr)))), &
        "different results for mfi_unmr3 (side = 'R')")

    ! Quick returns: k = 0 and l = 0 leave c unchanged
    A_work = A_rz
    C_mfi = C0
    call mfi_unmr3(A_work, Tau(1:0), C_mfi, L, info=info_mfi)
    call assert(info_mfi == 0 .and. all(C_mfi == C0), "k = 0 changed c in mfi_unmr3")
    C_rf = C0
    call cunmr3('L', 'N', N, P, M, 0, A_work, M, Tau, C_rf, N, work, info)
    call assert(info == 0, "f77 cunmr3 failed (l = 0)")
    A_work = A_rz
    C_mfi = C0
    call mfi_unmr3(A_work, Tau, C_mfi, 0, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(C_mfi - C_rf) <= tol * max(1.0_wp, maxval(abs(C_rf)))), &
        "different results for mfi_unmr3 (l = 0)")

    ! Lowercase selectors
    A_work = A_rz
    C_rf = C0
    call cunmr3('L', 'N', N, P, M, L, A_work, M, Tau, C_rf, N, work, info)
    call assert(info == 0, "f77 cunmr3 failed (lowercase reference)")
    A_work = A_rz
    C_mfi = C0
    call mfi_unmr3(A_work, Tau, C_mfi, L, side='l', trans='n', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(C_mfi - C_rf) <= tol * max(1.0_wp, maxval(abs(C_rf)))), &
        "different results for mfi_unmr3 (lowercase)")

    ! Error paths
    A_work = A_rz
    call mfi_unmr3(A_work, Tau, C_mfi, N+1, info=info_mfi)
    call assert(info_mfi == -1001, "l larger than a's columns not rejected by mfi_unmr3")

    call mfi_unmr3(A_work(1:M-1,:), Tau, C_mfi, L, info=info_mfi)
    call assert(info_mfi == -1001, "a with fewer rows than tau not rejected by mfi_unmr3")

    A_trim = A_rz(1:M,1:L)
    call mfi_unmr3(A_trim, Tau, C_mfi, L, info=info_mfi)
    call assert(info_mfi == -1001, "a with fewer columns than c's rows not rejected by mfi_unmr3")

    call mfi_unmr3(A_work, Tau, C_mfi(1:M-1,:), L, info=info_mfi)
    call assert(info_mfi == -1001, "k larger than c's rows not rejected by mfi_unmr3")

    call mfi_unmr3(A_work, Tau, C_mfi, L, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_unmr3")

    ! side = 'R' uses nq = size(c,2): with c (5, 4) four columns of a suffice
    A_work = A_rz
    C_rf = C0
    call cunmr3('R', 'N', N, P, M, L, A_work(:,1:4), M, Tau, C_rf, N, work, info)
    call assert(info == 0, "f77 cunmr3 failed (side = 'R', 4 columns)")
    A_work = A_rz
    C_mfi = C0
    call mfi_unmr3(A_work(:,1:4), Tau, C_mfi, L, side='R', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(C_mfi - C_rf) <= tol * max(1.0_wp, maxval(abs(C_rf)))), &
        "different results for mfi_unmr3 (side = 'R', 4 columns)")

    call assert(all(A_work == A_rz), "a modified by mfi_unmr3 on error")

    call mfi_force_cpu()
end subroutine
subroutine test_zunmr3_gpu
    use f77_lapack, only: zunmr3, f77_unmr3, ztzrzf
    use mfi_blas
    use mfi_lapack, only: mfi_unmr3

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 3, N = 5, P = 4, L = N - M
    complex(REAL64) :: A(M,N), A_rz(M,N), A_work(M,N), A_trim(M,L), Tau(M)
    complex(REAL64) :: C0(N,P), C_rf(N,P), C_mfi(N,P)
    complex(REAL64) :: C0r(P,N), C_rfr(P,N), C_mfir(P,N)
    complex(REAL64) :: work(64)
    real(REAL64) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    do j = 1, N
        do i = 1, M
            A(i,j) = 1.0_wp / real(i+j, wp)
        end do
    end do
    do j = 1, P
        do i = 1, N
            C0(i,j) = real(i, wp) - 0.5_wp * real(j, wp)
        end do
    end do

    ! RZ factorization of A (its own f77 interface is covered elsewhere)
    A_rz = A
    call ztzrzf(M, N, A_rz, M, Tau, work, size(work), info)
    call assert(info == 0, "tzrzf failed")

    ! f77 reference
    A_work = A_rz
    C_rf = C0
    call zunmr3('L', 'N', N, P, M, L, A_work, M, Tau, C_rf, N, work, info)
    info_rf = info
    call assert(info_rf == 0, "f77 zunmr3 failed")

    ! mfi: side = 'L', default trans
    A_work = A_rz
    C_mfi = C0
    call mfi_unmr3(A_work, Tau, C_mfi, L, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(C_mfi - C_rf) <= tol * max(1.0_wp, maxval(abs(C_rf)))), &
        "different results for mfi_unmr3 (side = 'L')")

    ! Round trip: Q^H Q = I
    A_work = A_rz
    call mfi_unmr3(A_work, Tau, C_mfi, L, trans='C', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(C_mfi - C0) <= tol * max(1.0_wp, maxval(abs(C0)))), &
        "mfi_unmr3: Q^H Q is not the identity")

    ! Smaller meaningful part l = 1
    A_work = A_rz
    C_rf = C0
    call zunmr3('L', 'N', N, P, M, 1, A_work, M, Tau, C_rf, N, work, info)
    call assert(info == 0, "f77 zunmr3 failed (l = 1)")
    A_work = A_rz
    C_mfi = C0
    call mfi_unmr3(A_work, Tau, C_mfi, 1, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(C_mfi - C_rf) <= tol * max(1.0_wp, maxval(abs(C_rf)))), &
        "different results for mfi_unmr3 (l = 1)")

    ! side = 'R'
    do j = 1, N
        do i = 1, P
            C0r(i,j) = real(j, wp) + 0.25_wp * real(i, wp)
        end do
    end do
    A_work = A_rz
    C_rfr = C0r
    call zunmr3('R', 'N', P, N, M, L, A_work, M, Tau, C_rfr, P, work, info)
    call assert(info == 0, "f77 zunmr3 failed (side = 'R')")
    A_work = A_rz
    C_mfir = C0r
    call mfi_unmr3(A_work, Tau, C_mfir, L, side='R', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(C_mfir - C_rfr) <= tol * max(1.0_wp, maxval(abs(C_rfr)))), &
        "different results for mfi_unmr3 (side = 'R')")

    ! Quick returns: k = 0 and l = 0 leave c unchanged
    A_work = A_rz
    C_mfi = C0
    call mfi_unmr3(A_work, Tau(1:0), C_mfi, L, info=info_mfi)
    call assert(info_mfi == 0 .and. all(C_mfi == C0), "k = 0 changed c in mfi_unmr3")
    C_rf = C0
    call zunmr3('L', 'N', N, P, M, 0, A_work, M, Tau, C_rf, N, work, info)
    call assert(info == 0, "f77 zunmr3 failed (l = 0)")
    A_work = A_rz
    C_mfi = C0
    call mfi_unmr3(A_work, Tau, C_mfi, 0, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(C_mfi - C_rf) <= tol * max(1.0_wp, maxval(abs(C_rf)))), &
        "different results for mfi_unmr3 (l = 0)")

    ! Lowercase selectors
    A_work = A_rz
    C_rf = C0
    call zunmr3('L', 'N', N, P, M, L, A_work, M, Tau, C_rf, N, work, info)
    call assert(info == 0, "f77 zunmr3 failed (lowercase reference)")
    A_work = A_rz
    C_mfi = C0
    call mfi_unmr3(A_work, Tau, C_mfi, L, side='l', trans='n', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(C_mfi - C_rf) <= tol * max(1.0_wp, maxval(abs(C_rf)))), &
        "different results for mfi_unmr3 (lowercase)")

    ! Error paths
    A_work = A_rz
    call mfi_unmr3(A_work, Tau, C_mfi, N+1, info=info_mfi)
    call assert(info_mfi == -1001, "l larger than a's columns not rejected by mfi_unmr3")

    call mfi_unmr3(A_work(1:M-1,:), Tau, C_mfi, L, info=info_mfi)
    call assert(info_mfi == -1001, "a with fewer rows than tau not rejected by mfi_unmr3")

    A_trim = A_rz(1:M,1:L)
    call mfi_unmr3(A_trim, Tau, C_mfi, L, info=info_mfi)
    call assert(info_mfi == -1001, "a with fewer columns than c's rows not rejected by mfi_unmr3")

    call mfi_unmr3(A_work, Tau, C_mfi(1:M-1,:), L, info=info_mfi)
    call assert(info_mfi == -1001, "k larger than c's rows not rejected by mfi_unmr3")

    call mfi_unmr3(A_work, Tau, C_mfi, L, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_unmr3")

    ! side = 'R' uses nq = size(c,2): with c (5, 4) four columns of a suffice
    A_work = A_rz
    C_rf = C0
    call zunmr3('R', 'N', N, P, M, L, A_work(:,1:4), M, Tau, C_rf, N, work, info)
    call assert(info == 0, "f77 zunmr3 failed (side = 'R', 4 columns)")
    A_work = A_rz
    C_mfi = C0
    call mfi_unmr3(A_work(:,1:4), Tau, C_mfi, L, side='R', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(C_mfi - C_rf) <= tol * max(1.0_wp, maxval(abs(C_rf)))), &
        "different results for mfi_unmr3 (side = 'R', 4 columns)")

    call assert(all(A_work == A_rz), "a modified by mfi_unmr3 on error")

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


