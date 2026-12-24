  program test_trexc_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: strexc, dtrexc, ctrexc, ztrexc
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
 call test_strexc_gpu 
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
        "testing [31ms[0m mfi_trexc ([32mGPU[0m) against [31mstrexc[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dtrexc_gpu 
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
        "testing [32md[0m mfi_trexc ([32mGPU[0m) against [32mdtrexc[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ctrexc_gpu 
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
        "testing [34mc[0m mfi_trexc ([32mGPU[0m) against [34mctrexc[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ztrexc_gpu 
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
        "testing [33mz[0m mfi_trexc ([32mGPU[0m) against [33mztrexc[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_strexc_gpu
    use f77_lapack, only: strexc
    use mfi_blas
    use mfi_lapack, only: mfi_trexc

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    real(REAL32) :: T(N,N), T_f77(N,N), T_mfi(N,N)
    real(REAL32) :: Q(N,N), Q_f77(N,N), Q_mfi(N,N)
    real(REAL32) :: work(N)
    real(REAL32) :: tol
    integer :: info, info_mfi, ifst, ilst, ifst_f, ilst_f, ifst_m, ilst_m, i, j

    call mfi_force_gpu()

    tol = 10 * sqrt(epsilon(1.0_wp))

    ! Build a Schur form
    T = 0.0_wp
    Q = 0.0_wp
    do i = 1, N
        Q(i,i) = 1.0_wp
    end do
    ! 2x2 block at (1:2,1:2) with eigenvalues 1 +/- sqrt(6)*i, and a 1x1 block at (3,3)
    T(1,1) = 1.0_wp;  T(1,2) = 2.0_wp;  T(1,3) = 0.5_wp
    T(2,1) = -3.0_wp; T(2,2) = 1.0_wp;  T(2,3) = 0.2_wp
    T(3,3) = 5.0_wp

    ! compq = 'N' (no Q update)
    T_f77 = T
    ifst_f = 1; ilst_f = N
    call strexc('N', N, T_f77, N, Q_f77(1:1,1:1), 1, ifst_f, ilst_f, work, info)
    call assert(info == 0, "f77 strexc failed")

    T_mfi = T
    ifst_m = 1; ilst_m = N
    call mfi_trexc(T_mfi, ifst_m, ilst_m, info=info_mfi)
    call assert(info_mfi == info .and. ifst_m == ifst_f .and. ilst_m == ilst_f, &
        "different info/indices for mfi_trexc")
    call assert(all(abs(T_mfi - T_f77) <= tol * max(1.0_wp, maxval(abs(T_f77)))), &
        "different results for mfi_trexc")

    ! compq = 'V' (update Q)
    T_f77 = T; Q_f77 = Q
    ifst_f = 1; ilst_f = N
    call strexc('V', N, T_f77, N, Q_f77, N, ifst_f, ilst_f, work, info)
    call assert(info == 0, "f77 strexc failed (V)")

    T_mfi = T; Q_mfi = Q
    ifst_m = 1; ilst_m = N
    call mfi_trexc(T_mfi, ifst_m, ilst_m, q=Q_mfi, info=info_mfi)
    call assert(info_mfi == info .and. ifst_m == ifst_f .and. ilst_m == ilst_f, &
        "different info/indices for mfi_trexc (V)")
    call assert(all(abs(T_mfi - T_f77) <= tol * max(1.0_wp, maxval(abs(T_f77)))), &
        "different T for mfi_trexc (V)")
    call assert(all(abs(Q_mfi - Q_f77) <= tol * max(1.0_wp, maxval(abs(Q_f77)))), &
        "different Q for mfi_trexc (V)")

    ! Error paths
    T_mfi = T; ifst_m = 1; ilst_m = N
    call mfi_trexc(T_mfi(1:2,1:N), ifst_m, ilst_m, info=info_mfi)
    call assert(info_mfi == -1001, "non-square t not rejected by mfi_trexc")
    T_mfi = T; ifst_m = 1; ilst_m = N
    call mfi_trexc(T_mfi, ifst_m, ilst_m, q=Q_mfi(1:2,1:2), info=info_mfi)
    call assert(info_mfi == -1001, "short q not rejected by mfi_trexc")
    T_mfi = T; ifst_m = 1; ilst_m = N
    call mfi_trexc(T_mfi, ifst_m, ilst_m, compq='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid compq not rejected by mfi_trexc")
    T_mfi = T; ifst_m = 1; ilst_m = N
    call mfi_trexc(T_mfi, ifst_m, ilst_m, compq='V', info=info_mfi)
    call assert(info_mfi == -1001, "compq='V' without q not rejected by mfi_trexc")

    call mfi_force_cpu()
end subroutine
subroutine test_dtrexc_gpu
    use f77_lapack, only: dtrexc
    use mfi_blas
    use mfi_lapack, only: mfi_trexc

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    real(REAL64) :: T(N,N), T_f77(N,N), T_mfi(N,N)
    real(REAL64) :: Q(N,N), Q_f77(N,N), Q_mfi(N,N)
    real(REAL64) :: work(N)
    real(REAL64) :: tol
    integer :: info, info_mfi, ifst, ilst, ifst_f, ilst_f, ifst_m, ilst_m, i, j

    call mfi_force_gpu()

    tol = 10 * sqrt(epsilon(1.0_wp))

    ! Build a Schur form
    T = 0.0_wp
    Q = 0.0_wp
    do i = 1, N
        Q(i,i) = 1.0_wp
    end do
    ! 2x2 block at (1:2,1:2) with eigenvalues 1 +/- sqrt(6)*i, and a 1x1 block at (3,3)
    T(1,1) = 1.0_wp;  T(1,2) = 2.0_wp;  T(1,3) = 0.5_wp
    T(2,1) = -3.0_wp; T(2,2) = 1.0_wp;  T(2,3) = 0.2_wp
    T(3,3) = 5.0_wp

    ! compq = 'N' (no Q update)
    T_f77 = T
    ifst_f = 1; ilst_f = N
    call dtrexc('N', N, T_f77, N, Q_f77(1:1,1:1), 1, ifst_f, ilst_f, work, info)
    call assert(info == 0, "f77 dtrexc failed")

    T_mfi = T
    ifst_m = 1; ilst_m = N
    call mfi_trexc(T_mfi, ifst_m, ilst_m, info=info_mfi)
    call assert(info_mfi == info .and. ifst_m == ifst_f .and. ilst_m == ilst_f, &
        "different info/indices for mfi_trexc")
    call assert(all(abs(T_mfi - T_f77) <= tol * max(1.0_wp, maxval(abs(T_f77)))), &
        "different results for mfi_trexc")

    ! compq = 'V' (update Q)
    T_f77 = T; Q_f77 = Q
    ifst_f = 1; ilst_f = N
    call dtrexc('V', N, T_f77, N, Q_f77, N, ifst_f, ilst_f, work, info)
    call assert(info == 0, "f77 dtrexc failed (V)")

    T_mfi = T; Q_mfi = Q
    ifst_m = 1; ilst_m = N
    call mfi_trexc(T_mfi, ifst_m, ilst_m, q=Q_mfi, info=info_mfi)
    call assert(info_mfi == info .and. ifst_m == ifst_f .and. ilst_m == ilst_f, &
        "different info/indices for mfi_trexc (V)")
    call assert(all(abs(T_mfi - T_f77) <= tol * max(1.0_wp, maxval(abs(T_f77)))), &
        "different T for mfi_trexc (V)")
    call assert(all(abs(Q_mfi - Q_f77) <= tol * max(1.0_wp, maxval(abs(Q_f77)))), &
        "different Q for mfi_trexc (V)")

    ! Error paths
    T_mfi = T; ifst_m = 1; ilst_m = N
    call mfi_trexc(T_mfi(1:2,1:N), ifst_m, ilst_m, info=info_mfi)
    call assert(info_mfi == -1001, "non-square t not rejected by mfi_trexc")
    T_mfi = T; ifst_m = 1; ilst_m = N
    call mfi_trexc(T_mfi, ifst_m, ilst_m, q=Q_mfi(1:2,1:2), info=info_mfi)
    call assert(info_mfi == -1001, "short q not rejected by mfi_trexc")
    T_mfi = T; ifst_m = 1; ilst_m = N
    call mfi_trexc(T_mfi, ifst_m, ilst_m, compq='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid compq not rejected by mfi_trexc")
    T_mfi = T; ifst_m = 1; ilst_m = N
    call mfi_trexc(T_mfi, ifst_m, ilst_m, compq='V', info=info_mfi)
    call assert(info_mfi == -1001, "compq='V' without q not rejected by mfi_trexc")

    call mfi_force_cpu()
end subroutine
subroutine test_ctrexc_gpu
    use f77_lapack, only: ctrexc
    use mfi_blas
    use mfi_lapack, only: mfi_trexc

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    complex(REAL32) :: T(N,N), T_f77(N,N), T_mfi(N,N)
    complex(REAL32) :: Q(N,N), Q_f77(N,N), Q_mfi(N,N)
    real(REAL32) :: tol
    integer :: info, info_mfi, ifst, ilst, ifst_f, ilst_f, ifst_m, ilst_m, i, j

    call mfi_force_gpu()

    tol = 10 * sqrt(epsilon(1.0_wp))

    ! Build a Schur form
    T = 0.0_wp
    Q = 0.0_wp
    do i = 1, N
        Q(i,i) = 1.0_wp
    end do
    ! Upper triangular (complex Schur form)
    T(1,1) = cmplx(1.0_wp,  0.5_wp, wp); T(1,2) = cmplx(0.2_wp, -0.1_wp, wp); T(1,3) = cmplx(0.3_wp, 0.0_wp, wp)
    T(2,2) = cmplx(2.0_wp, -1.0_wp, wp); T(2,3) = cmplx(-0.4_wp, 0.2_wp, wp)
    T(3,3) = cmplx(5.0_wp,  0.0_wp, wp)

    ! compq = 'N' (no Q update)
    T_f77 = T
    ifst_f = 1; ilst_f = N
    call ctrexc('N', N, T_f77, N, Q_f77(1:1,1:1), 1, ifst_f, ilst_f, info)
    call assert(info == 0, "f77 ctrexc failed")

    T_mfi = T
    ifst_m = 1; ilst_m = N
    call mfi_trexc(T_mfi, ifst_m, ilst_m, info=info_mfi)
    call assert(info_mfi == info .and. ifst_m == ifst_f .and. ilst_m == ilst_f, &
        "different info/indices for mfi_trexc")
    call assert(all(abs(T_mfi - T_f77) <= tol * max(1.0_wp, maxval(abs(T_f77)))), &
        "different results for mfi_trexc")

    ! compq = 'V' (update Q)
    T_f77 = T; Q_f77 = Q
    ifst_f = 1; ilst_f = N
    call ctrexc('V', N, T_f77, N, Q_f77, N, ifst_f, ilst_f, info)
    call assert(info == 0, "f77 ctrexc failed (V)")

    T_mfi = T; Q_mfi = Q
    ifst_m = 1; ilst_m = N
    call mfi_trexc(T_mfi, ifst_m, ilst_m, q=Q_mfi, info=info_mfi)
    call assert(info_mfi == info .and. ifst_m == ifst_f .and. ilst_m == ilst_f, &
        "different info/indices for mfi_trexc (V)")
    call assert(all(abs(T_mfi - T_f77) <= tol * max(1.0_wp, maxval(abs(T_f77)))), &
        "different T for mfi_trexc (V)")
    call assert(all(abs(Q_mfi - Q_f77) <= tol * max(1.0_wp, maxval(abs(Q_f77)))), &
        "different Q for mfi_trexc (V)")

    ! Error paths
    T_mfi = T; ifst_m = 1; ilst_m = N
    call mfi_trexc(T_mfi(1:2,1:N), ifst_m, ilst_m, info=info_mfi)
    call assert(info_mfi == -1001, "non-square t not rejected by mfi_trexc")
    T_mfi = T; ifst_m = 1; ilst_m = N
    call mfi_trexc(T_mfi, ifst_m, ilst_m, q=Q_mfi(1:2,1:2), info=info_mfi)
    call assert(info_mfi == -1001, "short q not rejected by mfi_trexc")
    T_mfi = T; ifst_m = 1; ilst_m = N
    call mfi_trexc(T_mfi, ifst_m, ilst_m, compq='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid compq not rejected by mfi_trexc")
    T_mfi = T; ifst_m = 1; ilst_m = N
    call mfi_trexc(T_mfi, ifst_m, ilst_m, compq='V', info=info_mfi)
    call assert(info_mfi == -1001, "compq='V' without q not rejected by mfi_trexc")

    call mfi_force_cpu()
end subroutine
subroutine test_ztrexc_gpu
    use f77_lapack, only: ztrexc
    use mfi_blas
    use mfi_lapack, only: mfi_trexc

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    complex(REAL64) :: T(N,N), T_f77(N,N), T_mfi(N,N)
    complex(REAL64) :: Q(N,N), Q_f77(N,N), Q_mfi(N,N)
    real(REAL64) :: tol
    integer :: info, info_mfi, ifst, ilst, ifst_f, ilst_f, ifst_m, ilst_m, i, j

    call mfi_force_gpu()

    tol = 10 * sqrt(epsilon(1.0_wp))

    ! Build a Schur form
    T = 0.0_wp
    Q = 0.0_wp
    do i = 1, N
        Q(i,i) = 1.0_wp
    end do
    ! Upper triangular (complex Schur form)
    T(1,1) = cmplx(1.0_wp,  0.5_wp, wp); T(1,2) = cmplx(0.2_wp, -0.1_wp, wp); T(1,3) = cmplx(0.3_wp, 0.0_wp, wp)
    T(2,2) = cmplx(2.0_wp, -1.0_wp, wp); T(2,3) = cmplx(-0.4_wp, 0.2_wp, wp)
    T(3,3) = cmplx(5.0_wp,  0.0_wp, wp)

    ! compq = 'N' (no Q update)
    T_f77 = T
    ifst_f = 1; ilst_f = N
    call ztrexc('N', N, T_f77, N, Q_f77(1:1,1:1), 1, ifst_f, ilst_f, info)
    call assert(info == 0, "f77 ztrexc failed")

    T_mfi = T
    ifst_m = 1; ilst_m = N
    call mfi_trexc(T_mfi, ifst_m, ilst_m, info=info_mfi)
    call assert(info_mfi == info .and. ifst_m == ifst_f .and. ilst_m == ilst_f, &
        "different info/indices for mfi_trexc")
    call assert(all(abs(T_mfi - T_f77) <= tol * max(1.0_wp, maxval(abs(T_f77)))), &
        "different results for mfi_trexc")

    ! compq = 'V' (update Q)
    T_f77 = T; Q_f77 = Q
    ifst_f = 1; ilst_f = N
    call ztrexc('V', N, T_f77, N, Q_f77, N, ifst_f, ilst_f, info)
    call assert(info == 0, "f77 ztrexc failed (V)")

    T_mfi = T; Q_mfi = Q
    ifst_m = 1; ilst_m = N
    call mfi_trexc(T_mfi, ifst_m, ilst_m, q=Q_mfi, info=info_mfi)
    call assert(info_mfi == info .and. ifst_m == ifst_f .and. ilst_m == ilst_f, &
        "different info/indices for mfi_trexc (V)")
    call assert(all(abs(T_mfi - T_f77) <= tol * max(1.0_wp, maxval(abs(T_f77)))), &
        "different T for mfi_trexc (V)")
    call assert(all(abs(Q_mfi - Q_f77) <= tol * max(1.0_wp, maxval(abs(Q_f77)))), &
        "different Q for mfi_trexc (V)")

    ! Error paths
    T_mfi = T; ifst_m = 1; ilst_m = N
    call mfi_trexc(T_mfi(1:2,1:N), ifst_m, ilst_m, info=info_mfi)
    call assert(info_mfi == -1001, "non-square t not rejected by mfi_trexc")
    T_mfi = T; ifst_m = 1; ilst_m = N
    call mfi_trexc(T_mfi, ifst_m, ilst_m, q=Q_mfi(1:2,1:2), info=info_mfi)
    call assert(info_mfi == -1001, "short q not rejected by mfi_trexc")
    T_mfi = T; ifst_m = 1; ilst_m = N
    call mfi_trexc(T_mfi, ifst_m, ilst_m, compq='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid compq not rejected by mfi_trexc")
    T_mfi = T; ifst_m = 1; ilst_m = N
    call mfi_trexc(T_mfi, ifst_m, ilst_m, compq='V', info=info_mfi)
    call assert(info_mfi == -1001, "compq='V' without q not rejected by mfi_trexc")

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


