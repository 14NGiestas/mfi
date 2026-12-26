  program test_tgexc_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: stgexc, dtgexc, ctgexc, ztgexc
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
 call test_stgexc_gpu 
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
        "testing [31ms[0m mfi_tgexc ([32mGPU[0m) against [31mstgexc[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dtgexc_gpu 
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
        "testing [32md[0m mfi_tgexc ([32mGPU[0m) against [32mdtgexc[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ctgexc_gpu 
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
        "testing [34mc[0m mfi_tgexc ([32mGPU[0m) against [34mctgexc[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ztgexc_gpu 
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
        "testing [33mz[0m mfi_tgexc ([32mGPU[0m) against [33mztgexc[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_stgexc_gpu
    use f77_lapack, only: stgexc
    use mfi_blas
    use mfi_lapack, only: mfi_tgexc

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    real(REAL32) :: A(N,N), B(N,N), A_f77(N,N), B_f77(N,N), A_mfi(N,N), B_mfi(N,N)
    real(REAL32) :: Q(N,N), Z(N,N), Q_f77(N,N), Z_f77(N,N), Q_mfi(N,N), Z_mfi(N,N)
    real(REAL32) :: work(64)
    real(REAL32) :: tol
    integer :: info, info_mfi, ifst, ilst, ifst_f, ilst_f, ifst_m, ilst_m, i, j

    call mfi_force_gpu()

    tol = 10 * sqrt(epsilon(1.0_wp))
    A = 0.0_wp; B = 0.0_wp; Q = 0.0_wp; Z = 0.0_wp
    do i = 1, N
        Q(i,i) = 1.0_wp; Z(i,i) = 1.0_wp; B(i,i) = 1.0_wp
    end do
    A(1,1) = 1.0_wp; A(1,2) = 2.0_wp; A(1,3) = 0.5_wp
    A(2,1) = -3.0_wp; A(2,2) = 1.0_wp; A(2,3) = 0.2_wp
    A(3,3) = 5.0_wp
    B(1,1) = 1.0_wp; B(2,2) = 1.0_wp; B(3,3) = 2.0_wp

    ! wantq/wantz = .false.
    A_f77 = A; B_f77 = B; Q_f77 = Q; Z_f77 = Z; ifst_f = 1; ilst_f = N
    call stgexc(.false., .false., N, A_f77, N, B_f77, N, Q_f77, 1, Z_f77, 1, ifst_f, ilst_f, work, size(work), info)
    call assert(info == 0, "f77 stgexc failed")
    A_mfi = A; B_mfi = B; ifst_m = 1; ilst_m = N
    call mfi_tgexc(A_mfi, B_mfi, ifst_m, ilst_m, info=info_mfi)
    call assert(info_mfi == info .and. ifst_m == ifst_f .and. ilst_m == ilst_f, &
        "different info/indices for mfi_tgexc")
    call assert(all(abs(A_mfi - A_f77) <= tol * max(1.0_wp, maxval(abs(A_f77)))), "different A for mfi_tgexc")
    call assert(all(abs(B_mfi - B_f77) <= tol * max(1.0_wp, maxval(abs(B_f77)))), "different B for mfi_tgexc")

    ! wantq/wantz = .true.
    A_f77 = A; B_f77 = B; Q_f77 = Q; Z_f77 = Z; ifst_f = 1; ilst_f = N
    call stgexc(.true., .true., N, A_f77, N, B_f77, N, Q_f77, N, Z_f77, N, ifst_f, ilst_f, work, size(work), info)
    call assert(info == 0, "f77 stgexc failed (QZ)")
    A_mfi = A; B_mfi = B; Q_mfi = Q; Z_mfi = Z; ifst_m = 1; ilst_m = N
    call mfi_tgexc(A_mfi, B_mfi, ifst_m, ilst_m, q=Q_mfi, z=Z_mfi, info=info_mfi)
    call assert(info_mfi == info .and. ifst_m == ifst_f .and. ilst_m == ilst_f, &
        "different info/indices for mfi_tgexc (QZ)")
    call assert(all(abs(A_mfi - A_f77) <= tol * max(1.0_wp, maxval(abs(A_f77)))), "different A for mfi_tgexc (QZ)")
    call assert(all(abs(B_mfi - B_f77) <= tol * max(1.0_wp, maxval(abs(B_f77)))), "different B for mfi_tgexc (QZ)")
    call assert(all(abs(Q_mfi - Q_f77) <= tol * max(1.0_wp, maxval(abs(Q_f77)))), "different Q for mfi_tgexc (QZ)")
    call assert(all(abs(Z_mfi - Z_f77) <= tol * max(1.0_wp, maxval(abs(Z_f77)))), "different Z for mfi_tgexc (QZ)")

    ! Error paths
    A_mfi = A; B_mfi = B; ifst_m = 1; ilst_m = N
    call mfi_tgexc(A_mfi(1:2,1:N), B_mfi, ifst_m, ilst_m, info=info_mfi)
    call assert(info_mfi == -1001, "non-square a not rejected by mfi_tgexc")
    A_mfi = A; B_mfi = B; ifst_m = 1; ilst_m = N
    call mfi_tgexc(A_mfi, B_mfi(1:2,1:N), ifst_m, ilst_m, info=info_mfi)
    call assert(info_mfi == -1001, "non-square b not rejected by mfi_tgexc")
    A_mfi = A; B_mfi = B; Q_mfi = Q; ifst_m = 1; ilst_m = N
    call mfi_tgexc(A_mfi, B_mfi, ifst_m, ilst_m, q=Q_mfi(1:2,1:2), info=info_mfi)
    call assert(info_mfi == -1001, "short q not rejected by mfi_tgexc")
    A_mfi = A; B_mfi = B; Z_mfi = Z; ifst_m = 1; ilst_m = N
    call mfi_tgexc(A_mfi, B_mfi, ifst_m, ilst_m, z=Z_mfi(1:2,1:2), info=info_mfi)
    call assert(info_mfi == -1001, "short z not rejected by mfi_tgexc")

    call mfi_force_cpu()
end subroutine
subroutine test_dtgexc_gpu
    use f77_lapack, only: dtgexc
    use mfi_blas
    use mfi_lapack, only: mfi_tgexc

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    real(REAL64) :: A(N,N), B(N,N), A_f77(N,N), B_f77(N,N), A_mfi(N,N), B_mfi(N,N)
    real(REAL64) :: Q(N,N), Z(N,N), Q_f77(N,N), Z_f77(N,N), Q_mfi(N,N), Z_mfi(N,N)
    real(REAL64) :: work(64)
    real(REAL64) :: tol
    integer :: info, info_mfi, ifst, ilst, ifst_f, ilst_f, ifst_m, ilst_m, i, j

    call mfi_force_gpu()

    tol = 10 * sqrt(epsilon(1.0_wp))
    A = 0.0_wp; B = 0.0_wp; Q = 0.0_wp; Z = 0.0_wp
    do i = 1, N
        Q(i,i) = 1.0_wp; Z(i,i) = 1.0_wp; B(i,i) = 1.0_wp
    end do
    A(1,1) = 1.0_wp; A(1,2) = 2.0_wp; A(1,3) = 0.5_wp
    A(2,1) = -3.0_wp; A(2,2) = 1.0_wp; A(2,3) = 0.2_wp
    A(3,3) = 5.0_wp
    B(1,1) = 1.0_wp; B(2,2) = 1.0_wp; B(3,3) = 2.0_wp

    ! wantq/wantz = .false.
    A_f77 = A; B_f77 = B; Q_f77 = Q; Z_f77 = Z; ifst_f = 1; ilst_f = N
    call dtgexc(.false., .false., N, A_f77, N, B_f77, N, Q_f77, 1, Z_f77, 1, ifst_f, ilst_f, work, size(work), info)
    call assert(info == 0, "f77 dtgexc failed")
    A_mfi = A; B_mfi = B; ifst_m = 1; ilst_m = N
    call mfi_tgexc(A_mfi, B_mfi, ifst_m, ilst_m, info=info_mfi)
    call assert(info_mfi == info .and. ifst_m == ifst_f .and. ilst_m == ilst_f, &
        "different info/indices for mfi_tgexc")
    call assert(all(abs(A_mfi - A_f77) <= tol * max(1.0_wp, maxval(abs(A_f77)))), "different A for mfi_tgexc")
    call assert(all(abs(B_mfi - B_f77) <= tol * max(1.0_wp, maxval(abs(B_f77)))), "different B for mfi_tgexc")

    ! wantq/wantz = .true.
    A_f77 = A; B_f77 = B; Q_f77 = Q; Z_f77 = Z; ifst_f = 1; ilst_f = N
    call dtgexc(.true., .true., N, A_f77, N, B_f77, N, Q_f77, N, Z_f77, N, ifst_f, ilst_f, work, size(work), info)
    call assert(info == 0, "f77 dtgexc failed (QZ)")
    A_mfi = A; B_mfi = B; Q_mfi = Q; Z_mfi = Z; ifst_m = 1; ilst_m = N
    call mfi_tgexc(A_mfi, B_mfi, ifst_m, ilst_m, q=Q_mfi, z=Z_mfi, info=info_mfi)
    call assert(info_mfi == info .and. ifst_m == ifst_f .and. ilst_m == ilst_f, &
        "different info/indices for mfi_tgexc (QZ)")
    call assert(all(abs(A_mfi - A_f77) <= tol * max(1.0_wp, maxval(abs(A_f77)))), "different A for mfi_tgexc (QZ)")
    call assert(all(abs(B_mfi - B_f77) <= tol * max(1.0_wp, maxval(abs(B_f77)))), "different B for mfi_tgexc (QZ)")
    call assert(all(abs(Q_mfi - Q_f77) <= tol * max(1.0_wp, maxval(abs(Q_f77)))), "different Q for mfi_tgexc (QZ)")
    call assert(all(abs(Z_mfi - Z_f77) <= tol * max(1.0_wp, maxval(abs(Z_f77)))), "different Z for mfi_tgexc (QZ)")

    ! Error paths
    A_mfi = A; B_mfi = B; ifst_m = 1; ilst_m = N
    call mfi_tgexc(A_mfi(1:2,1:N), B_mfi, ifst_m, ilst_m, info=info_mfi)
    call assert(info_mfi == -1001, "non-square a not rejected by mfi_tgexc")
    A_mfi = A; B_mfi = B; ifst_m = 1; ilst_m = N
    call mfi_tgexc(A_mfi, B_mfi(1:2,1:N), ifst_m, ilst_m, info=info_mfi)
    call assert(info_mfi == -1001, "non-square b not rejected by mfi_tgexc")
    A_mfi = A; B_mfi = B; Q_mfi = Q; ifst_m = 1; ilst_m = N
    call mfi_tgexc(A_mfi, B_mfi, ifst_m, ilst_m, q=Q_mfi(1:2,1:2), info=info_mfi)
    call assert(info_mfi == -1001, "short q not rejected by mfi_tgexc")
    A_mfi = A; B_mfi = B; Z_mfi = Z; ifst_m = 1; ilst_m = N
    call mfi_tgexc(A_mfi, B_mfi, ifst_m, ilst_m, z=Z_mfi(1:2,1:2), info=info_mfi)
    call assert(info_mfi == -1001, "short z not rejected by mfi_tgexc")

    call mfi_force_cpu()
end subroutine
subroutine test_ctgexc_gpu
    use f77_lapack, only: ctgexc
    use mfi_blas
    use mfi_lapack, only: mfi_tgexc

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    complex(REAL32) :: A(N,N), B(N,N), A_f77(N,N), B_f77(N,N), A_mfi(N,N), B_mfi(N,N)
    complex(REAL32) :: Q(N,N), Z(N,N), Q_f77(N,N), Z_f77(N,N), Q_mfi(N,N), Z_mfi(N,N)
    real(REAL32) :: tol
    integer :: info, info_mfi, ifst, ilst, ifst_f, ilst_f, ifst_m, ilst_m, i, j

    call mfi_force_gpu()

    tol = 10 * sqrt(epsilon(1.0_wp))
    A = 0.0_wp; B = 0.0_wp; Q = 0.0_wp; Z = 0.0_wp
    do i = 1, N
        Q(i,i) = 1.0_wp; Z(i,i) = 1.0_wp; B(i,i) = 1.0_wp
    end do
    A(1,1) = cmplx(1.0_wp,0.5_wp,wp); A(1,2) = cmplx(0.2_wp,-0.1_wp,wp); A(1,3) = cmplx(0.3_wp,0.0_wp,wp)
    A(2,2) = cmplx(2.0_wp,-1.0_wp,wp); A(2,3) = cmplx(-0.4_wp,0.2_wp,wp)
    A(3,3) = cmplx(5.0_wp,0.0_wp,wp)
    B(1,1) = cmplx(1.0_wp,0.0_wp,wp); B(2,2) = cmplx(1.5_wp,0.1_wp,wp); B(3,3) = cmplx(2.0_wp,-0.2_wp,wp)

    ! wantq/wantz = .false.
    A_f77 = A; B_f77 = B; Q_f77 = Q; Z_f77 = Z; ifst_f = 1; ilst_f = N
    call ctgexc(.false., .false., N, A_f77, N, B_f77, N, Q_f77, 1, Z_f77, 1, ifst_f, ilst_f, info)
    call assert(info == 0, "f77 ctgexc failed")
    A_mfi = A; B_mfi = B; ifst_m = 1; ilst_m = N
    call mfi_tgexc(A_mfi, B_mfi, ifst_m, ilst_m, info=info_mfi)
    call assert(info_mfi == info .and. ifst_m == ifst_f .and. ilst_m == ilst_f, &
        "different info/indices for mfi_tgexc")
    call assert(all(abs(A_mfi - A_f77) <= tol * max(1.0_wp, maxval(abs(A_f77)))), "different A for mfi_tgexc")
    call assert(all(abs(B_mfi - B_f77) <= tol * max(1.0_wp, maxval(abs(B_f77)))), "different B for mfi_tgexc")

    ! wantq/wantz = .true.
    A_f77 = A; B_f77 = B; Q_f77 = Q; Z_f77 = Z; ifst_f = 1; ilst_f = N
    call ctgexc(.true., .true., N, A_f77, N, B_f77, N, Q_f77, N, Z_f77, N, ifst_f, ilst_f, info)
    call assert(info == 0, "f77 ctgexc failed (QZ)")
    A_mfi = A; B_mfi = B; Q_mfi = Q; Z_mfi = Z; ifst_m = 1; ilst_m = N
    call mfi_tgexc(A_mfi, B_mfi, ifst_m, ilst_m, q=Q_mfi, z=Z_mfi, info=info_mfi)
    call assert(info_mfi == info .and. ifst_m == ifst_f .and. ilst_m == ilst_f, &
        "different info/indices for mfi_tgexc (QZ)")
    call assert(all(abs(A_mfi - A_f77) <= tol * max(1.0_wp, maxval(abs(A_f77)))), "different A for mfi_tgexc (QZ)")
    call assert(all(abs(B_mfi - B_f77) <= tol * max(1.0_wp, maxval(abs(B_f77)))), "different B for mfi_tgexc (QZ)")
    call assert(all(abs(Q_mfi - Q_f77) <= tol * max(1.0_wp, maxval(abs(Q_f77)))), "different Q for mfi_tgexc (QZ)")
    call assert(all(abs(Z_mfi - Z_f77) <= tol * max(1.0_wp, maxval(abs(Z_f77)))), "different Z for mfi_tgexc (QZ)")

    ! Error paths
    A_mfi = A; B_mfi = B; ifst_m = 1; ilst_m = N
    call mfi_tgexc(A_mfi(1:2,1:N), B_mfi, ifst_m, ilst_m, info=info_mfi)
    call assert(info_mfi == -1001, "non-square a not rejected by mfi_tgexc")
    A_mfi = A; B_mfi = B; ifst_m = 1; ilst_m = N
    call mfi_tgexc(A_mfi, B_mfi(1:2,1:N), ifst_m, ilst_m, info=info_mfi)
    call assert(info_mfi == -1001, "non-square b not rejected by mfi_tgexc")
    A_mfi = A; B_mfi = B; Q_mfi = Q; ifst_m = 1; ilst_m = N
    call mfi_tgexc(A_mfi, B_mfi, ifst_m, ilst_m, q=Q_mfi(1:2,1:2), info=info_mfi)
    call assert(info_mfi == -1001, "short q not rejected by mfi_tgexc")
    A_mfi = A; B_mfi = B; Z_mfi = Z; ifst_m = 1; ilst_m = N
    call mfi_tgexc(A_mfi, B_mfi, ifst_m, ilst_m, z=Z_mfi(1:2,1:2), info=info_mfi)
    call assert(info_mfi == -1001, "short z not rejected by mfi_tgexc")

    call mfi_force_cpu()
end subroutine
subroutine test_ztgexc_gpu
    use f77_lapack, only: ztgexc
    use mfi_blas
    use mfi_lapack, only: mfi_tgexc

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    complex(REAL64) :: A(N,N), B(N,N), A_f77(N,N), B_f77(N,N), A_mfi(N,N), B_mfi(N,N)
    complex(REAL64) :: Q(N,N), Z(N,N), Q_f77(N,N), Z_f77(N,N), Q_mfi(N,N), Z_mfi(N,N)
    real(REAL64) :: tol
    integer :: info, info_mfi, ifst, ilst, ifst_f, ilst_f, ifst_m, ilst_m, i, j

    call mfi_force_gpu()

    tol = 10 * sqrt(epsilon(1.0_wp))
    A = 0.0_wp; B = 0.0_wp; Q = 0.0_wp; Z = 0.0_wp
    do i = 1, N
        Q(i,i) = 1.0_wp; Z(i,i) = 1.0_wp; B(i,i) = 1.0_wp
    end do
    A(1,1) = cmplx(1.0_wp,0.5_wp,wp); A(1,2) = cmplx(0.2_wp,-0.1_wp,wp); A(1,3) = cmplx(0.3_wp,0.0_wp,wp)
    A(2,2) = cmplx(2.0_wp,-1.0_wp,wp); A(2,3) = cmplx(-0.4_wp,0.2_wp,wp)
    A(3,3) = cmplx(5.0_wp,0.0_wp,wp)
    B(1,1) = cmplx(1.0_wp,0.0_wp,wp); B(2,2) = cmplx(1.5_wp,0.1_wp,wp); B(3,3) = cmplx(2.0_wp,-0.2_wp,wp)

    ! wantq/wantz = .false.
    A_f77 = A; B_f77 = B; Q_f77 = Q; Z_f77 = Z; ifst_f = 1; ilst_f = N
    call ztgexc(.false., .false., N, A_f77, N, B_f77, N, Q_f77, 1, Z_f77, 1, ifst_f, ilst_f, info)
    call assert(info == 0, "f77 ztgexc failed")
    A_mfi = A; B_mfi = B; ifst_m = 1; ilst_m = N
    call mfi_tgexc(A_mfi, B_mfi, ifst_m, ilst_m, info=info_mfi)
    call assert(info_mfi == info .and. ifst_m == ifst_f .and. ilst_m == ilst_f, &
        "different info/indices for mfi_tgexc")
    call assert(all(abs(A_mfi - A_f77) <= tol * max(1.0_wp, maxval(abs(A_f77)))), "different A for mfi_tgexc")
    call assert(all(abs(B_mfi - B_f77) <= tol * max(1.0_wp, maxval(abs(B_f77)))), "different B for mfi_tgexc")

    ! wantq/wantz = .true.
    A_f77 = A; B_f77 = B; Q_f77 = Q; Z_f77 = Z; ifst_f = 1; ilst_f = N
    call ztgexc(.true., .true., N, A_f77, N, B_f77, N, Q_f77, N, Z_f77, N, ifst_f, ilst_f, info)
    call assert(info == 0, "f77 ztgexc failed (QZ)")
    A_mfi = A; B_mfi = B; Q_mfi = Q; Z_mfi = Z; ifst_m = 1; ilst_m = N
    call mfi_tgexc(A_mfi, B_mfi, ifst_m, ilst_m, q=Q_mfi, z=Z_mfi, info=info_mfi)
    call assert(info_mfi == info .and. ifst_m == ifst_f .and. ilst_m == ilst_f, &
        "different info/indices for mfi_tgexc (QZ)")
    call assert(all(abs(A_mfi - A_f77) <= tol * max(1.0_wp, maxval(abs(A_f77)))), "different A for mfi_tgexc (QZ)")
    call assert(all(abs(B_mfi - B_f77) <= tol * max(1.0_wp, maxval(abs(B_f77)))), "different B for mfi_tgexc (QZ)")
    call assert(all(abs(Q_mfi - Q_f77) <= tol * max(1.0_wp, maxval(abs(Q_f77)))), "different Q for mfi_tgexc (QZ)")
    call assert(all(abs(Z_mfi - Z_f77) <= tol * max(1.0_wp, maxval(abs(Z_f77)))), "different Z for mfi_tgexc (QZ)")

    ! Error paths
    A_mfi = A; B_mfi = B; ifst_m = 1; ilst_m = N
    call mfi_tgexc(A_mfi(1:2,1:N), B_mfi, ifst_m, ilst_m, info=info_mfi)
    call assert(info_mfi == -1001, "non-square a not rejected by mfi_tgexc")
    A_mfi = A; B_mfi = B; ifst_m = 1; ilst_m = N
    call mfi_tgexc(A_mfi, B_mfi(1:2,1:N), ifst_m, ilst_m, info=info_mfi)
    call assert(info_mfi == -1001, "non-square b not rejected by mfi_tgexc")
    A_mfi = A; B_mfi = B; Q_mfi = Q; ifst_m = 1; ilst_m = N
    call mfi_tgexc(A_mfi, B_mfi, ifst_m, ilst_m, q=Q_mfi(1:2,1:2), info=info_mfi)
    call assert(info_mfi == -1001, "short q not rejected by mfi_tgexc")
    A_mfi = A; B_mfi = B; Z_mfi = Z; ifst_m = 1; ilst_m = N
    call mfi_tgexc(A_mfi, B_mfi, ifst_m, ilst_m, z=Z_mfi(1:2,1:2), info=info_mfi)
    call assert(info_mfi == -1001, "short z not rejected by mfi_tgexc")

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


