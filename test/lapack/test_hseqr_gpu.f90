  program test_hseqr_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: shseqr, dhseqr, chseqr, zhseqr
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
 call test_shseqr_gpu 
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
        "testing [31ms[0m mfi_hseqr ([32mGPU[0m) against [31mshseqr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dhseqr_gpu 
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
        "testing [32md[0m mfi_hseqr ([32mGPU[0m) against [32mdhseqr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_chseqr_gpu 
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
        "testing [34mc[0m mfi_hseqr ([32mGPU[0m) against [34mchseqr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zhseqr_gpu 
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
        "testing [33mz[0m mfi_hseqr ([32mGPU[0m) against [33mzhseqr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_shseqr_gpu
    use f77_lapack, only: shseqr
    use mfi_blas
    use mfi_lapack, only: mfi_hseqr, mfi_shseqr

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    real(REAL32) :: H(N,N), H_rf(N,N), H_mfi(N,N), Z_rf(N,N), Z_mfi(N,N), ZD(1,1)
    real(REAL32) :: WR_rf(N), WR_mfi(N), WI_rf(N), WI_mfi(N)
    real(REAL32), allocatable :: work(:)
    integer :: info_rf, info_mfi, lwork, i, j

    call mfi_force_gpu()

    ! Upper Hessenberg matrix
    H = 0.0_wp
    do j = 1, N
        do i = 1, min(N, j+1)
            H(i,j) = real(i+j, wp)
        end do
    end do
    H(3,3) = 0.0_wp
    H(4,4) = 0.0_wp
    H(3,4) = -1.0_wp
    H(4,3) = 1.0_wp
    H(4,1:2) = 0.0_wp

    ! Eigenvalues only
    H_rf = H
    allocate(work(1))
    lwork = -1
    call shseqr('E', 'N', N, 1, N, H_rf, N, WR_rf, WI_rf, ZD, 1, work, lwork, info_rf)
    call assert(info_rf == 0, "workspace query failed for shseqr")
    lwork = max(1, int(real(work(1), wp)))
    deallocate(work)
    allocate(work(lwork))
    H_rf = H
    call shseqr('E', 'N', N, 1, N, H_rf, N, WR_rf, WI_rf, ZD, 1, work, lwork, info_rf)
    call assert(info_rf == 0, "f77 shseqr failed")
    H_mfi = H
    call mfi_shseqr(H_mfi, WR_mfi, WI_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(WR_mfi - WR_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(WR_rf)))) .and. &
                all(abs(WI_mfi - WI_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(WI_rf)))), &
                "eigenvalues differ for mfi_shseqr")

    ! Schur form with accumulated Schur vectors
    H_rf = H
    call shseqr('S', 'I', N, 1, N, H_rf, N, WR_rf, WI_rf, Z_rf, N, work, lwork, info_rf)
    call assert(info_rf == 0, "f77 shseqr failed (Schur)")
    H_mfi = H
    call mfi_shseqr(H_mfi, WR_mfi, WI_mfi, Z_mfi, job='S', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(H_mfi - H_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(H_rf)))) .and. &
                all(abs(Z_mfi - Z_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(Z_rf)))), &
                "Schur form differs for mfi_shseqr")

    ! A partial range is forwarded
    H_rf = H
    call shseqr('E', 'N', N, 2, 3, H_rf, N, WR_rf, WI_rf, ZD, 1, work, lwork, info_rf)
    H_mfi = H
    call mfi_shseqr(H_mfi, WR_mfi, WI_mfi, ilo=2, ihi=3, info=info_mfi)
    call assert(info_mfi == info_rf, "partial range failed for mfi_shseqr")

    ! n=0 succeeds
    block
        real(REAL32) :: H0(0,0), Z0(0,0)
        real(REAL32) :: WR0(0), WI0(0)
        call mfi_shseqr(H0, WR0, WI0, Z0, info=info_mfi)
        call assert(info_mfi == 0, "n=0 should succeed for mfi_shseqr")
    end block

    ! Short z is rejected
    block
        real(REAL32) :: Z_bad(1,1), H_mfi_bad(N,N)
        real(REAL32) :: WR_bad(N), WI_bad(N)
        H_mfi_bad = H
        call mfi_shseqr(H_mfi_bad, WR_bad, WI_bad, Z_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short z not rejected by mfi_shseqr")
    end block

    ! Invalid range is rejected
    call mfi_shseqr(H_mfi, WR_mfi, WI_mfi, ilo=3, ihi=1, info=info_mfi)
    call assert(info_mfi == -1001, "invalid range not rejected by mfi_shseqr")

    deallocate(work)

    call mfi_force_cpu()
end subroutine
subroutine test_dhseqr_gpu
    use f77_lapack, only: dhseqr
    use mfi_blas
    use mfi_lapack, only: mfi_hseqr, mfi_dhseqr

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    real(REAL64) :: H(N,N), H_rf(N,N), H_mfi(N,N), Z_rf(N,N), Z_mfi(N,N), ZD(1,1)
    real(REAL64) :: WR_rf(N), WR_mfi(N), WI_rf(N), WI_mfi(N)
    real(REAL64), allocatable :: work(:)
    integer :: info_rf, info_mfi, lwork, i, j

    call mfi_force_gpu()

    ! Upper Hessenberg matrix
    H = 0.0_wp
    do j = 1, N
        do i = 1, min(N, j+1)
            H(i,j) = real(i+j, wp)
        end do
    end do
    H(3,3) = 0.0_wp
    H(4,4) = 0.0_wp
    H(3,4) = -1.0_wp
    H(4,3) = 1.0_wp
    H(4,1:2) = 0.0_wp

    ! Eigenvalues only
    H_rf = H
    allocate(work(1))
    lwork = -1
    call dhseqr('E', 'N', N, 1, N, H_rf, N, WR_rf, WI_rf, ZD, 1, work, lwork, info_rf)
    call assert(info_rf == 0, "workspace query failed for dhseqr")
    lwork = max(1, int(real(work(1), wp)))
    deallocate(work)
    allocate(work(lwork))
    H_rf = H
    call dhseqr('E', 'N', N, 1, N, H_rf, N, WR_rf, WI_rf, ZD, 1, work, lwork, info_rf)
    call assert(info_rf == 0, "f77 dhseqr failed")
    H_mfi = H
    call mfi_dhseqr(H_mfi, WR_mfi, WI_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(WR_mfi - WR_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(WR_rf)))) .and. &
                all(abs(WI_mfi - WI_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(WI_rf)))), &
                "eigenvalues differ for mfi_dhseqr")

    ! Schur form with accumulated Schur vectors
    H_rf = H
    call dhseqr('S', 'I', N, 1, N, H_rf, N, WR_rf, WI_rf, Z_rf, N, work, lwork, info_rf)
    call assert(info_rf == 0, "f77 dhseqr failed (Schur)")
    H_mfi = H
    call mfi_dhseqr(H_mfi, WR_mfi, WI_mfi, Z_mfi, job='S', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(H_mfi - H_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(H_rf)))) .and. &
                all(abs(Z_mfi - Z_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(Z_rf)))), &
                "Schur form differs for mfi_dhseqr")

    ! A partial range is forwarded
    H_rf = H
    call dhseqr('E', 'N', N, 2, 3, H_rf, N, WR_rf, WI_rf, ZD, 1, work, lwork, info_rf)
    H_mfi = H
    call mfi_dhseqr(H_mfi, WR_mfi, WI_mfi, ilo=2, ihi=3, info=info_mfi)
    call assert(info_mfi == info_rf, "partial range failed for mfi_dhseqr")

    ! n=0 succeeds
    block
        real(REAL64) :: H0(0,0), Z0(0,0)
        real(REAL64) :: WR0(0), WI0(0)
        call mfi_dhseqr(H0, WR0, WI0, Z0, info=info_mfi)
        call assert(info_mfi == 0, "n=0 should succeed for mfi_dhseqr")
    end block

    ! Short z is rejected
    block
        real(REAL64) :: Z_bad(1,1), H_mfi_bad(N,N)
        real(REAL64) :: WR_bad(N), WI_bad(N)
        H_mfi_bad = H
        call mfi_dhseqr(H_mfi_bad, WR_bad, WI_bad, Z_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short z not rejected by mfi_dhseqr")
    end block

    ! Invalid range is rejected
    call mfi_dhseqr(H_mfi, WR_mfi, WI_mfi, ilo=3, ihi=1, info=info_mfi)
    call assert(info_mfi == -1001, "invalid range not rejected by mfi_dhseqr")

    deallocate(work)

    call mfi_force_cpu()
end subroutine
subroutine test_chseqr_gpu
    use f77_lapack, only: chseqr
    use mfi_blas
    use mfi_lapack, only: mfi_hseqr, mfi_chseqr

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    complex(REAL32) :: H(N,N), H_rf(N,N), H_mfi(N,N), Z_rf(N,N), Z_mfi(N,N), ZD(1,1)
    complex(REAL32) :: W_rf(N), W_mfi(N)
    complex(REAL32), allocatable :: work(:)
    integer :: info_rf, info_mfi, lwork, i, j

    call mfi_force_gpu()

    ! Upper Hessenberg matrix
    H = 0.0_wp
    do j = 1, N
        do i = 1, min(N, j+1)
            H(i,j) = cmplx(real(i+j, wp), real(i-j, wp), wp)
        end do
    end do
    H(3,3) = 0.0_wp
    H(4,4) = 0.0_wp
    H(3,4) = -1.0_wp
    H(4,3) = 1.0_wp
    H(4,1:2) = 0.0_wp

    ! Eigenvalues only
    H_rf = H
    allocate(work(1))
    lwork = -1
    call chseqr('E', 'N', N, 1, N, H_rf, N, W_rf, ZD, 1, work, lwork, info_rf)
    call assert(info_rf == 0, "workspace query failed for chseqr")
    lwork = max(1, int(real(work(1), wp)))
    deallocate(work)
    allocate(work(lwork))
    H_rf = H
    call chseqr('E', 'N', N, 1, N, H_rf, N, W_rf, ZD, 1, work, lwork, info_rf)
    call assert(info_rf == 0, "f77 chseqr failed")
    H_mfi = H
    call mfi_chseqr(H_mfi, W_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(W_rf)))), &
                "eigenvalues differ for mfi_chseqr")

    ! Schur form with accumulated Schur vectors
    H_rf = H
    call chseqr('S', 'I', N, 1, N, H_rf, N, W_rf, Z_rf, N, work, lwork, info_rf)
    call assert(info_rf == 0, "f77 chseqr failed (Schur)")
    H_mfi = H
    call mfi_chseqr(H_mfi, W_mfi, Z_mfi, job='S', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(H_mfi - H_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(H_rf)))) .and. &
                all(abs(Z_mfi - Z_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(Z_rf)))), &
                "Schur form differs for mfi_chseqr")

    ! A partial range is forwarded
    H_rf = H
    call chseqr('E', 'N', N, 2, 3, H_rf, N, W_rf, ZD, 1, work, lwork, info_rf)
    H_mfi = H
    call mfi_chseqr(H_mfi, W_mfi, ilo=2, ihi=3, info=info_mfi)
    call assert(info_mfi == info_rf, "partial range failed for mfi_chseqr")

    ! n=0 succeeds
    block
        complex(REAL32) :: H0(0,0), Z0(0,0)
        complex(REAL32) :: W0(0)
        call mfi_chseqr(H0, W0, Z0, info=info_mfi)
        call assert(info_mfi == 0, "n=0 should succeed for mfi_chseqr")
    end block

    ! Short z is rejected
    block
        complex(REAL32) :: Z_bad(1,1), H_mfi_bad(N,N)
        complex(REAL32) :: W_bad(N)
        H_mfi_bad = H
        call mfi_chseqr(H_mfi_bad, W_bad, Z_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short z not rejected by mfi_chseqr")
    end block

    ! Invalid range is rejected
    call mfi_chseqr(H_mfi, W_mfi, ilo=3, ihi=1, info=info_mfi)
    call assert(info_mfi == -1001, "invalid range not rejected by mfi_chseqr")

    deallocate(work)

    call mfi_force_cpu()
end subroutine
subroutine test_zhseqr_gpu
    use f77_lapack, only: zhseqr
    use mfi_blas
    use mfi_lapack, only: mfi_hseqr, mfi_zhseqr

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    complex(REAL64) :: H(N,N), H_rf(N,N), H_mfi(N,N), Z_rf(N,N), Z_mfi(N,N), ZD(1,1)
    complex(REAL64) :: W_rf(N), W_mfi(N)
    complex(REAL64), allocatable :: work(:)
    integer :: info_rf, info_mfi, lwork, i, j

    call mfi_force_gpu()

    ! Upper Hessenberg matrix
    H = 0.0_wp
    do j = 1, N
        do i = 1, min(N, j+1)
            H(i,j) = cmplx(real(i+j, wp), real(i-j, wp), wp)
        end do
    end do
    H(3,3) = 0.0_wp
    H(4,4) = 0.0_wp
    H(3,4) = -1.0_wp
    H(4,3) = 1.0_wp
    H(4,1:2) = 0.0_wp

    ! Eigenvalues only
    H_rf = H
    allocate(work(1))
    lwork = -1
    call zhseqr('E', 'N', N, 1, N, H_rf, N, W_rf, ZD, 1, work, lwork, info_rf)
    call assert(info_rf == 0, "workspace query failed for zhseqr")
    lwork = max(1, int(real(work(1), wp)))
    deallocate(work)
    allocate(work(lwork))
    H_rf = H
    call zhseqr('E', 'N', N, 1, N, H_rf, N, W_rf, ZD, 1, work, lwork, info_rf)
    call assert(info_rf == 0, "f77 zhseqr failed")
    H_mfi = H
    call mfi_zhseqr(H_mfi, W_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(W_rf)))), &
                "eigenvalues differ for mfi_zhseqr")

    ! Schur form with accumulated Schur vectors
    H_rf = H
    call zhseqr('S', 'I', N, 1, N, H_rf, N, W_rf, Z_rf, N, work, lwork, info_rf)
    call assert(info_rf == 0, "f77 zhseqr failed (Schur)")
    H_mfi = H
    call mfi_zhseqr(H_mfi, W_mfi, Z_mfi, job='S', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(H_mfi - H_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(H_rf)))) .and. &
                all(abs(Z_mfi - Z_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(Z_rf)))), &
                "Schur form differs for mfi_zhseqr")

    ! A partial range is forwarded
    H_rf = H
    call zhseqr('E', 'N', N, 2, 3, H_rf, N, W_rf, ZD, 1, work, lwork, info_rf)
    H_mfi = H
    call mfi_zhseqr(H_mfi, W_mfi, ilo=2, ihi=3, info=info_mfi)
    call assert(info_mfi == info_rf, "partial range failed for mfi_zhseqr")

    ! n=0 succeeds
    block
        complex(REAL64) :: H0(0,0), Z0(0,0)
        complex(REAL64) :: W0(0)
        call mfi_zhseqr(H0, W0, Z0, info=info_mfi)
        call assert(info_mfi == 0, "n=0 should succeed for mfi_zhseqr")
    end block

    ! Short z is rejected
    block
        complex(REAL64) :: Z_bad(1,1), H_mfi_bad(N,N)
        complex(REAL64) :: W_bad(N)
        H_mfi_bad = H
        call mfi_zhseqr(H_mfi_bad, W_bad, Z_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short z not rejected by mfi_zhseqr")
    end block

    ! Invalid range is rejected
    call mfi_zhseqr(H_mfi, W_mfi, ilo=3, ihi=1, info=info_mfi)
    call assert(info_mfi == -1001, "invalid range not rejected by mfi_zhseqr")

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


