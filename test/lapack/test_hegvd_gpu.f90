  program test_hegvd_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: chegvd, zhegvd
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
 call test_chegvd_gpu 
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
        "testing [34mc[0m mfi_hegvd ([32mGPU[0m) against [34mchegvd[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zhegvd_gpu 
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
        "testing [33mz[0m mfi_hegvd ([32mGPU[0m) against [33mzhegvd[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_chegvd_gpu
    use f77_lapack, only: chegvd
    use mfi_blas
    use mfi_lapack, only: mfi_hegvd, mfi_chegvd

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    complex(REAL32) :: A(N,N), B(N,N), A_rf(N,N), B_rf(N,N), A_mfi(N,N), B_mfi(N,N)
    real(REAL32) :: W_rf(N), W_mfi(N)
    complex(REAL32) :: work(64*N)
    real(REAL32) :: rwork(64*N)
    integer :: iwork(64*N)
    integer :: info_rf, info_mfi, lwork, liwork
    integer :: lrwork

    call mfi_force_gpu()

    ! A symmetric/Hermitian, B positive definite
    A = 0.0_wp
    B = 0.0_wp
    A(1,1) = 3.0_wp; A(2,2) = 4.0_wp; A(3,3) = 5.0_wp
    A(1,2) = 1.0_wp; A(2,1) = 1.0_wp
    A(2,3) = 2.0_wp; A(3,2) = 2.0_wp
    B(1,1) = 2.0_wp; B(2,2) = 3.0_wp; B(3,3) = 4.0_wp
    A(1,2) = cmplx(1.0_wp, -0.5_wp, wp); A(2,1) = cmplx(1.0_wp, 0.5_wp, wp)
    A(2,3) = cmplx(2.0_wp, 1.0_wp, wp); A(3,2) = cmplx(2.0_wp, -1.0_wp, wp)

    ! Reference
    A_rf = A
    B_rf = B
    lwork = -1
    liwork = -1
    lrwork = -1
    call chegvd(1, 'N', 'U', N, A_rf, N, B_rf, N, W_rf, work, lwork, rwork, lrwork, iwork, liwork, info_rf)
    call assert(info_rf == 0, "workspace query failed for chegvd")
    lwork = int(real(work(1), wp))
    liwork = iwork(1)
    lrwork = int(rwork(1))
    A_rf = A
    B_rf = B
    call chegvd(1, 'N', 'U', N, A_rf, N, B_rf, N, W_rf, work, lwork, rwork, lrwork, iwork, liwork, info_rf)
    call assert(info_rf == 0, "f77 chegvd failed")

    ! MFI
    A_mfi = A
    B_mfi = B
    call mfi_chegvd(A_mfi, B_mfi, W_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(W_rf)))), &
                "different results for mfi_chegvd")

    ! Generalized eigen-residual: A Z = B Z diag(W), using the vectors
    block
        complex(REAL32) :: Az(N,N), Bz(N,N)
        real(REAL32) :: Wv(N)
        integer :: info_z, info_z_rf, j
        real(wp) :: dmax
        A_rf = A
        B_rf = B
        call chegvd(1, 'V', 'U', N, A_rf, N, B_rf, N, Wv, work, size(work), rwork, size(rwork), iwork, size(iwork), info_z_rf)
        call assert(info_z_rf == 0, "f77 chegvd failed (jobz='V')")
        A_mfi = A
        B_mfi = B
        call mfi_chegvd(A_mfi, B_mfi, Wv, jobz='V', info=info_z)
        call assert(info_z == 0, "mfi_chegvd failed (jobz='V')")
        Az = matmul(A, A_mfi)
        Bz = matmul(B, A_mfi)
        dmax = 0.0_wp
        do j = 1, N
            dmax = max(dmax, maxval(abs(Az(:,j) - Wv(j)*Bz(:,j))))
        end do
        call assert(dmax < 10.0_wp*sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(A))), &
            "generalized eigen-residual too large for mfi_chegvd")
    end block

    ! Generic interface resolves too
    A_mfi = A
    B_mfi = B
    call mfi_hegvd(A_mfi, B_mfi, W_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. &
                all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(W_rf)))), &
                "generic entry differs for mfi_hegvd")

    ! Short w must be rejected
    block
        real(REAL32) :: W_bad(1)
        integer :: info0
        W_bad = 0.0_wp
        A_mfi = A
        B_mfi = B
        call mfi_chegvd(A_mfi, B_mfi, W_bad, info=info0)
        call assert(info0 == -1001, "short w not rejected by mfi_chegvd")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zhegvd_gpu
    use f77_lapack, only: zhegvd
    use mfi_blas
    use mfi_lapack, only: mfi_hegvd, mfi_zhegvd

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    complex(REAL64) :: A(N,N), B(N,N), A_rf(N,N), B_rf(N,N), A_mfi(N,N), B_mfi(N,N)
    real(REAL64) :: W_rf(N), W_mfi(N)
    complex(REAL64) :: work(64*N)
    real(REAL64) :: rwork(64*N)
    integer :: iwork(64*N)
    integer :: info_rf, info_mfi, lwork, liwork
    integer :: lrwork

    call mfi_force_gpu()

    ! A symmetric/Hermitian, B positive definite
    A = 0.0_wp
    B = 0.0_wp
    A(1,1) = 3.0_wp; A(2,2) = 4.0_wp; A(3,3) = 5.0_wp
    A(1,2) = 1.0_wp; A(2,1) = 1.0_wp
    A(2,3) = 2.0_wp; A(3,2) = 2.0_wp
    B(1,1) = 2.0_wp; B(2,2) = 3.0_wp; B(3,3) = 4.0_wp
    A(1,2) = cmplx(1.0_wp, -0.5_wp, wp); A(2,1) = cmplx(1.0_wp, 0.5_wp, wp)
    A(2,3) = cmplx(2.0_wp, 1.0_wp, wp); A(3,2) = cmplx(2.0_wp, -1.0_wp, wp)

    ! Reference
    A_rf = A
    B_rf = B
    lwork = -1
    liwork = -1
    lrwork = -1
    call zhegvd(1, 'N', 'U', N, A_rf, N, B_rf, N, W_rf, work, lwork, rwork, lrwork, iwork, liwork, info_rf)
    call assert(info_rf == 0, "workspace query failed for zhegvd")
    lwork = int(real(work(1), wp))
    liwork = iwork(1)
    lrwork = int(rwork(1))
    A_rf = A
    B_rf = B
    call zhegvd(1, 'N', 'U', N, A_rf, N, B_rf, N, W_rf, work, lwork, rwork, lrwork, iwork, liwork, info_rf)
    call assert(info_rf == 0, "f77 zhegvd failed")

    ! MFI
    A_mfi = A
    B_mfi = B
    call mfi_zhegvd(A_mfi, B_mfi, W_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(W_rf)))), &
                "different results for mfi_zhegvd")

    ! Generalized eigen-residual: A Z = B Z diag(W), using the vectors
    block
        complex(REAL64) :: Az(N,N), Bz(N,N)
        real(REAL64) :: Wv(N)
        integer :: info_z, info_z_rf, j
        real(wp) :: dmax
        A_rf = A
        B_rf = B
        call zhegvd(1, 'V', 'U', N, A_rf, N, B_rf, N, Wv, work, size(work), rwork, size(rwork), iwork, size(iwork), info_z_rf)
        call assert(info_z_rf == 0, "f77 zhegvd failed (jobz='V')")
        A_mfi = A
        B_mfi = B
        call mfi_zhegvd(A_mfi, B_mfi, Wv, jobz='V', info=info_z)
        call assert(info_z == 0, "mfi_zhegvd failed (jobz='V')")
        Az = matmul(A, A_mfi)
        Bz = matmul(B, A_mfi)
        dmax = 0.0_wp
        do j = 1, N
            dmax = max(dmax, maxval(abs(Az(:,j) - Wv(j)*Bz(:,j))))
        end do
        call assert(dmax < 10.0_wp*sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(A))), &
            "generalized eigen-residual too large for mfi_zhegvd")
    end block

    ! Generic interface resolves too
    A_mfi = A
    B_mfi = B
    call mfi_hegvd(A_mfi, B_mfi, W_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. &
                all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(W_rf)))), &
                "generic entry differs for mfi_hegvd")

    ! Short w must be rejected
    block
        real(REAL64) :: W_bad(1)
        integer :: info0
        W_bad = 0.0_wp
        A_mfi = A
        B_mfi = B
        call mfi_zhegvd(A_mfi, B_mfi, W_bad, info=info0)
        call assert(info0 == -1001, "short w not rejected by mfi_zhegvd")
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


