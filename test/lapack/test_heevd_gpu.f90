  program test_heevd_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: cheevd, zheevd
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
 call test_cheevd_gpu 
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
        "testing [34mc[0m mfi_heevd ([32mGPU[0m) against [34mcheevd[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zheevd_gpu 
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
        "testing [33mz[0m mfi_heevd ([32mGPU[0m) against [33mzheevd[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_cheevd_gpu
    use f77_lapack, only: cheevd, f77_heevd
    use mfi_blas
    use mfi_lapack, only: mfi_heevd, mfi_cheevd


    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    complex(REAL32) :: A(N,N), A_in(N,N), A_rf(N,N)
    real(REAL32) :: W(N), W_rf(N), W_mfi(N)
    integer :: info, info_rf, info_mfi
    complex(REAL32), allocatable :: work(:)
    real(REAL32), allocatable :: rwork(:)
    integer, allocatable :: iwork(:)
    integer :: lwork, lrwork, liwork
    call mfi_force_gpu()

    ! Create a symmetric/Hermitian matrix for testing
    A = reshape([3.0_wp, 1.0_wp, 1.0_wp, &
                 1.0_wp, 3.0_wp, 1.0_wp, &
                 1.0_wp, 1.0_wp, 3.0_wp], [N,N])

    ! Test f77 interface - workspace query
    A_in = A
    allocate(work(1))
    allocate(rwork(1))
    allocate(iwork(1))
    lwork = -1
    lrwork = -1
    liwork = -1
    call cheevd('N', 'U', N, A_in, N, W, work, lwork, rwork, lrwork, iwork, liwork, info)

    if (info == 0) then
        lwork = int(real(work(1), wp))  ! Get workspace size
        lrwork = int(rwork(1))
        liwork = iwork(1)
        deallocate(work, iwork)
        deallocate(rwork)
        allocate(work(max(1, lwork)))
        allocate(rwork(max(1, lrwork)))
        allocate(iwork(max(1, liwork)))

        ! Actually call the routine
        A_in = A
        call cheevd('N', 'U', N, A_in, N, W, work, lwork, rwork, lrwork, iwork, liwork, info)
        A_rf = A_in
        W_rf = W
        info_rf = info
        deallocate(work, iwork)
        deallocate(rwork)
    else
        deallocate(work, iwork)
        deallocate(rwork)
        call mfi_force_cpu()
        call assert(.false., "workspace query failed for cheevd")
        return
    end if

    ! Test mfi interface (short form)
    A_in = A
    W_mfi = 0.0_wp
    call mfi_cheevd(A_in, W_mfi, info=info_mfi)
    call assert(info_mfi == info_rf, "different info results for mfi_cheevd")
    call assert(maxval(abs(W_mfi - W_rf)) < 2.0 * sqrt(epsilon(1.0_REAL32)), 'mfi_cheevd:W' // ": mismatch")

    ! Test mfi interface (full form)
    A_in = A
    W_mfi = 0.0_wp
    call mfi_heevd(A_in, W_mfi, info=info_mfi)
    call assert(info_mfi == info_rf, "different info results for mfi_heevd")
    call assert(maxval(abs(W_mfi - W_rf)) < 2.0 * sqrt(epsilon(1.0_REAL32)), 'mfi_heevd:W' // ": mismatch")

    ! Eigenvectors: A is overwritten with orthonormal eigenvectors
    block
        complex(REAL32) :: A_v(N,N)
        real(REAL32) :: W_v(N), ident(N,N)
        integer :: info_v, k
        A_v = A
        W_v = 0.0_wp
        call mfi_cheevd(A_v, W_v, jobz='V', info=info_v)
        call assert(info_v == 0, "jobz='V' failed for mfi_cheevd")
    call assert(maxval(abs(W_v - W_rf)) < 2.0 * sqrt(epsilon(1.0_REAL32)), 'mfi_cheevd:W (jobz=V)' // ": mismatch")
        ident = 0.0_wp
        do k = 1, N
            ident(k,k) = 1.0_wp
        end do
        call assert(all(abs(matmul(conjg(transpose(A_v)), A_v) - ident) < sqrt(epsilon(1.0_wp))), &
                    "eigenvectors are not orthonormal for mfi_cheevd")
    end block

    ! Lower triangle gives the same eigenvalues
    block
        real(REAL32) :: W_l(N)
        integer :: info_l
        A_in = A
        W_l = 0.0_wp
        call mfi_cheevd(A_in, W_l, uplo='L', info=info_l)
        call assert(info_l == 0, "uplo='L' failed for mfi_cheevd")
    call assert(maxval(abs(W_l - W_rf)) < 2.0 * sqrt(epsilon(1.0_REAL32)), 'mfi_cheevd:W (uplo=L)' // ": mismatch")
    end block

    ! Short W must be rejected
    block
        real(REAL32) :: W_short(1)
        integer :: info_s
        A_in = A
        W_short = 0.0_wp
        call mfi_cheevd(A_in, W_short, info=info_s)
        call assert(info_s == -1001, "short w not rejected by mfi_cheevd")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zheevd_gpu
    use f77_lapack, only: zheevd, f77_heevd
    use mfi_blas
    use mfi_lapack, only: mfi_heevd, mfi_zheevd


    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    complex(REAL64) :: A(N,N), A_in(N,N), A_rf(N,N)
    real(REAL64) :: W(N), W_rf(N), W_mfi(N)
    integer :: info, info_rf, info_mfi
    complex(REAL64), allocatable :: work(:)
    real(REAL64), allocatable :: rwork(:)
    integer, allocatable :: iwork(:)
    integer :: lwork, lrwork, liwork
    call mfi_force_gpu()

    ! Create a symmetric/Hermitian matrix for testing
    A = reshape([3.0_wp, 1.0_wp, 1.0_wp, &
                 1.0_wp, 3.0_wp, 1.0_wp, &
                 1.0_wp, 1.0_wp, 3.0_wp], [N,N])

    ! Test f77 interface - workspace query
    A_in = A
    allocate(work(1))
    allocate(rwork(1))
    allocate(iwork(1))
    lwork = -1
    lrwork = -1
    liwork = -1
    call zheevd('N', 'U', N, A_in, N, W, work, lwork, rwork, lrwork, iwork, liwork, info)

    if (info == 0) then
        lwork = int(real(work(1), wp))  ! Get workspace size
        lrwork = int(rwork(1))
        liwork = iwork(1)
        deallocate(work, iwork)
        deallocate(rwork)
        allocate(work(max(1, lwork)))
        allocate(rwork(max(1, lrwork)))
        allocate(iwork(max(1, liwork)))

        ! Actually call the routine
        A_in = A
        call zheevd('N', 'U', N, A_in, N, W, work, lwork, rwork, lrwork, iwork, liwork, info)
        A_rf = A_in
        W_rf = W
        info_rf = info
        deallocate(work, iwork)
        deallocate(rwork)
    else
        deallocate(work, iwork)
        deallocate(rwork)
        call mfi_force_cpu()
        call assert(.false., "workspace query failed for zheevd")
        return
    end if

    ! Test mfi interface (short form)
    A_in = A
    W_mfi = 0.0_wp
    call mfi_zheevd(A_in, W_mfi, info=info_mfi)
    call assert(info_mfi == info_rf, "different info results for mfi_zheevd")
    call assert(maxval(abs(W_mfi - W_rf)) < 2.0 * sqrt(epsilon(1.0_REAL64)), 'mfi_zheevd:W' // ": mismatch")

    ! Test mfi interface (full form)
    A_in = A
    W_mfi = 0.0_wp
    call mfi_heevd(A_in, W_mfi, info=info_mfi)
    call assert(info_mfi == info_rf, "different info results for mfi_heevd")
    call assert(maxval(abs(W_mfi - W_rf)) < 2.0 * sqrt(epsilon(1.0_REAL64)), 'mfi_heevd:W' // ": mismatch")

    ! Eigenvectors: A is overwritten with orthonormal eigenvectors
    block
        complex(REAL64) :: A_v(N,N)
        real(REAL64) :: W_v(N), ident(N,N)
        integer :: info_v, k
        A_v = A
        W_v = 0.0_wp
        call mfi_zheevd(A_v, W_v, jobz='V', info=info_v)
        call assert(info_v == 0, "jobz='V' failed for mfi_zheevd")
    call assert(maxval(abs(W_v - W_rf)) < 2.0 * sqrt(epsilon(1.0_REAL64)), 'mfi_zheevd:W (jobz=V)' // ": mismatch")
        ident = 0.0_wp
        do k = 1, N
            ident(k,k) = 1.0_wp
        end do
        call assert(all(abs(matmul(conjg(transpose(A_v)), A_v) - ident) < sqrt(epsilon(1.0_wp))), &
                    "eigenvectors are not orthonormal for mfi_zheevd")
    end block

    ! Lower triangle gives the same eigenvalues
    block
        real(REAL64) :: W_l(N)
        integer :: info_l
        A_in = A
        W_l = 0.0_wp
        call mfi_zheevd(A_in, W_l, uplo='L', info=info_l)
        call assert(info_l == 0, "uplo='L' failed for mfi_zheevd")
    call assert(maxval(abs(W_l - W_rf)) < 2.0 * sqrt(epsilon(1.0_REAL64)), 'mfi_zheevd:W (uplo=L)' // ": mismatch")
    end block

    ! Short W must be rejected
    block
        real(REAL64) :: W_short(1)
        integer :: info_s
        A_in = A
        W_short = 0.0_wp
        call mfi_zheevd(A_in, W_short, info=info_s)
        call assert(info_s == -1001, "short w not rejected by mfi_zheevd")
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


