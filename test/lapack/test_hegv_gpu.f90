  program test_hegv_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: chegv, zhegv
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
 call test_chegv_gpu 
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
        "testing [34mc[0m mfi_hegv ([32mGPU[0m) against [34mchegv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zhegv_gpu 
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
        "testing [33mz[0m mfi_hegv ([32mGPU[0m) against [33mzhegv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_chegv_gpu
    use f77_lapack, only: chegv, f77_hegv
    use mfi_blas
    use mfi_lapack, only: mfi_hegv, mfi_chegv


    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    complex(REAL32) :: A(N,N), A_in(N,N), A_rf(N,N)
    complex(REAL32) :: B(N,N), B_in(N,N), B_rf(N,N)
    real(REAL32) :: W(N), W_rf(N), W_mfi(N)
    integer :: info, info_rf, info_mfi
    integer, parameter :: itype = 1
    complex(REAL32), allocatable :: work(:)
    real(REAL32), allocatable :: rwork(:)
    integer :: lwork

    call mfi_force_gpu()

    ! Create test matrices for generalized eigenvalue problem
    A = reshape([3.0_wp, 1.0_wp, 1.0_wp, &
                 1.0_wp, 3.0_wp, 1.0_wp, &
                 1.0_wp, 1.0_wp, 3.0_wp], [N,N])
    B = reshape([2.0_wp, 0.0_wp, 0.0_wp, &
                 0.0_wp, 2.0_wp, 0.0_wp, &
                 0.0_wp, 0.0_wp, 2.0_wp], [N,N])

    ! Test f77 interface - workspace query
    A_in = A
    B_in = B
    allocate(rwork(max(1, 3*N-2)))  ! complex hegv requires RWORK >= max(1, 3*N-2)
    allocate(work(1))   ! For complex workspace needed by hegv
    lwork = -1  ! Workspace query
    call chegv(itype, 'N', 'U', N, A_in, N, B_in, N, W, work, lwork, rwork, info)

    if (info == 0) then
        lwork = int(real(work(1), wp))  ! Get workspace size
        deallocate(work)
        allocate(work(max(1, lwork)))

        ! Actually call the routine
        A_in = A
        B_in = B
        call chegv(itype, 'N', 'U', N, A_in, N, B_in, N, W, work, lwork, rwork, info)
        A_rf = A_in
        B_rf = B_in
        W_rf = W
        info_rf = info
        deallocate(work)
    else
        ! If workspace query failed, skip this test
        deallocate(work)
        deallocate(rwork)
        return
    end if
    deallocate(rwork)

    ! Test mfi interface (short form)
    A_in = A
    B_in = B
    W_mfi = 0.0_wp
    call mfi_chegv(A_in, B_in, W_mfi, info=info_mfi)
    call assert(info_mfi == info_rf, "different info results for mfi_chegv")
    call assert(maxval(abs(W_mfi - W_rf)) < 2.0 * sqrt(epsilon(1.0_REAL32)), 'mfi_chegv:W' // ": mismatch")

    ! Test mfi interface (full form)
    A_in = A
    B_in = B
    W_mfi = 0.0_wp
    call mfi_hegv(A_in, B_in, W_mfi, info=info_mfi)
    call assert(info_mfi == info_rf, "different info results for mfi_hegv")
    call assert(maxval(abs(W_mfi - W_rf)) < 2.0 * sqrt(epsilon(1.0_REAL32)), 'mfi_hegv:W' // ": mismatch")

    call mfi_force_cpu()
end subroutine
subroutine test_zhegv_gpu
    use f77_lapack, only: zhegv, f77_hegv
    use mfi_blas
    use mfi_lapack, only: mfi_hegv, mfi_zhegv


    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    complex(REAL64) :: A(N,N), A_in(N,N), A_rf(N,N)
    complex(REAL64) :: B(N,N), B_in(N,N), B_rf(N,N)
    real(REAL64) :: W(N), W_rf(N), W_mfi(N)
    integer :: info, info_rf, info_mfi
    integer, parameter :: itype = 1
    complex(REAL64), allocatable :: work(:)
    real(REAL64), allocatable :: rwork(:)
    integer :: lwork

    call mfi_force_gpu()

    ! Create test matrices for generalized eigenvalue problem
    A = reshape([3.0_wp, 1.0_wp, 1.0_wp, &
                 1.0_wp, 3.0_wp, 1.0_wp, &
                 1.0_wp, 1.0_wp, 3.0_wp], [N,N])
    B = reshape([2.0_wp, 0.0_wp, 0.0_wp, &
                 0.0_wp, 2.0_wp, 0.0_wp, &
                 0.0_wp, 0.0_wp, 2.0_wp], [N,N])

    ! Test f77 interface - workspace query
    A_in = A
    B_in = B
    allocate(rwork(max(1, 3*N-2)))  ! complex hegv requires RWORK >= max(1, 3*N-2)
    allocate(work(1))   ! For complex workspace needed by hegv
    lwork = -1  ! Workspace query
    call zhegv(itype, 'N', 'U', N, A_in, N, B_in, N, W, work, lwork, rwork, info)

    if (info == 0) then
        lwork = int(real(work(1), wp))  ! Get workspace size
        deallocate(work)
        allocate(work(max(1, lwork)))

        ! Actually call the routine
        A_in = A
        B_in = B
        call zhegv(itype, 'N', 'U', N, A_in, N, B_in, N, W, work, lwork, rwork, info)
        A_rf = A_in
        B_rf = B_in
        W_rf = W
        info_rf = info
        deallocate(work)
    else
        ! If workspace query failed, skip this test
        deallocate(work)
        deallocate(rwork)
        return
    end if
    deallocate(rwork)

    ! Test mfi interface (short form)
    A_in = A
    B_in = B
    W_mfi = 0.0_wp
    call mfi_zhegv(A_in, B_in, W_mfi, info=info_mfi)
    call assert(info_mfi == info_rf, "different info results for mfi_zhegv")
    call assert(maxval(abs(W_mfi - W_rf)) < 2.0 * sqrt(epsilon(1.0_REAL64)), 'mfi_zhegv:W' // ": mismatch")

    ! Test mfi interface (full form)
    A_in = A
    B_in = B
    W_mfi = 0.0_wp
    call mfi_hegv(A_in, B_in, W_mfi, info=info_mfi)
    call assert(info_mfi == info_rf, "different info results for mfi_hegv")
    call assert(maxval(abs(W_mfi - W_rf)) < 2.0 * sqrt(epsilon(1.0_REAL64)), 'mfi_hegv:W' // ": mismatch")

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


