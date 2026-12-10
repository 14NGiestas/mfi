  program test_sygv_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: ssygv, dsygv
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
 call test_ssygv_gpu 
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
        "testing [31ms[0m mfi_sygv ([32mGPU[0m) against [31mssygv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dsygv_gpu 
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
        "testing [32md[0m mfi_sygv ([32mGPU[0m) against [32mdsygv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_ssygv_gpu
    use f77_lapack, only: ssygv, f77_sygv
    use mfi_blas
    use mfi_lapack, only: mfi_sygv, mfi_ssygv


    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    real(REAL32) :: A(N,N), A_in(N,N), A_rf(N,N)
    real(REAL32) :: B(N,N), B_in(N,N), B_rf(N,N)
    real(REAL32) :: W(N), W_rf(N), W_mfi(N)
    integer :: info, info_rf, info_mfi
    integer, parameter :: itype = 1
    real(REAL32), allocatable :: work(:)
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
    allocate(work(1))   ! For complex workspace needed by hegv
    lwork = -1  ! Workspace query
    call ssygv(itype, 'N', 'U', N, A_in, N, B_in, N, W, work, lwork, info)

    if (info == 0) then
        lwork = int(real(work(1), wp))  ! Get workspace size
        deallocate(work)
        allocate(work(max(1, lwork)))

        ! Actually call the routine
        A_in = A
        B_in = B
        call ssygv(itype, 'N', 'U', N, A_in, N, B_in, N, W, work, lwork, info)
        A_rf = A_in
        B_rf = B_in
        W_rf = W
        info_rf = info
        deallocate(work)
    else
        ! If workspace query failed, skip this test
        deallocate(work)
        return
    end if

    ! Test mfi interface (short form)
    A_in = A
    B_in = B
    W_mfi = 0.0_wp
    call mfi_ssygv(A_in, B_in, W_mfi, info=info_mfi)
    call assert(info_mfi == info_rf, "different info results for mfi_ssygv")
    call assert(maxval(abs(W_mfi - W_rf)) < sqrt(epsilon(1.0_REAL32)), 'mfi_ssygv:W' // ": mismatch")

    ! Test mfi interface (full form)
    A_in = A
    B_in = B
    W_mfi = 0.0_wp
    call mfi_sygv(A_in, B_in, W_mfi, info=info_mfi)
    call assert(info_mfi == info_rf, "different info results for mfi_sygv")
    call assert(maxval(abs(W_mfi - W_rf)) < sqrt(epsilon(1.0_REAL32)), 'mfi_sygv:W' // ": mismatch")

    call mfi_force_cpu()
end subroutine
subroutine test_dsygv_gpu
    use f77_lapack, only: dsygv, f77_sygv
    use mfi_blas
    use mfi_lapack, only: mfi_sygv, mfi_dsygv


    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    real(REAL64) :: A(N,N), A_in(N,N), A_rf(N,N)
    real(REAL64) :: B(N,N), B_in(N,N), B_rf(N,N)
    real(REAL64) :: W(N), W_rf(N), W_mfi(N)
    integer :: info, info_rf, info_mfi
    integer, parameter :: itype = 1
    real(REAL64), allocatable :: work(:)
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
    allocate(work(1))   ! For complex workspace needed by hegv
    lwork = -1  ! Workspace query
    call dsygv(itype, 'N', 'U', N, A_in, N, B_in, N, W, work, lwork, info)

    if (info == 0) then
        lwork = int(real(work(1), wp))  ! Get workspace size
        deallocate(work)
        allocate(work(max(1, lwork)))

        ! Actually call the routine
        A_in = A
        B_in = B
        call dsygv(itype, 'N', 'U', N, A_in, N, B_in, N, W, work, lwork, info)
        A_rf = A_in
        B_rf = B_in
        W_rf = W
        info_rf = info
        deallocate(work)
    else
        ! If workspace query failed, skip this test
        deallocate(work)
        return
    end if

    ! Test mfi interface (short form)
    A_in = A
    B_in = B
    W_mfi = 0.0_wp
    call mfi_dsygv(A_in, B_in, W_mfi, info=info_mfi)
    call assert(info_mfi == info_rf, "different info results for mfi_dsygv")
    call assert(maxval(abs(W_mfi - W_rf)) < sqrt(epsilon(1.0_REAL64)), 'mfi_dsygv:W' // ": mismatch")

    ! Test mfi interface (full form)
    A_in = A
    B_in = B
    W_mfi = 0.0_wp
    call mfi_sygv(A_in, B_in, W_mfi, info=info_mfi)
    call assert(info_mfi == info_rf, "different info results for mfi_sygv")
    call assert(maxval(abs(W_mfi - W_rf)) < sqrt(epsilon(1.0_REAL64)), 'mfi_sygv:W' // ": mismatch")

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


