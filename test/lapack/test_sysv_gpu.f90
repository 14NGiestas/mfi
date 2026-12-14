  program test_sysv_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: ssysv, dsysv, csysv, zsysv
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
 call test_ssysv_gpu 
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
        "testing [31ms[0m mfi_sysv ([32mGPU[0m) against [31mssysv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dsysv_gpu 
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
        "testing [32md[0m mfi_sysv ([32mGPU[0m) against [32mdsysv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_csysv_gpu 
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
        "testing [34mc[0m mfi_sysv ([32mGPU[0m) against [34mcsysv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zsysv_gpu 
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
        "testing [33mz[0m mfi_sysv ([32mGPU[0m) against [33mzsysv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_ssysv_gpu
    use f77_lapack, only: ssysv, f77_sysv
    use mfi_blas
    use mfi_lapack, only: mfi_sysv, mfi_ssysv

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3, NRHS = 2
    real(REAL32) :: A(N,N), A_in(N,N), B(N,NRHS), B_in(N,NRHS), B_rf(N,NRHS)
    real(REAL32), allocatable :: work(:)
    integer :: ipiv(N), ipiv_in(N), info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    ! Symmetric indefinite matrix and two right-hand sides
    A = reshape([2.0_wp, 1.0_wp, 0.0_wp, &
                 1.0_wp, 0.0_wp, 1.0_wp, &
                 0.0_wp, 1.0_wp, 2.0_wp], [N,N])
    B = reshape([1.0_wp, 2.0_wp, 3.0_wp, &
                -1.0_wp, 0.5_wp, 2.0_wp], [N,NRHS])

    ! Test f77 interface - workspace query and actual call
    A_in = A
    B_in = B
    allocate(work(1))
    lwork = -1
    call ssysv('U', N, NRHS, A_in, N, ipiv, B_in, N, work, lwork, info)
    call assert(info == 0, "workspace query failed for ssysv")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    B_in = B
    call ssysv('U', N, NRHS, A_in, N, ipiv, B_in, N, work, lwork, info)
    B_rf = B_in
    ipiv_in = ipiv
    info_rf = info
    deallocate(work)
    call assert(info_rf == 0, "f77 ssysv failed")

    ! Test mfi interface (short form)
    A_in = A
    B_in = B
    ipiv = 0
    call mfi_ssysv(A_in, B_in, ipiv=ipiv, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))) .and. all(ipiv == ipiv_in), &
        "different results for mfi_ssysv")

    ! Test mfi interface (full form)
    A_in = A
    B_in = B
    ipiv = 0
    call mfi_sysv(A_in, B_in, uplo='U', ipiv=ipiv, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))) .and. all(ipiv == ipiv_in), &
        "different results for mfi_sysv")

    ! Optional ipiv path (the wrapper allocates and frees it)
    A_in = A
    B_in = B
    call mfi_ssysv(A_in, B_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_ssysv without ipiv")

    call mfi_force_cpu()
end subroutine
subroutine test_dsysv_gpu
    use f77_lapack, only: dsysv, f77_sysv
    use mfi_blas
    use mfi_lapack, only: mfi_sysv, mfi_dsysv

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3, NRHS = 2
    real(REAL64) :: A(N,N), A_in(N,N), B(N,NRHS), B_in(N,NRHS), B_rf(N,NRHS)
    real(REAL64), allocatable :: work(:)
    integer :: ipiv(N), ipiv_in(N), info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    ! Symmetric indefinite matrix and two right-hand sides
    A = reshape([2.0_wp, 1.0_wp, 0.0_wp, &
                 1.0_wp, 0.0_wp, 1.0_wp, &
                 0.0_wp, 1.0_wp, 2.0_wp], [N,N])
    B = reshape([1.0_wp, 2.0_wp, 3.0_wp, &
                -1.0_wp, 0.5_wp, 2.0_wp], [N,NRHS])

    ! Test f77 interface - workspace query and actual call
    A_in = A
    B_in = B
    allocate(work(1))
    lwork = -1
    call dsysv('U', N, NRHS, A_in, N, ipiv, B_in, N, work, lwork, info)
    call assert(info == 0, "workspace query failed for dsysv")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    B_in = B
    call dsysv('U', N, NRHS, A_in, N, ipiv, B_in, N, work, lwork, info)
    B_rf = B_in
    ipiv_in = ipiv
    info_rf = info
    deallocate(work)
    call assert(info_rf == 0, "f77 dsysv failed")

    ! Test mfi interface (short form)
    A_in = A
    B_in = B
    ipiv = 0
    call mfi_dsysv(A_in, B_in, ipiv=ipiv, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))) .and. all(ipiv == ipiv_in), &
        "different results for mfi_dsysv")

    ! Test mfi interface (full form)
    A_in = A
    B_in = B
    ipiv = 0
    call mfi_sysv(A_in, B_in, uplo='U', ipiv=ipiv, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))) .and. all(ipiv == ipiv_in), &
        "different results for mfi_sysv")

    ! Optional ipiv path (the wrapper allocates and frees it)
    A_in = A
    B_in = B
    call mfi_dsysv(A_in, B_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_dsysv without ipiv")

    call mfi_force_cpu()
end subroutine
subroutine test_csysv_gpu
    use f77_lapack, only: csysv, f77_sysv
    use mfi_blas
    use mfi_lapack, only: mfi_sysv, mfi_csysv

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3, NRHS = 2
    complex(REAL32) :: A(N,N), A_in(N,N), B(N,NRHS), B_in(N,NRHS), B_rf(N,NRHS)
    complex(REAL32), allocatable :: work(:)
    integer :: ipiv(N), ipiv_in(N), info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    ! Symmetric indefinite matrix and two right-hand sides
    A = reshape([2.0_wp, 1.0_wp, 0.0_wp, &
                 1.0_wp, 0.0_wp, 1.0_wp, &
                 0.0_wp, 1.0_wp, 2.0_wp], [N,N])
    B = reshape([1.0_wp, 2.0_wp, 3.0_wp, &
                -1.0_wp, 0.5_wp, 2.0_wp], [N,NRHS])

    ! Test f77 interface - workspace query and actual call
    A_in = A
    B_in = B
    allocate(work(1))
    lwork = -1
    call csysv('U', N, NRHS, A_in, N, ipiv, B_in, N, work, lwork, info)
    call assert(info == 0, "workspace query failed for csysv")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    B_in = B
    call csysv('U', N, NRHS, A_in, N, ipiv, B_in, N, work, lwork, info)
    B_rf = B_in
    ipiv_in = ipiv
    info_rf = info
    deallocate(work)
    call assert(info_rf == 0, "f77 csysv failed")

    ! Test mfi interface (short form)
    A_in = A
    B_in = B
    ipiv = 0
    call mfi_csysv(A_in, B_in, ipiv=ipiv, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))) .and. all(ipiv == ipiv_in), &
        "different results for mfi_csysv")

    ! Test mfi interface (full form)
    A_in = A
    B_in = B
    ipiv = 0
    call mfi_sysv(A_in, B_in, uplo='U', ipiv=ipiv, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))) .and. all(ipiv == ipiv_in), &
        "different results for mfi_sysv")

    ! Optional ipiv path (the wrapper allocates and frees it)
    A_in = A
    B_in = B
    call mfi_csysv(A_in, B_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_csysv without ipiv")

    call mfi_force_cpu()
end subroutine
subroutine test_zsysv_gpu
    use f77_lapack, only: zsysv, f77_sysv
    use mfi_blas
    use mfi_lapack, only: mfi_sysv, mfi_zsysv

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3, NRHS = 2
    complex(REAL64) :: A(N,N), A_in(N,N), B(N,NRHS), B_in(N,NRHS), B_rf(N,NRHS)
    complex(REAL64), allocatable :: work(:)
    integer :: ipiv(N), ipiv_in(N), info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    ! Symmetric indefinite matrix and two right-hand sides
    A = reshape([2.0_wp, 1.0_wp, 0.0_wp, &
                 1.0_wp, 0.0_wp, 1.0_wp, &
                 0.0_wp, 1.0_wp, 2.0_wp], [N,N])
    B = reshape([1.0_wp, 2.0_wp, 3.0_wp, &
                -1.0_wp, 0.5_wp, 2.0_wp], [N,NRHS])

    ! Test f77 interface - workspace query and actual call
    A_in = A
    B_in = B
    allocate(work(1))
    lwork = -1
    call zsysv('U', N, NRHS, A_in, N, ipiv, B_in, N, work, lwork, info)
    call assert(info == 0, "workspace query failed for zsysv")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    B_in = B
    call zsysv('U', N, NRHS, A_in, N, ipiv, B_in, N, work, lwork, info)
    B_rf = B_in
    ipiv_in = ipiv
    info_rf = info
    deallocate(work)
    call assert(info_rf == 0, "f77 zsysv failed")

    ! Test mfi interface (short form)
    A_in = A
    B_in = B
    ipiv = 0
    call mfi_zsysv(A_in, B_in, ipiv=ipiv, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))) .and. all(ipiv == ipiv_in), &
        "different results for mfi_zsysv")

    ! Test mfi interface (full form)
    A_in = A
    B_in = B
    ipiv = 0
    call mfi_sysv(A_in, B_in, uplo='U', ipiv=ipiv, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))) .and. all(ipiv == ipiv_in), &
        "different results for mfi_sysv")

    ! Optional ipiv path (the wrapper allocates and frees it)
    A_in = A
    B_in = B
    call mfi_zsysv(A_in, B_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_zsysv without ipiv")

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


