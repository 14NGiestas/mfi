  program test_tzrzf_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: stzrzf, dtzrzf, ctzrzf, ztzrzf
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
 call test_stzrzf_gpu 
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
        "testing [31ms[0m mfi_tzrzf ([32mGPU[0m) against [31mstzrzf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dtzrzf_gpu 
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
        "testing [32md[0m mfi_tzrzf ([32mGPU[0m) against [32mdtzrzf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ctzrzf_gpu 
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
        "testing [34mc[0m mfi_tzrzf ([32mGPU[0m) against [34mctzrzf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ztzrzf_gpu 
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
        "testing [33mz[0m mfi_tzrzf ([32mGPU[0m) against [33mztzrzf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_stzrzf_gpu
    use f77_lapack, only: stzrzf, f77_tzrzf
    use mfi_blas
    use mfi_lapack, only: mfi_tzrzf, mfi_stzrzf

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 2, N = 6
    real(REAL32) :: A(M,N), A_in(M,N), A_rf(M,N)
    real(REAL32) :: TAU(M), TAU_rf(M), TAU_mfi(M)
    real(REAL32), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    A(1,:) = [  .000000_wp,  2.000000_wp,  2.000000_wp,   .000000_wp,  2.000000_wp,  2.000000_wp]
    A(2,:) = [ 2.000000_wp, -1.000000_wp, -1.000000_wp,  1.500000_wp, -1.000000_wp, -1.000000_wp]

    ! Test f77 interface - workspace query and actual call
    A_in = A
    allocate(work(1))
    lwork = -1
    call stzrzf(M, N, A_in, M, TAU, work, lwork, info)
    call assert(info == 0, "workspace query failed for stzrzf")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    call stzrzf(M, N, A_in, M, TAU_rf, work, lwork, info_rf)
    A_rf = A_in
    call assert(info_rf == 0, "f77 stzrzf failed")
    deallocate(work)

    ! Test mfi interface (short form)
    A_in = A
    call mfi_stzrzf(A_in, TAU_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(TAU_mfi - TAU_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_stzrzf")

    ! Test mfi interface (full form)
    A_in = A
    call mfi_tzrzf(A_in, TAU_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_tzrzf")

    ! Short tau must be rejected
    block
        real(REAL32) :: TAU_short(1)
        integer :: info0
        TAU_short = 0.0_wp
        A_in = A
        call mfi_stzrzf(A_in, TAU_short, info=info0)
        call assert(info0 == -1001, "short tau not rejected by mfi_stzrzf")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dtzrzf_gpu
    use f77_lapack, only: dtzrzf, f77_tzrzf
    use mfi_blas
    use mfi_lapack, only: mfi_tzrzf, mfi_dtzrzf

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 2, N = 6
    real(REAL64) :: A(M,N), A_in(M,N), A_rf(M,N)
    real(REAL64) :: TAU(M), TAU_rf(M), TAU_mfi(M)
    real(REAL64), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    A(1,:) = [  .000000_wp,  2.000000_wp,  2.000000_wp,   .000000_wp,  2.000000_wp,  2.000000_wp]
    A(2,:) = [ 2.000000_wp, -1.000000_wp, -1.000000_wp,  1.500000_wp, -1.000000_wp, -1.000000_wp]

    ! Test f77 interface - workspace query and actual call
    A_in = A
    allocate(work(1))
    lwork = -1
    call dtzrzf(M, N, A_in, M, TAU, work, lwork, info)
    call assert(info == 0, "workspace query failed for dtzrzf")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    call dtzrzf(M, N, A_in, M, TAU_rf, work, lwork, info_rf)
    A_rf = A_in
    call assert(info_rf == 0, "f77 dtzrzf failed")
    deallocate(work)

    ! Test mfi interface (short form)
    A_in = A
    call mfi_dtzrzf(A_in, TAU_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(TAU_mfi - TAU_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dtzrzf")

    ! Test mfi interface (full form)
    A_in = A
    call mfi_tzrzf(A_in, TAU_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_tzrzf")

    ! Short tau must be rejected
    block
        real(REAL64) :: TAU_short(1)
        integer :: info0
        TAU_short = 0.0_wp
        A_in = A
        call mfi_dtzrzf(A_in, TAU_short, info=info0)
        call assert(info0 == -1001, "short tau not rejected by mfi_dtzrzf")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_ctzrzf_gpu
    use f77_lapack, only: ctzrzf, f77_tzrzf
    use mfi_blas
    use mfi_lapack, only: mfi_tzrzf, mfi_ctzrzf

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 2, N = 6
    complex(REAL32) :: A(M,N), A_in(M,N), A_rf(M,N)
    complex(REAL32) :: TAU(M), TAU_rf(M), TAU_mfi(M)
    complex(REAL32), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    A(1,:) = [  .000000_wp,  2.000000_wp,  2.000000_wp,   .000000_wp,  2.000000_wp,  2.000000_wp]
    A(2,:) = [ 2.000000_wp, -1.000000_wp, -1.000000_wp,  1.500000_wp, -1.000000_wp, -1.000000_wp]

    ! Test f77 interface - workspace query and actual call
    A_in = A
    allocate(work(1))
    lwork = -1
    call ctzrzf(M, N, A_in, M, TAU, work, lwork, info)
    call assert(info == 0, "workspace query failed for ctzrzf")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    call ctzrzf(M, N, A_in, M, TAU_rf, work, lwork, info_rf)
    A_rf = A_in
    call assert(info_rf == 0, "f77 ctzrzf failed")
    deallocate(work)

    ! Test mfi interface (short form)
    A_in = A
    call mfi_ctzrzf(A_in, TAU_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(TAU_mfi - TAU_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_ctzrzf")

    ! Test mfi interface (full form)
    A_in = A
    call mfi_tzrzf(A_in, TAU_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_tzrzf")

    ! Short tau must be rejected
    block
        complex(REAL32) :: TAU_short(1)
        integer :: info0
        TAU_short = 0.0_wp
        A_in = A
        call mfi_ctzrzf(A_in, TAU_short, info=info0)
        call assert(info0 == -1001, "short tau not rejected by mfi_ctzrzf")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_ztzrzf_gpu
    use f77_lapack, only: ztzrzf, f77_tzrzf
    use mfi_blas
    use mfi_lapack, only: mfi_tzrzf, mfi_ztzrzf

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 2, N = 6
    complex(REAL64) :: A(M,N), A_in(M,N), A_rf(M,N)
    complex(REAL64) :: TAU(M), TAU_rf(M), TAU_mfi(M)
    complex(REAL64), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    A(1,:) = [  .000000_wp,  2.000000_wp,  2.000000_wp,   .000000_wp,  2.000000_wp,  2.000000_wp]
    A(2,:) = [ 2.000000_wp, -1.000000_wp, -1.000000_wp,  1.500000_wp, -1.000000_wp, -1.000000_wp]

    ! Test f77 interface - workspace query and actual call
    A_in = A
    allocate(work(1))
    lwork = -1
    call ztzrzf(M, N, A_in, M, TAU, work, lwork, info)
    call assert(info == 0, "workspace query failed for ztzrzf")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    call ztzrzf(M, N, A_in, M, TAU_rf, work, lwork, info_rf)
    A_rf = A_in
    call assert(info_rf == 0, "f77 ztzrzf failed")
    deallocate(work)

    ! Test mfi interface (short form)
    A_in = A
    call mfi_ztzrzf(A_in, TAU_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(TAU_mfi - TAU_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_ztzrzf")

    ! Test mfi interface (full form)
    A_in = A
    call mfi_tzrzf(A_in, TAU_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_tzrzf")

    ! Short tau must be rejected
    block
        complex(REAL64) :: TAU_short(1)
        integer :: info0
        TAU_short = 0.0_wp
        A_in = A
        call mfi_ztzrzf(A_in, TAU_short, info=info0)
        call assert(info0 == -1001, "short tau not rejected by mfi_ztzrzf")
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


