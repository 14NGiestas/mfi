  program test_laswp_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: slaswp, dlaswp, claswp, zlaswp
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
 call test_slaswp_gpu 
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
        "testing [31ms[0m mfi_laswp ([32mGPU[0m) against [31mslaswp[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dlaswp_gpu 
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
        "testing [32md[0m mfi_laswp ([32mGPU[0m) against [32mdlaswp[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_claswp_gpu 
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
        "testing [34mc[0m mfi_laswp ([32mGPU[0m) against [34mclaswp[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zlaswp_gpu 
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
        "testing [33mz[0m mfi_laswp ([32mGPU[0m) against [33mzlaswp[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_slaswp_gpu
    use f77_lapack, only: slaswp
    use mfi_blas
    use mfi_lapack, only: mfi_laswp, mfi_slaswp

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 4, N = 3
    real(REAL32) :: A(M,N), A_rf(M,N), A_mfi(M,N)
    integer :: IPIV(M)
    integer :: i, j

    call mfi_force_gpu()

    A = 0.0_wp
    do j = 1, N
        do i = 1, M
            A(i,j) = real(i*10+j, wp)
        end do
    end do
    IPIV = [3, 1, 4, 2]

    A_rf = A
    call slaswp(N, A_rf, M, 1, M, IPIV, 1)

    A_mfi = A
    call mfi_slaswp(A_mfi, IPIV, 1, M)
    call assert(all(A_mfi == A_rf), &
                "different results for mfi_slaswp")

    ! Generic entry, stride 1 explicit
    A_mfi = A
    call mfi_laswp(A_mfi, IPIV, 1, M, incx=1)
    call assert(all(A_mfi == A_rf), &
                "different results for mfi_laswp")

    ! Partial range k1=2, k2=3
    A_rf = A
    call slaswp(N, A_rf, M, 2, 3, IPIV, 1)
    A_mfi = A
    call mfi_slaswp(A_mfi, IPIV, 2, 3)
    call assert(all(A_mfi == A_rf), &
                "partial-range results differ for mfi_slaswp")

    ! Stride 2 (ipiv needs k1+(k2-k1)*2 = 7 elements)
    block
        integer :: IPIV2(7)
        IPIV2 = 0
        IPIV2(1) = 3; IPIV2(3) = 1; IPIV2(5) = 4; IPIV2(7) = 2
        A_rf = A
        call slaswp(N, A_rf, M, 1, M, IPIV2, 2)
        A_mfi = A
        call mfi_slaswp(A_mfi, IPIV2, 1, M, incx=2)
        call assert(all(A_mfi == A_rf), "incx=2 results differ for mfi_slaswp")
    end block

    ! Guarded no-ops leave A untouched
    A_mfi = A
    call mfi_slaswp(A_mfi, IPIV, 1, M, incx=0)
    call assert(all(A_mfi == A), "incx=0 should be a no-op for mfi_slaswp")
    A_mfi = A
    call mfi_slaswp(A_mfi, IPIV, 3, 1)
    call assert(all(A_mfi == A), "k1>k2 should be a no-op for mfi_slaswp")
    A_mfi = A
    call mfi_slaswp(A_mfi, IPIV(1:2), 2, 3)
    call assert(all(A_mfi == A), "short ipiv should be a no-op for mfi_slaswp")

    call mfi_force_cpu()
end subroutine
subroutine test_dlaswp_gpu
    use f77_lapack, only: dlaswp
    use mfi_blas
    use mfi_lapack, only: mfi_laswp, mfi_dlaswp

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 4, N = 3
    real(REAL64) :: A(M,N), A_rf(M,N), A_mfi(M,N)
    integer :: IPIV(M)
    integer :: i, j

    call mfi_force_gpu()

    A = 0.0_wp
    do j = 1, N
        do i = 1, M
            A(i,j) = real(i*10+j, wp)
        end do
    end do
    IPIV = [3, 1, 4, 2]

    A_rf = A
    call dlaswp(N, A_rf, M, 1, M, IPIV, 1)

    A_mfi = A
    call mfi_dlaswp(A_mfi, IPIV, 1, M)
    call assert(all(A_mfi == A_rf), &
                "different results for mfi_dlaswp")

    ! Generic entry, stride 1 explicit
    A_mfi = A
    call mfi_laswp(A_mfi, IPIV, 1, M, incx=1)
    call assert(all(A_mfi == A_rf), &
                "different results for mfi_laswp")

    ! Partial range k1=2, k2=3
    A_rf = A
    call dlaswp(N, A_rf, M, 2, 3, IPIV, 1)
    A_mfi = A
    call mfi_dlaswp(A_mfi, IPIV, 2, 3)
    call assert(all(A_mfi == A_rf), &
                "partial-range results differ for mfi_dlaswp")

    ! Stride 2 (ipiv needs k1+(k2-k1)*2 = 7 elements)
    block
        integer :: IPIV2(7)
        IPIV2 = 0
        IPIV2(1) = 3; IPIV2(3) = 1; IPIV2(5) = 4; IPIV2(7) = 2
        A_rf = A
        call dlaswp(N, A_rf, M, 1, M, IPIV2, 2)
        A_mfi = A
        call mfi_dlaswp(A_mfi, IPIV2, 1, M, incx=2)
        call assert(all(A_mfi == A_rf), "incx=2 results differ for mfi_dlaswp")
    end block

    ! Guarded no-ops leave A untouched
    A_mfi = A
    call mfi_dlaswp(A_mfi, IPIV, 1, M, incx=0)
    call assert(all(A_mfi == A), "incx=0 should be a no-op for mfi_dlaswp")
    A_mfi = A
    call mfi_dlaswp(A_mfi, IPIV, 3, 1)
    call assert(all(A_mfi == A), "k1>k2 should be a no-op for mfi_dlaswp")
    A_mfi = A
    call mfi_dlaswp(A_mfi, IPIV(1:2), 2, 3)
    call assert(all(A_mfi == A), "short ipiv should be a no-op for mfi_dlaswp")

    call mfi_force_cpu()
end subroutine
subroutine test_claswp_gpu
    use f77_lapack, only: claswp
    use mfi_blas
    use mfi_lapack, only: mfi_laswp, mfi_claswp

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 4, N = 3
    complex(REAL32) :: A(M,N), A_rf(M,N), A_mfi(M,N)
    integer :: IPIV(M)
    integer :: i, j

    call mfi_force_gpu()

    A = 0.0_wp
    do j = 1, N
        do i = 1, M
            A(i,j) = real(i*10+j, wp)
        end do
    end do
    IPIV = [3, 1, 4, 2]

    A_rf = A
    call claswp(N, A_rf, M, 1, M, IPIV, 1)

    A_mfi = A
    call mfi_claswp(A_mfi, IPIV, 1, M)
    call assert(all(A_mfi == A_rf), &
                "different results for mfi_claswp")

    ! Generic entry, stride 1 explicit
    A_mfi = A
    call mfi_laswp(A_mfi, IPIV, 1, M, incx=1)
    call assert(all(A_mfi == A_rf), &
                "different results for mfi_laswp")

    ! Partial range k1=2, k2=3
    A_rf = A
    call claswp(N, A_rf, M, 2, 3, IPIV, 1)
    A_mfi = A
    call mfi_claswp(A_mfi, IPIV, 2, 3)
    call assert(all(A_mfi == A_rf), &
                "partial-range results differ for mfi_claswp")

    ! Stride 2 (ipiv needs k1+(k2-k1)*2 = 7 elements)
    block
        integer :: IPIV2(7)
        IPIV2 = 0
        IPIV2(1) = 3; IPIV2(3) = 1; IPIV2(5) = 4; IPIV2(7) = 2
        A_rf = A
        call claswp(N, A_rf, M, 1, M, IPIV2, 2)
        A_mfi = A
        call mfi_claswp(A_mfi, IPIV2, 1, M, incx=2)
        call assert(all(A_mfi == A_rf), "incx=2 results differ for mfi_claswp")
    end block

    ! Guarded no-ops leave A untouched
    A_mfi = A
    call mfi_claswp(A_mfi, IPIV, 1, M, incx=0)
    call assert(all(A_mfi == A), "incx=0 should be a no-op for mfi_claswp")
    A_mfi = A
    call mfi_claswp(A_mfi, IPIV, 3, 1)
    call assert(all(A_mfi == A), "k1>k2 should be a no-op for mfi_claswp")
    A_mfi = A
    call mfi_claswp(A_mfi, IPIV(1:2), 2, 3)
    call assert(all(A_mfi == A), "short ipiv should be a no-op for mfi_claswp")

    call mfi_force_cpu()
end subroutine
subroutine test_zlaswp_gpu
    use f77_lapack, only: zlaswp
    use mfi_blas
    use mfi_lapack, only: mfi_laswp, mfi_zlaswp

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 4, N = 3
    complex(REAL64) :: A(M,N), A_rf(M,N), A_mfi(M,N)
    integer :: IPIV(M)
    integer :: i, j

    call mfi_force_gpu()

    A = 0.0_wp
    do j = 1, N
        do i = 1, M
            A(i,j) = real(i*10+j, wp)
        end do
    end do
    IPIV = [3, 1, 4, 2]

    A_rf = A
    call zlaswp(N, A_rf, M, 1, M, IPIV, 1)

    A_mfi = A
    call mfi_zlaswp(A_mfi, IPIV, 1, M)
    call assert(all(A_mfi == A_rf), &
                "different results for mfi_zlaswp")

    ! Generic entry, stride 1 explicit
    A_mfi = A
    call mfi_laswp(A_mfi, IPIV, 1, M, incx=1)
    call assert(all(A_mfi == A_rf), &
                "different results for mfi_laswp")

    ! Partial range k1=2, k2=3
    A_rf = A
    call zlaswp(N, A_rf, M, 2, 3, IPIV, 1)
    A_mfi = A
    call mfi_zlaswp(A_mfi, IPIV, 2, 3)
    call assert(all(A_mfi == A_rf), &
                "partial-range results differ for mfi_zlaswp")

    ! Stride 2 (ipiv needs k1+(k2-k1)*2 = 7 elements)
    block
        integer :: IPIV2(7)
        IPIV2 = 0
        IPIV2(1) = 3; IPIV2(3) = 1; IPIV2(5) = 4; IPIV2(7) = 2
        A_rf = A
        call zlaswp(N, A_rf, M, 1, M, IPIV2, 2)
        A_mfi = A
        call mfi_zlaswp(A_mfi, IPIV2, 1, M, incx=2)
        call assert(all(A_mfi == A_rf), "incx=2 results differ for mfi_zlaswp")
    end block

    ! Guarded no-ops leave A untouched
    A_mfi = A
    call mfi_zlaswp(A_mfi, IPIV, 1, M, incx=0)
    call assert(all(A_mfi == A), "incx=0 should be a no-op for mfi_zlaswp")
    A_mfi = A
    call mfi_zlaswp(A_mfi, IPIV, 3, 1)
    call assert(all(A_mfi == A), "k1>k2 should be a no-op for mfi_zlaswp")
    A_mfi = A
    call mfi_zlaswp(A_mfi, IPIV(1:2), 2, 3)
    call assert(all(A_mfi == A), "short ipiv should be a no-op for mfi_zlaswp")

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


