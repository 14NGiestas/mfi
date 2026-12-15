  program test_trttp_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: strttp, dtrttp, ctrttp, ztrttp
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
 call test_strttp_gpu 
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
        "testing [31ms[0m mfi_trttp ([32mGPU[0m) against [31mstrttp[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dtrttp_gpu 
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
        "testing [32md[0m mfi_trttp ([32mGPU[0m) against [32mdtrttp[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ctrttp_gpu 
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
        "testing [34mc[0m mfi_trttp ([32mGPU[0m) against [34mctrttp[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ztrttp_gpu 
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
        "testing [33mz[0m mfi_trttp ([32mGPU[0m) against [33mztrttp[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_strttp_gpu
    use f77_lapack, only: strttp
    use mfi_blas
    use mfi_lapack, only: mfi_trttp, mfi_strttp

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NT = N*(N+1)/2
    real(REAL32) :: A(N,N), AP(NT), AP_rf(NT), AP_mfi(NT)
    integer :: info_rf, info_mfi, i, j, k

    call mfi_force_gpu()

    A = 0.0_wp
    do j = 1, N
        do i = 1, j
            A(i,j) = real(i*10+j, wp)
        end do
    end do
    AP_rf = 0.0_wp
    call strttp('U', N, A, N, AP_rf, info_rf)
    call assert(info_rf == 0, "f77 strttp failed")
    AP_mfi = 0.0_wp
    call mfi_strttp(A, AP_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_strttp")

    ! Lower triangle via the generic entry
    A = transpose(A)
    AP_rf = 0.0_wp
    call strttp('L', N, A, N, AP_rf, info_rf)
    AP_mfi = 0.0_wp
    call mfi_trttp(A, AP_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))), &
                "uplo='L' results differ for mfi_trttp")

    ! Invalid uplo is rejected
    ! Short output is rejected
    block
        real(REAL32) :: AP_short(1)
        integer :: info0
        AP_short = 0.0_wp
        call mfi_strttp(A, AP_short, info=info0)
        call assert(info0 == -1001, "short ap not rejected by mfi_strttp")
    end block

    call mfi_strttp(A, AP_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_strttp")

    call mfi_force_cpu()
end subroutine
subroutine test_dtrttp_gpu
    use f77_lapack, only: dtrttp
    use mfi_blas
    use mfi_lapack, only: mfi_trttp, mfi_dtrttp

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NT = N*(N+1)/2
    real(REAL64) :: A(N,N), AP(NT), AP_rf(NT), AP_mfi(NT)
    integer :: info_rf, info_mfi, i, j, k

    call mfi_force_gpu()

    A = 0.0_wp
    do j = 1, N
        do i = 1, j
            A(i,j) = real(i*10+j, wp)
        end do
    end do
    AP_rf = 0.0_wp
    call dtrttp('U', N, A, N, AP_rf, info_rf)
    call assert(info_rf == 0, "f77 dtrttp failed")
    AP_mfi = 0.0_wp
    call mfi_dtrttp(A, AP_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dtrttp")

    ! Lower triangle via the generic entry
    A = transpose(A)
    AP_rf = 0.0_wp
    call dtrttp('L', N, A, N, AP_rf, info_rf)
    AP_mfi = 0.0_wp
    call mfi_trttp(A, AP_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))), &
                "uplo='L' results differ for mfi_trttp")

    ! Invalid uplo is rejected
    ! Short output is rejected
    block
        real(REAL64) :: AP_short(1)
        integer :: info0
        AP_short = 0.0_wp
        call mfi_dtrttp(A, AP_short, info=info0)
        call assert(info0 == -1001, "short ap not rejected by mfi_dtrttp")
    end block

    call mfi_dtrttp(A, AP_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_dtrttp")

    call mfi_force_cpu()
end subroutine
subroutine test_ctrttp_gpu
    use f77_lapack, only: ctrttp
    use mfi_blas
    use mfi_lapack, only: mfi_trttp, mfi_ctrttp

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NT = N*(N+1)/2
    complex(REAL32) :: A(N,N), AP(NT), AP_rf(NT), AP_mfi(NT)
    integer :: info_rf, info_mfi, i, j, k

    call mfi_force_gpu()

    A = 0.0_wp
    do j = 1, N
        do i = 1, j
            A(i,j) = cmplx(real(i+j, wp), real(i-j, wp), wp)
        end do
    end do
    AP_rf = 0.0_wp
    call ctrttp('U', N, A, N, AP_rf, info_rf)
    call assert(info_rf == 0, "f77 ctrttp failed")
    AP_mfi = 0.0_wp
    call mfi_ctrttp(A, AP_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_ctrttp")

    ! Lower triangle via the generic entry
    A = transpose(A)
    AP_rf = 0.0_wp
    call ctrttp('L', N, A, N, AP_rf, info_rf)
    AP_mfi = 0.0_wp
    call mfi_trttp(A, AP_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))), &
                "uplo='L' results differ for mfi_trttp")

    ! Invalid uplo is rejected
    ! Short output is rejected
    block
        complex(REAL32) :: AP_short(1)
        integer :: info0
        AP_short = 0.0_wp
        call mfi_ctrttp(A, AP_short, info=info0)
        call assert(info0 == -1001, "short ap not rejected by mfi_ctrttp")
    end block

    call mfi_ctrttp(A, AP_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_ctrttp")

    call mfi_force_cpu()
end subroutine
subroutine test_ztrttp_gpu
    use f77_lapack, only: ztrttp
    use mfi_blas
    use mfi_lapack, only: mfi_trttp, mfi_ztrttp

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NT = N*(N+1)/2
    complex(REAL64) :: A(N,N), AP(NT), AP_rf(NT), AP_mfi(NT)
    integer :: info_rf, info_mfi, i, j, k

    call mfi_force_gpu()

    A = 0.0_wp
    do j = 1, N
        do i = 1, j
            A(i,j) = cmplx(real(i+j, wp), real(i-j, wp), wp)
        end do
    end do
    AP_rf = 0.0_wp
    call ztrttp('U', N, A, N, AP_rf, info_rf)
    call assert(info_rf == 0, "f77 ztrttp failed")
    AP_mfi = 0.0_wp
    call mfi_ztrttp(A, AP_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_ztrttp")

    ! Lower triangle via the generic entry
    A = transpose(A)
    AP_rf = 0.0_wp
    call ztrttp('L', N, A, N, AP_rf, info_rf)
    AP_mfi = 0.0_wp
    call mfi_trttp(A, AP_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))), &
                "uplo='L' results differ for mfi_trttp")

    ! Invalid uplo is rejected
    ! Short output is rejected
    block
        complex(REAL64) :: AP_short(1)
        integer :: info0
        AP_short = 0.0_wp
        call mfi_ztrttp(A, AP_short, info=info0)
        call assert(info0 == -1001, "short ap not rejected by mfi_ztrttp")
    end block

    call mfi_ztrttp(A, AP_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_ztrttp")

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


