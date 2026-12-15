  program test_tpttr_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: stpttr, dtpttr, ctpttr, ztpttr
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
 call test_stpttr_gpu 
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
        "testing [31ms[0m mfi_tpttr ([32mGPU[0m) against [31mstpttr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dtpttr_gpu 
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
        "testing [32md[0m mfi_tpttr ([32mGPU[0m) against [32mdtpttr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ctpttr_gpu 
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
        "testing [34mc[0m mfi_tpttr ([32mGPU[0m) against [34mctpttr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ztpttr_gpu 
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
        "testing [33mz[0m mfi_tpttr ([32mGPU[0m) against [33mztpttr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_stpttr_gpu
    use f77_lapack, only: stpttr
    use mfi_blas
    use mfi_lapack, only: mfi_tpttr, mfi_stpttr

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NT = N*(N+1)/2
    real(REAL32) :: AP(NT), A(N,N), A_rf(N,N), A_mfi(N,N)
    integer :: info_rf, info_mfi, i, j, k

    call mfi_force_gpu()

    AP = 0.0_wp
    k = 1
    do j = 1, N
        do i = 1, j
            AP(k) = real(i*10+j, wp)
            k = k + 1
        end do
    end do
    A_rf = 0.0_wp
    call stpttr('U', N, AP, A_rf, N, info_rf)
    call assert(info_rf == 0, "f77 stpttr failed")
    A_mfi = 0.0_wp
    call mfi_stpttr(AP, A_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_stpttr")

    ! Lower triangle via the generic entry
    A_rf = 0.0_wp
    call stpttr('L', N, AP, A_rf, N, info_rf)
    A_mfi = 0.0_wp
    call mfi_tpttr(AP, A_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                "uplo='L' results differ for mfi_tpttr")

    ! Invalid uplo is rejected
    ! Short output is rejected
    block
        real(REAL32) :: A_short(N-1,N)
        integer :: info0
        A_short = 0.0_wp
        call mfi_stpttr(AP, A_short, info=info0)
        call assert(info0 == -1001, "short a not rejected by mfi_stpttr")
    end block

    call mfi_stpttr(AP, A_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_stpttr")

    call mfi_force_cpu()
end subroutine
subroutine test_dtpttr_gpu
    use f77_lapack, only: dtpttr
    use mfi_blas
    use mfi_lapack, only: mfi_tpttr, mfi_dtpttr

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NT = N*(N+1)/2
    real(REAL64) :: AP(NT), A(N,N), A_rf(N,N), A_mfi(N,N)
    integer :: info_rf, info_mfi, i, j, k

    call mfi_force_gpu()

    AP = 0.0_wp
    k = 1
    do j = 1, N
        do i = 1, j
            AP(k) = real(i*10+j, wp)
            k = k + 1
        end do
    end do
    A_rf = 0.0_wp
    call dtpttr('U', N, AP, A_rf, N, info_rf)
    call assert(info_rf == 0, "f77 dtpttr failed")
    A_mfi = 0.0_wp
    call mfi_dtpttr(AP, A_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dtpttr")

    ! Lower triangle via the generic entry
    A_rf = 0.0_wp
    call dtpttr('L', N, AP, A_rf, N, info_rf)
    A_mfi = 0.0_wp
    call mfi_tpttr(AP, A_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                "uplo='L' results differ for mfi_tpttr")

    ! Invalid uplo is rejected
    ! Short output is rejected
    block
        real(REAL64) :: A_short(N-1,N)
        integer :: info0
        A_short = 0.0_wp
        call mfi_dtpttr(AP, A_short, info=info0)
        call assert(info0 == -1001, "short a not rejected by mfi_dtpttr")
    end block

    call mfi_dtpttr(AP, A_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_dtpttr")

    call mfi_force_cpu()
end subroutine
subroutine test_ctpttr_gpu
    use f77_lapack, only: ctpttr
    use mfi_blas
    use mfi_lapack, only: mfi_tpttr, mfi_ctpttr

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NT = N*(N+1)/2
    complex(REAL32) :: AP(NT), A(N,N), A_rf(N,N), A_mfi(N,N)
    integer :: info_rf, info_mfi, i, j, k

    call mfi_force_gpu()

    AP = 0.0_wp
    k = 1
    do j = 1, N
        do i = 1, j
            AP(k) = cmplx(real(i+j, wp), real(i-j, wp), wp)
            k = k + 1
        end do
    end do
    A_rf = 0.0_wp
    call ctpttr('U', N, AP, A_rf, N, info_rf)
    call assert(info_rf == 0, "f77 ctpttr failed")
    A_mfi = 0.0_wp
    call mfi_ctpttr(AP, A_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_ctpttr")

    ! Lower triangle via the generic entry
    A_rf = 0.0_wp
    call ctpttr('L', N, AP, A_rf, N, info_rf)
    A_mfi = 0.0_wp
    call mfi_tpttr(AP, A_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                "uplo='L' results differ for mfi_tpttr")

    ! Invalid uplo is rejected
    ! Short output is rejected
    block
        complex(REAL32) :: A_short(N-1,N)
        integer :: info0
        A_short = 0.0_wp
        call mfi_ctpttr(AP, A_short, info=info0)
        call assert(info0 == -1001, "short a not rejected by mfi_ctpttr")
    end block

    call mfi_ctpttr(AP, A_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_ctpttr")

    call mfi_force_cpu()
end subroutine
subroutine test_ztpttr_gpu
    use f77_lapack, only: ztpttr
    use mfi_blas
    use mfi_lapack, only: mfi_tpttr, mfi_ztpttr

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NT = N*(N+1)/2
    complex(REAL64) :: AP(NT), A(N,N), A_rf(N,N), A_mfi(N,N)
    integer :: info_rf, info_mfi, i, j, k

    call mfi_force_gpu()

    AP = 0.0_wp
    k = 1
    do j = 1, N
        do i = 1, j
            AP(k) = cmplx(real(i+j, wp), real(i-j, wp), wp)
            k = k + 1
        end do
    end do
    A_rf = 0.0_wp
    call ztpttr('U', N, AP, A_rf, N, info_rf)
    call assert(info_rf == 0, "f77 ztpttr failed")
    A_mfi = 0.0_wp
    call mfi_ztpttr(AP, A_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_ztpttr")

    ! Lower triangle via the generic entry
    A_rf = 0.0_wp
    call ztpttr('L', N, AP, A_rf, N, info_rf)
    A_mfi = 0.0_wp
    call mfi_tpttr(AP, A_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                "uplo='L' results differ for mfi_tpttr")

    ! Invalid uplo is rejected
    ! Short output is rejected
    block
        complex(REAL64) :: A_short(N-1,N)
        integer :: info0
        A_short = 0.0_wp
        call mfi_ztpttr(AP, A_short, info=info0)
        call assert(info0 == -1001, "short a not rejected by mfi_ztpttr")
    end block

    call mfi_ztpttr(AP, A_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_ztpttr")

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


