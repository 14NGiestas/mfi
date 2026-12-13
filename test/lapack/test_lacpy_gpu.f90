  program test_lacpy_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: slacpy, dlacpy, clacpy, zlacpy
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
 call test_slacpy_gpu 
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
        "testing [31ms[0m mfi_lacpy ([32mGPU[0m) against [31mslacpy[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dlacpy_gpu 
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
        "testing [32md[0m mfi_lacpy ([32mGPU[0m) against [32mdlacpy[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_clacpy_gpu 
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
        "testing [34mc[0m mfi_lacpy ([32mGPU[0m) against [34mclacpy[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zlacpy_gpu 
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
        "testing [33mz[0m mfi_lacpy ([32mGPU[0m) against [33mzlacpy[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_slacpy_gpu
    use f77_lapack, only: slacpy
    use mfi_blas
    use mfi_lapack, only: mfi_lacpy, mfi_slacpy

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 3, N = 4
    real(REAL32) :: A(M,N), B_rf(M,N), B_mfi(M,N)
    integer :: k, info, i, j
    character :: uplo

    call mfi_force_gpu()

    A = 0.0_wp
    do j = 1, N
        do i = 1, M
            A(i,j) = real(i*10+j, wp)
        end do
    end do

    do k = 1, 3
        uplo = 'AUL'(k:k)
        B_rf = -1.0_wp
        call slacpy(uplo, M, N, A, M, B_rf, M)
        B_mfi = -1.0_wp
        call mfi_lacpy(A, B_mfi, uplo=uplo)
        call assert(all(B_mfi == B_rf), "copy differs for mfi_lacpy (uplo="//uplo//")")
    end do

    ! A successful call reports info = 0
    B_mfi = -1.0_wp
    call mfi_slacpy(A, B_mfi, info=info)
    call assert(info == 0, "valid call should report info=0 for mfi_slacpy")

    ! A larger destination is fine (only the leading block is written)
    block
        real(REAL32) :: B_big(M+2,N+1), B_big_ref(M+2,N+1)
        B_big = -7.0_wp
        B_big_ref = B_big
        call slacpy('A', M, N, A, M, B_big_ref, M+2)
        call mfi_slacpy(A, B_big)
        call assert(all(B_big == B_big_ref), "larger destination mishandled by mfi_slacpy")
    end block

    ! Short destinations (rows or columns) are reported
    block
        real(REAL32) :: B_bad(M,N-1), B_bad2(M-1,N)
        B_bad = 0.0_wp
        B_bad2 = 0.0_wp
        call mfi_slacpy(A, B_bad, info=info)
        call assert(info == -1001 .and. all(B_bad == 0.0_wp), "short b (columns) not reported by mfi_slacpy")
        call mfi_slacpy(A, B_bad2, info=info)
        call assert(info == -1001 .and. all(B_bad2 == 0.0_wp), "short b (rows) not reported by mfi_slacpy")
    end block

    ! Invalid uplo is reported
    block
        B_mfi = -1.0_wp
        call mfi_slacpy(A, B_mfi, uplo='X', info=info)
        call assert(info == -1001 .and. all(B_mfi == -1.0_wp), "invalid uplo not reported by mfi_slacpy")
    end block

    ! m=0 is a no-op
    block
        real(REAL32) :: A0(0,0), B0(0,0)
        call mfi_slacpy(A0, B0, info=info)
        call assert(info == 0, "m=n=0 should succeed for mfi_slacpy")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dlacpy_gpu
    use f77_lapack, only: dlacpy
    use mfi_blas
    use mfi_lapack, only: mfi_lacpy, mfi_dlacpy

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 3, N = 4
    real(REAL64) :: A(M,N), B_rf(M,N), B_mfi(M,N)
    integer :: k, info, i, j
    character :: uplo

    call mfi_force_gpu()

    A = 0.0_wp
    do j = 1, N
        do i = 1, M
            A(i,j) = real(i*10+j, wp)
        end do
    end do

    do k = 1, 3
        uplo = 'AUL'(k:k)
        B_rf = -1.0_wp
        call dlacpy(uplo, M, N, A, M, B_rf, M)
        B_mfi = -1.0_wp
        call mfi_lacpy(A, B_mfi, uplo=uplo)
        call assert(all(B_mfi == B_rf), "copy differs for mfi_lacpy (uplo="//uplo//")")
    end do

    ! A successful call reports info = 0
    B_mfi = -1.0_wp
    call mfi_dlacpy(A, B_mfi, info=info)
    call assert(info == 0, "valid call should report info=0 for mfi_dlacpy")

    ! A larger destination is fine (only the leading block is written)
    block
        real(REAL64) :: B_big(M+2,N+1), B_big_ref(M+2,N+1)
        B_big = -7.0_wp
        B_big_ref = B_big
        call dlacpy('A', M, N, A, M, B_big_ref, M+2)
        call mfi_dlacpy(A, B_big)
        call assert(all(B_big == B_big_ref), "larger destination mishandled by mfi_dlacpy")
    end block

    ! Short destinations (rows or columns) are reported
    block
        real(REAL64) :: B_bad(M,N-1), B_bad2(M-1,N)
        B_bad = 0.0_wp
        B_bad2 = 0.0_wp
        call mfi_dlacpy(A, B_bad, info=info)
        call assert(info == -1001 .and. all(B_bad == 0.0_wp), "short b (columns) not reported by mfi_dlacpy")
        call mfi_dlacpy(A, B_bad2, info=info)
        call assert(info == -1001 .and. all(B_bad2 == 0.0_wp), "short b (rows) not reported by mfi_dlacpy")
    end block

    ! Invalid uplo is reported
    block
        B_mfi = -1.0_wp
        call mfi_dlacpy(A, B_mfi, uplo='X', info=info)
        call assert(info == -1001 .and. all(B_mfi == -1.0_wp), "invalid uplo not reported by mfi_dlacpy")
    end block

    ! m=0 is a no-op
    block
        real(REAL64) :: A0(0,0), B0(0,0)
        call mfi_dlacpy(A0, B0, info=info)
        call assert(info == 0, "m=n=0 should succeed for mfi_dlacpy")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_clacpy_gpu
    use f77_lapack, only: clacpy
    use mfi_blas
    use mfi_lapack, only: mfi_lacpy, mfi_clacpy

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 3, N = 4
    complex(REAL32) :: A(M,N), B_rf(M,N), B_mfi(M,N)
    integer :: k, info, i, j
    character :: uplo

    call mfi_force_gpu()

    A = 0.0_wp
    do j = 1, N
        do i = 1, M
            A(i,j) = cmplx(real(i, wp), -real(j, wp), wp)
        end do
    end do

    do k = 1, 3
        uplo = 'AUL'(k:k)
        B_rf = -1.0_wp
        call clacpy(uplo, M, N, A, M, B_rf, M)
        B_mfi = -1.0_wp
        call mfi_lacpy(A, B_mfi, uplo=uplo)
        call assert(all(B_mfi == B_rf), "copy differs for mfi_lacpy (uplo="//uplo//")")
    end do

    ! A successful call reports info = 0
    B_mfi = -1.0_wp
    call mfi_clacpy(A, B_mfi, info=info)
    call assert(info == 0, "valid call should report info=0 for mfi_clacpy")

    ! A larger destination is fine (only the leading block is written)
    block
        complex(REAL32) :: B_big(M+2,N+1), B_big_ref(M+2,N+1)
        B_big = -7.0_wp
        B_big_ref = B_big
        call clacpy('A', M, N, A, M, B_big_ref, M+2)
        call mfi_clacpy(A, B_big)
        call assert(all(B_big == B_big_ref), "larger destination mishandled by mfi_clacpy")
    end block

    ! Short destinations (rows or columns) are reported
    block
        complex(REAL32) :: B_bad(M,N-1), B_bad2(M-1,N)
        B_bad = 0.0_wp
        B_bad2 = 0.0_wp
        call mfi_clacpy(A, B_bad, info=info)
        call assert(info == -1001 .and. all(B_bad == 0.0_wp), "short b (columns) not reported by mfi_clacpy")
        call mfi_clacpy(A, B_bad2, info=info)
        call assert(info == -1001 .and. all(B_bad2 == 0.0_wp), "short b (rows) not reported by mfi_clacpy")
    end block

    ! Invalid uplo is reported
    block
        B_mfi = -1.0_wp
        call mfi_clacpy(A, B_mfi, uplo='X', info=info)
        call assert(info == -1001 .and. all(B_mfi == -1.0_wp), "invalid uplo not reported by mfi_clacpy")
    end block

    ! m=0 is a no-op
    block
        complex(REAL32) :: A0(0,0), B0(0,0)
        call mfi_clacpy(A0, B0, info=info)
        call assert(info == 0, "m=n=0 should succeed for mfi_clacpy")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zlacpy_gpu
    use f77_lapack, only: zlacpy
    use mfi_blas
    use mfi_lapack, only: mfi_lacpy, mfi_zlacpy

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 3, N = 4
    complex(REAL64) :: A(M,N), B_rf(M,N), B_mfi(M,N)
    integer :: k, info, i, j
    character :: uplo

    call mfi_force_gpu()

    A = 0.0_wp
    do j = 1, N
        do i = 1, M
            A(i,j) = cmplx(real(i, wp), -real(j, wp), wp)
        end do
    end do

    do k = 1, 3
        uplo = 'AUL'(k:k)
        B_rf = -1.0_wp
        call zlacpy(uplo, M, N, A, M, B_rf, M)
        B_mfi = -1.0_wp
        call mfi_lacpy(A, B_mfi, uplo=uplo)
        call assert(all(B_mfi == B_rf), "copy differs for mfi_lacpy (uplo="//uplo//")")
    end do

    ! A successful call reports info = 0
    B_mfi = -1.0_wp
    call mfi_zlacpy(A, B_mfi, info=info)
    call assert(info == 0, "valid call should report info=0 for mfi_zlacpy")

    ! A larger destination is fine (only the leading block is written)
    block
        complex(REAL64) :: B_big(M+2,N+1), B_big_ref(M+2,N+1)
        B_big = -7.0_wp
        B_big_ref = B_big
        call zlacpy('A', M, N, A, M, B_big_ref, M+2)
        call mfi_zlacpy(A, B_big)
        call assert(all(B_big == B_big_ref), "larger destination mishandled by mfi_zlacpy")
    end block

    ! Short destinations (rows or columns) are reported
    block
        complex(REAL64) :: B_bad(M,N-1), B_bad2(M-1,N)
        B_bad = 0.0_wp
        B_bad2 = 0.0_wp
        call mfi_zlacpy(A, B_bad, info=info)
        call assert(info == -1001 .and. all(B_bad == 0.0_wp), "short b (columns) not reported by mfi_zlacpy")
        call mfi_zlacpy(A, B_bad2, info=info)
        call assert(info == -1001 .and. all(B_bad2 == 0.0_wp), "short b (rows) not reported by mfi_zlacpy")
    end block

    ! Invalid uplo is reported
    block
        B_mfi = -1.0_wp
        call mfi_zlacpy(A, B_mfi, uplo='X', info=info)
        call assert(info == -1001 .and. all(B_mfi == -1.0_wp), "invalid uplo not reported by mfi_zlacpy")
    end block

    ! m=0 is a no-op
    block
        complex(REAL64) :: A0(0,0), B0(0,0)
        call mfi_zlacpy(A0, B0, info=info)
        call assert(info == 0, "m=n=0 should succeed for mfi_zlacpy")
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


