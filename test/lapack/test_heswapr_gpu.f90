  program test_heswapr_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: cheswapr, zheswapr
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
 call test_cheswapr_gpu 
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
        "testing [34mc[0m mfi_heswapr ([32mGPU[0m) against [34mcheswapr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zheswapr_gpu 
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
        "testing [33mz[0m mfi_heswapr ([32mGPU[0m) against [33mzheswapr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_cheswapr_gpu
    use f77_lapack, only: cheswapr
    use mfi_blas
    use mfi_lapack, only: mfi_heswapr

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    complex(REAL32) :: A(N,N), A_rf(N,N), A_mfi(N,N)
    complex(REAL32) :: A_big(N+2,N), A_rf_big(N+2,N), A_mfi_big(N+2,N)
    real(REAL32) :: tol
    integer :: i, j, info_mfi

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Hermitian (symmetric) matrix
    A = 0.0_wp
    do i = 1, N
        A(i,i) = real(5*i, wp)
    end do
    do j = 2, N
        do i = 1, j-1
            A(i,j) = real(i + j, wp)
            A(j,i) = A(i,j)
        end do
    end do
    A(1,2) = cmplx(1.0_wp, 0.5_wp, wp)
    A(2,1) = cmplx(1.0_wp, -0.5_wp, wp)
    A(2,4) = cmplx(-0.5_wp, 0.25_wp, wp)
    A(4,2) = cmplx(-0.5_wp, -0.25_wp, wp)

    ! Non-adjacent swap
    A_rf = A
    call cheswapr('U', N, A_rf, N, 2, 4)
    A_mfi = A
    call mfi_heswapr(A_mfi, 2, 4, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(A_mfi - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "different results for mfi_heswapr")
    call assert(abs(A_mfi(2,2) - A(4,4)) <= tol .and. abs(A_mfi(4,4) - A(2,2)) <= tol, &
        "mfi_heswapr: diagonal not swapped")
    ! Only the stored (upper) triangle is updated
    do j = 2, N
        do i = 1, j-1
            call assert(abs(A_mfi(j,i) - A(j,i)) <= tol, &
                "mfi_heswapr: unstored triangle modified")
        end do
    end do

    ! Adjacent swap
    A_rf = A
    call cheswapr('U', N, A_rf, N, 2, 3)
    A_mfi = A
    call mfi_heswapr(A_mfi, 2, 3, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(A_mfi - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "different results for mfi_heswapr (adjacent)")

    ! Reversed indices are normalized (LAPACK only handles i1 <= i2)
    A_rf = A
    call cheswapr('U', N, A_rf, N, 2, 4)
    A_mfi = A
    call mfi_heswapr(A_mfi, 4, 2, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(A_mfi - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "different results for mfi_heswapr (reversed indices)")

    ! Leading dimension larger than n
    A_big = 0.0_wp
    A_big(1:N,:) = A
    A_rf_big = A_big
    call cheswapr('U', N, A_rf_big, N+2, 2, 4)
    A_mfi_big = A_big
    call mfi_heswapr(A_mfi_big, 2, 4, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(A_mfi_big - A_rf_big) <= tol * max(1.0_wp, maxval(abs(A_rf_big)))), &
        "different results for mfi_heswapr (lda > n)")

    ! Lowercase uplo
    A_rf = A
    call cheswapr('L', N, A_rf, N, 1, 3)
    A_mfi = A
    call mfi_heswapr(A_mfi, 1, 3, uplo='l', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(A_mfi - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "different results for mfi_heswapr (lowercase)")

    ! Lower triangle
    A_rf = A
    call cheswapr('L', N, A_rf, N, 1, 3)
    A_mfi = A
    call mfi_heswapr(A_mfi, 1, 3, uplo='L', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(A_mfi - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "different results for mfi_heswapr (lower)")

    ! Error paths
    A_mfi = A
    call mfi_heswapr(A_mfi, 0, 2, info=info_mfi)
    call assert(info_mfi == -1001, "i1 = 0 not rejected by mfi_heswapr")
    call mfi_heswapr(A_mfi, 1, N+1, info=info_mfi)
    call assert(info_mfi == -1001, "i2 > n not rejected by mfi_heswapr")
    call mfi_heswapr(A_mfi, 1, 2, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_heswapr")
    call mfi_heswapr(A_mfi(1:N-1,:), 1, 2, info=info_mfi)
    call assert(info_mfi == -1001, "short a not rejected by mfi_heswapr")
    call mfi_heswapr(A_mfi, 1, 2, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001 .and. all(abs(A_mfi - A) <= tol), &
        "invalid uplo not rejected by mfi_heswapr or a modified")
    call mfi_heswapr(A(1:0,1:0), 0, 0, info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_heswapr")
    call mfi_heswapr(A_mfi, 2, 2, info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(A_mfi - A) <= tol), &
        "i1 = i2 not a no-op in mfi_heswapr")

    call mfi_force_cpu()
end subroutine
subroutine test_zheswapr_gpu
    use f77_lapack, only: zheswapr
    use mfi_blas
    use mfi_lapack, only: mfi_heswapr

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    complex(REAL64) :: A(N,N), A_rf(N,N), A_mfi(N,N)
    complex(REAL64) :: A_big(N+2,N), A_rf_big(N+2,N), A_mfi_big(N+2,N)
    real(REAL64) :: tol
    integer :: i, j, info_mfi

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Hermitian (symmetric) matrix
    A = 0.0_wp
    do i = 1, N
        A(i,i) = real(5*i, wp)
    end do
    do j = 2, N
        do i = 1, j-1
            A(i,j) = real(i + j, wp)
            A(j,i) = A(i,j)
        end do
    end do
    A(1,2) = cmplx(1.0_wp, 0.5_wp, wp)
    A(2,1) = cmplx(1.0_wp, -0.5_wp, wp)
    A(2,4) = cmplx(-0.5_wp, 0.25_wp, wp)
    A(4,2) = cmplx(-0.5_wp, -0.25_wp, wp)

    ! Non-adjacent swap
    A_rf = A
    call zheswapr('U', N, A_rf, N, 2, 4)
    A_mfi = A
    call mfi_heswapr(A_mfi, 2, 4, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(A_mfi - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "different results for mfi_heswapr")
    call assert(abs(A_mfi(2,2) - A(4,4)) <= tol .and. abs(A_mfi(4,4) - A(2,2)) <= tol, &
        "mfi_heswapr: diagonal not swapped")
    ! Only the stored (upper) triangle is updated
    do j = 2, N
        do i = 1, j-1
            call assert(abs(A_mfi(j,i) - A(j,i)) <= tol, &
                "mfi_heswapr: unstored triangle modified")
        end do
    end do

    ! Adjacent swap
    A_rf = A
    call zheswapr('U', N, A_rf, N, 2, 3)
    A_mfi = A
    call mfi_heswapr(A_mfi, 2, 3, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(A_mfi - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "different results for mfi_heswapr (adjacent)")

    ! Reversed indices are normalized (LAPACK only handles i1 <= i2)
    A_rf = A
    call zheswapr('U', N, A_rf, N, 2, 4)
    A_mfi = A
    call mfi_heswapr(A_mfi, 4, 2, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(A_mfi - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "different results for mfi_heswapr (reversed indices)")

    ! Leading dimension larger than n
    A_big = 0.0_wp
    A_big(1:N,:) = A
    A_rf_big = A_big
    call zheswapr('U', N, A_rf_big, N+2, 2, 4)
    A_mfi_big = A_big
    call mfi_heswapr(A_mfi_big, 2, 4, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(A_mfi_big - A_rf_big) <= tol * max(1.0_wp, maxval(abs(A_rf_big)))), &
        "different results for mfi_heswapr (lda > n)")

    ! Lowercase uplo
    A_rf = A
    call zheswapr('L', N, A_rf, N, 1, 3)
    A_mfi = A
    call mfi_heswapr(A_mfi, 1, 3, uplo='l', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(A_mfi - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "different results for mfi_heswapr (lowercase)")

    ! Lower triangle
    A_rf = A
    call zheswapr('L', N, A_rf, N, 1, 3)
    A_mfi = A
    call mfi_heswapr(A_mfi, 1, 3, uplo='L', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(A_mfi - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "different results for mfi_heswapr (lower)")

    ! Error paths
    A_mfi = A
    call mfi_heswapr(A_mfi, 0, 2, info=info_mfi)
    call assert(info_mfi == -1001, "i1 = 0 not rejected by mfi_heswapr")
    call mfi_heswapr(A_mfi, 1, N+1, info=info_mfi)
    call assert(info_mfi == -1001, "i2 > n not rejected by mfi_heswapr")
    call mfi_heswapr(A_mfi, 1, 2, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_heswapr")
    call mfi_heswapr(A_mfi(1:N-1,:), 1, 2, info=info_mfi)
    call assert(info_mfi == -1001, "short a not rejected by mfi_heswapr")
    call mfi_heswapr(A_mfi, 1, 2, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001 .and. all(abs(A_mfi - A) <= tol), &
        "invalid uplo not rejected by mfi_heswapr or a modified")
    call mfi_heswapr(A(1:0,1:0), 0, 0, info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_heswapr")
    call mfi_heswapr(A_mfi, 2, 2, info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(A_mfi - A) <= tol), &
        "i1 = i2 not a no-op in mfi_heswapr")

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


