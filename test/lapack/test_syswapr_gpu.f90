  program test_syswapr_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: ssyswapr, dsyswapr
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
 call test_ssyswapr_gpu 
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
        "testing [31ms[0m mfi_syswapr ([32mGPU[0m) against [31mssyswapr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dsyswapr_gpu 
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
        "testing [32md[0m mfi_syswapr ([32mGPU[0m) against [32mdsyswapr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_ssyswapr_gpu
    use f77_lapack, only: ssyswapr
    use mfi_blas
    use mfi_lapack, only: mfi_syswapr

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    real(REAL32) :: A(N,N), A_rf(N,N), A_mfi(N,N)
    real(REAL32) :: A_big(N+2,N), A_rf_big(N+2,N), A_mfi_big(N+2,N)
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

    ! Non-adjacent swap
    A_rf = A
    call ssyswapr('U', N, A_rf, N, 2, 4)
    A_mfi = A
    call mfi_syswapr(A_mfi, 2, 4, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(A_mfi - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "different results for mfi_syswapr")
    call assert(abs(A_mfi(2,2) - A(4,4)) <= tol .and. abs(A_mfi(4,4) - A(2,2)) <= tol, &
        "mfi_syswapr: diagonal not swapped")
    ! Only the stored (upper) triangle is updated
    do j = 2, N
        do i = 1, j-1
            call assert(abs(A_mfi(j,i) - A(j,i)) <= tol, &
                "mfi_syswapr: unstored triangle modified")
        end do
    end do

    ! Adjacent swap
    A_rf = A
    call ssyswapr('U', N, A_rf, N, 2, 3)
    A_mfi = A
    call mfi_syswapr(A_mfi, 2, 3, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(A_mfi - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "different results for mfi_syswapr (adjacent)")

    ! Reversed indices are normalized (LAPACK only handles i1 <= i2)
    A_rf = A
    call ssyswapr('U', N, A_rf, N, 2, 4)
    A_mfi = A
    call mfi_syswapr(A_mfi, 4, 2, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(A_mfi - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "different results for mfi_syswapr (reversed indices)")

    ! Leading dimension larger than n
    A_big = 0.0_wp
    A_big(1:N,:) = A
    A_rf_big = A_big
    call ssyswapr('U', N, A_rf_big, N+2, 2, 4)
    A_mfi_big = A_big
    call mfi_syswapr(A_mfi_big, 2, 4, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(A_mfi_big - A_rf_big) <= tol * max(1.0_wp, maxval(abs(A_rf_big)))), &
        "different results for mfi_syswapr (lda > n)")

    ! Lowercase uplo
    A_rf = A
    call ssyswapr('L', N, A_rf, N, 1, 3)
    A_mfi = A
    call mfi_syswapr(A_mfi, 1, 3, uplo='l', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(A_mfi - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "different results for mfi_syswapr (lowercase)")

    ! Lower triangle
    A_rf = A
    call ssyswapr('L', N, A_rf, N, 1, 3)
    A_mfi = A
    call mfi_syswapr(A_mfi, 1, 3, uplo='L', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(A_mfi - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "different results for mfi_syswapr (lower)")

    ! Error paths
    A_mfi = A
    call mfi_syswapr(A_mfi, 0, 2, info=info_mfi)
    call assert(info_mfi == -1001, "i1 = 0 not rejected by mfi_syswapr")
    call mfi_syswapr(A_mfi, 1, N+1, info=info_mfi)
    call assert(info_mfi == -1001, "i2 > n not rejected by mfi_syswapr")
    call mfi_syswapr(A_mfi, 1, 2, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_syswapr")
    call mfi_syswapr(A_mfi(1:N-1,:), 1, 2, info=info_mfi)
    call assert(info_mfi == -1001, "short a not rejected by mfi_syswapr")
    call mfi_syswapr(A_mfi, 1, 2, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001 .and. all(abs(A_mfi - A) <= tol), &
        "invalid uplo not rejected by mfi_syswapr or a modified")
    call mfi_syswapr(A(1:0,1:0), 0, 0, info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_syswapr")
    call mfi_syswapr(A_mfi, 2, 2, info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(A_mfi - A) <= tol), &
        "i1 = i2 not a no-op in mfi_syswapr")

    call mfi_force_cpu()
end subroutine
subroutine test_dsyswapr_gpu
    use f77_lapack, only: dsyswapr
    use mfi_blas
    use mfi_lapack, only: mfi_syswapr

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    real(REAL64) :: A(N,N), A_rf(N,N), A_mfi(N,N)
    real(REAL64) :: A_big(N+2,N), A_rf_big(N+2,N), A_mfi_big(N+2,N)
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

    ! Non-adjacent swap
    A_rf = A
    call dsyswapr('U', N, A_rf, N, 2, 4)
    A_mfi = A
    call mfi_syswapr(A_mfi, 2, 4, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(A_mfi - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "different results for mfi_syswapr")
    call assert(abs(A_mfi(2,2) - A(4,4)) <= tol .and. abs(A_mfi(4,4) - A(2,2)) <= tol, &
        "mfi_syswapr: diagonal not swapped")
    ! Only the stored (upper) triangle is updated
    do j = 2, N
        do i = 1, j-1
            call assert(abs(A_mfi(j,i) - A(j,i)) <= tol, &
                "mfi_syswapr: unstored triangle modified")
        end do
    end do

    ! Adjacent swap
    A_rf = A
    call dsyswapr('U', N, A_rf, N, 2, 3)
    A_mfi = A
    call mfi_syswapr(A_mfi, 2, 3, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(A_mfi - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "different results for mfi_syswapr (adjacent)")

    ! Reversed indices are normalized (LAPACK only handles i1 <= i2)
    A_rf = A
    call dsyswapr('U', N, A_rf, N, 2, 4)
    A_mfi = A
    call mfi_syswapr(A_mfi, 4, 2, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(A_mfi - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "different results for mfi_syswapr (reversed indices)")

    ! Leading dimension larger than n
    A_big = 0.0_wp
    A_big(1:N,:) = A
    A_rf_big = A_big
    call dsyswapr('U', N, A_rf_big, N+2, 2, 4)
    A_mfi_big = A_big
    call mfi_syswapr(A_mfi_big, 2, 4, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(A_mfi_big - A_rf_big) <= tol * max(1.0_wp, maxval(abs(A_rf_big)))), &
        "different results for mfi_syswapr (lda > n)")

    ! Lowercase uplo
    A_rf = A
    call dsyswapr('L', N, A_rf, N, 1, 3)
    A_mfi = A
    call mfi_syswapr(A_mfi, 1, 3, uplo='l', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(A_mfi - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "different results for mfi_syswapr (lowercase)")

    ! Lower triangle
    A_rf = A
    call dsyswapr('L', N, A_rf, N, 1, 3)
    A_mfi = A
    call mfi_syswapr(A_mfi, 1, 3, uplo='L', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(A_mfi - A_rf) <= tol * max(1.0_wp, maxval(abs(A_rf)))), &
        "different results for mfi_syswapr (lower)")

    ! Error paths
    A_mfi = A
    call mfi_syswapr(A_mfi, 0, 2, info=info_mfi)
    call assert(info_mfi == -1001, "i1 = 0 not rejected by mfi_syswapr")
    call mfi_syswapr(A_mfi, 1, N+1, info=info_mfi)
    call assert(info_mfi == -1001, "i2 > n not rejected by mfi_syswapr")
    call mfi_syswapr(A_mfi, 1, 2, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_syswapr")
    call mfi_syswapr(A_mfi(1:N-1,:), 1, 2, info=info_mfi)
    call assert(info_mfi == -1001, "short a not rejected by mfi_syswapr")
    call mfi_syswapr(A_mfi, 1, 2, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001 .and. all(abs(A_mfi - A) <= tol), &
        "invalid uplo not rejected by mfi_syswapr or a modified")
    call mfi_syswapr(A(1:0,1:0), 0, 0, info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_syswapr")
    call mfi_syswapr(A_mfi, 2, 2, info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(A_mfi - A) <= tol), &
        "i1 = i2 not a no-op in mfi_syswapr")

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


