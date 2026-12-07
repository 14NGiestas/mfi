  program test_ggglm_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sggglm, dggglm, cggglm, zggglm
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
 call test_sggglm_gpu 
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
        "testing [31ms[0m mfi_ggglm ([32mGPU[0m) against [31msggglm[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dggglm_gpu 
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
        "testing [32md[0m mfi_ggglm ([32mGPU[0m) against [32mdggglm[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cggglm_gpu 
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
        "testing [34mc[0m mfi_ggglm ([32mGPU[0m) against [34mcggglm[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zggglm_gpu 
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
        "testing [33mz[0m mfi_ggglm ([32mGPU[0m) against [33mzggglm[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sggglm_gpu
    use f77_lapack, only: sggglm, f77_ggglm
    use mfi_blas
    use mfi_lapack, only: mfi_ggglm, mfi_sggglm

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3, M = 2, P = 1
    real(REAL32) :: A(N,M), A_in(N,M), B(N,P), B_in(N,P)
    real(REAL32) :: D(N), D_in(N)
    real(REAL32) :: X(M), X_rf(M), Y(P), Y_rf(P)
    real(REAL32), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    A = reshape([1.0_wp, 0.0_wp, 1.0_wp, &
                 0.0_wp, 1.0_wp, 1.0_wp], [N,M])
    B = reshape([1.0_wp, 1.0_wp, 0.0_wp], [N,P])
    D = [1.0_wp, 2.0_wp, 3.0_wp]
    X = 0.0_wp
    Y = 0.0_wp

    ! Test f77 interface - workspace query and actual call
    A_in = A
    B_in = B
    D_in = D
    allocate(work(1))
    lwork = -1
    call sggglm(N, M, P, A_in, N, B_in, N, D_in, X, Y, work, lwork, info)
    call assert(info == 0, "workspace query failed for sggglm")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    B_in = B
    D_in = D
    call sggglm(N, M, P, A_in, N, B_in, N, D_in, X, Y, work, lwork, info)
    X_rf = X
    Y_rf = Y
    info_rf = info
    deallocate(work)
    call assert(info_rf == 0, "f77 sggglm failed")

    ! Test mfi interface (short form)
    A_in = A
    B_in = B
    D_in = D
    X = 0.0_wp
    Y = 0.0_wp
    call mfi_sggglm(A_in, B_in, D_in, X, Y, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X - X_rf) < sqrt(epsilon(1.0_wp))) .and. &
        all(abs(Y - Y_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_sggglm")

    ! Test mfi interface (full form)
    A_in = A
    B_in = B
    D_in = D
    X = 0.0_wp
    Y = 0.0_wp
    call mfi_ggglm(A_in, B_in, D_in, X, Y, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X - X_rf) < sqrt(epsilon(1.0_wp))) .and. &
        all(abs(Y - Y_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_ggglm")

    call mfi_force_cpu()
end subroutine
subroutine test_dggglm_gpu
    use f77_lapack, only: dggglm, f77_ggglm
    use mfi_blas
    use mfi_lapack, only: mfi_ggglm, mfi_dggglm

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3, M = 2, P = 1
    real(REAL64) :: A(N,M), A_in(N,M), B(N,P), B_in(N,P)
    real(REAL64) :: D(N), D_in(N)
    real(REAL64) :: X(M), X_rf(M), Y(P), Y_rf(P)
    real(REAL64), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    A = reshape([1.0_wp, 0.0_wp, 1.0_wp, &
                 0.0_wp, 1.0_wp, 1.0_wp], [N,M])
    B = reshape([1.0_wp, 1.0_wp, 0.0_wp], [N,P])
    D = [1.0_wp, 2.0_wp, 3.0_wp]
    X = 0.0_wp
    Y = 0.0_wp

    ! Test f77 interface - workspace query and actual call
    A_in = A
    B_in = B
    D_in = D
    allocate(work(1))
    lwork = -1
    call dggglm(N, M, P, A_in, N, B_in, N, D_in, X, Y, work, lwork, info)
    call assert(info == 0, "workspace query failed for dggglm")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    B_in = B
    D_in = D
    call dggglm(N, M, P, A_in, N, B_in, N, D_in, X, Y, work, lwork, info)
    X_rf = X
    Y_rf = Y
    info_rf = info
    deallocate(work)
    call assert(info_rf == 0, "f77 dggglm failed")

    ! Test mfi interface (short form)
    A_in = A
    B_in = B
    D_in = D
    X = 0.0_wp
    Y = 0.0_wp
    call mfi_dggglm(A_in, B_in, D_in, X, Y, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X - X_rf) < sqrt(epsilon(1.0_wp))) .and. &
        all(abs(Y - Y_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_dggglm")

    ! Test mfi interface (full form)
    A_in = A
    B_in = B
    D_in = D
    X = 0.0_wp
    Y = 0.0_wp
    call mfi_ggglm(A_in, B_in, D_in, X, Y, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X - X_rf) < sqrt(epsilon(1.0_wp))) .and. &
        all(abs(Y - Y_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_ggglm")

    call mfi_force_cpu()
end subroutine
subroutine test_cggglm_gpu
    use f77_lapack, only: cggglm, f77_ggglm
    use mfi_blas
    use mfi_lapack, only: mfi_ggglm, mfi_cggglm

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3, M = 2, P = 1
    complex(REAL32) :: A(N,M), A_in(N,M), B(N,P), B_in(N,P)
    complex(REAL32) :: D(N), D_in(N)
    complex(REAL32) :: X(M), X_rf(M), Y(P), Y_rf(P)
    complex(REAL32), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    A = reshape([1.0_wp, 0.0_wp, 1.0_wp, &
                 0.0_wp, 1.0_wp, 1.0_wp], [N,M])
    B = reshape([1.0_wp, 1.0_wp, 0.0_wp], [N,P])
    D = [1.0_wp, 2.0_wp, 3.0_wp]
    X = 0.0_wp
    Y = 0.0_wp

    ! Test f77 interface - workspace query and actual call
    A_in = A
    B_in = B
    D_in = D
    allocate(work(1))
    lwork = -1
    call cggglm(N, M, P, A_in, N, B_in, N, D_in, X, Y, work, lwork, info)
    call assert(info == 0, "workspace query failed for cggglm")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    B_in = B
    D_in = D
    call cggglm(N, M, P, A_in, N, B_in, N, D_in, X, Y, work, lwork, info)
    X_rf = X
    Y_rf = Y
    info_rf = info
    deallocate(work)
    call assert(info_rf == 0, "f77 cggglm failed")

    ! Test mfi interface (short form)
    A_in = A
    B_in = B
    D_in = D
    X = 0.0_wp
    Y = 0.0_wp
    call mfi_cggglm(A_in, B_in, D_in, X, Y, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X - X_rf) < sqrt(epsilon(1.0_wp))) .and. &
        all(abs(Y - Y_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_cggglm")

    ! Test mfi interface (full form)
    A_in = A
    B_in = B
    D_in = D
    X = 0.0_wp
    Y = 0.0_wp
    call mfi_ggglm(A_in, B_in, D_in, X, Y, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X - X_rf) < sqrt(epsilon(1.0_wp))) .and. &
        all(abs(Y - Y_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_ggglm")

    call mfi_force_cpu()
end subroutine
subroutine test_zggglm_gpu
    use f77_lapack, only: zggglm, f77_ggglm
    use mfi_blas
    use mfi_lapack, only: mfi_ggglm, mfi_zggglm

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3, M = 2, P = 1
    complex(REAL64) :: A(N,M), A_in(N,M), B(N,P), B_in(N,P)
    complex(REAL64) :: D(N), D_in(N)
    complex(REAL64) :: X(M), X_rf(M), Y(P), Y_rf(P)
    complex(REAL64), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    A = reshape([1.0_wp, 0.0_wp, 1.0_wp, &
                 0.0_wp, 1.0_wp, 1.0_wp], [N,M])
    B = reshape([1.0_wp, 1.0_wp, 0.0_wp], [N,P])
    D = [1.0_wp, 2.0_wp, 3.0_wp]
    X = 0.0_wp
    Y = 0.0_wp

    ! Test f77 interface - workspace query and actual call
    A_in = A
    B_in = B
    D_in = D
    allocate(work(1))
    lwork = -1
    call zggglm(N, M, P, A_in, N, B_in, N, D_in, X, Y, work, lwork, info)
    call assert(info == 0, "workspace query failed for zggglm")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    B_in = B
    D_in = D
    call zggglm(N, M, P, A_in, N, B_in, N, D_in, X, Y, work, lwork, info)
    X_rf = X
    Y_rf = Y
    info_rf = info
    deallocate(work)
    call assert(info_rf == 0, "f77 zggglm failed")

    ! Test mfi interface (short form)
    A_in = A
    B_in = B
    D_in = D
    X = 0.0_wp
    Y = 0.0_wp
    call mfi_zggglm(A_in, B_in, D_in, X, Y, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X - X_rf) < sqrt(epsilon(1.0_wp))) .and. &
        all(abs(Y - Y_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_zggglm")

    ! Test mfi interface (full form)
    A_in = A
    B_in = B
    D_in = D
    X = 0.0_wp
    Y = 0.0_wp
    call mfi_ggglm(A_in, B_in, D_in, X, Y, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(X - X_rf) < sqrt(epsilon(1.0_wp))) .and. &
        all(abs(Y - Y_rf) < sqrt(epsilon(1.0_wp))), &
        "different results for mfi_ggglm")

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


