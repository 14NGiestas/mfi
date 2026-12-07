  program test_gglse_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sgglse, dgglse, cgglse, zgglse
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
 call test_sgglse_gpu 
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
        "testing [31ms[0m mfi_gglse ([32mGPU[0m) against [31msgglse[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dgglse_gpu 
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
        "testing [32md[0m mfi_gglse ([32mGPU[0m) against [32mdgglse[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cgglse_gpu 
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
        "testing [34mc[0m mfi_gglse ([32mGPU[0m) against [34mcgglse[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zgglse_gpu 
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
        "testing [33mz[0m mfi_gglse ([32mGPU[0m) against [33mzgglse[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sgglse_gpu
    use f77_lapack, only: sgglse, f77_gglse
    use mfi_blas
    use mfi_lapack, only: mfi_gglse, mfi_sgglse

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 4, N = 2, P = 2
    real(REAL32) :: A(M,N), A_in(M,N), B(P,N), B_in(P,N)
    real(REAL32) :: C(M), C_in(M), D(P), D_in(P)
    real(REAL32) :: X(N), X_rf(N)
    real(REAL32), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    A = reshape([1.0_wp, 0.0_wp, 1.0_wp, 0.0_wp, &
                 0.0_wp, 1.0_wp, 1.0_wp, 1.0_wp], [M,N])
    B = reshape([1.0_wp, 1.0_wp, &
                 1.0_wp, -1.0_wp], [P,N])
    C = [1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp]
    D = [0.0_wp, 1.0_wp]
    X = 0.0_wp

    ! Test f77 interface - workspace query and actual call
    A_in = A
    B_in = B
    C_in = C
    D_in = D
    allocate(work(1))
    lwork = -1
    call sgglse(M, N, P, A_in, M, B_in, P, C_in, D_in, X, work, lwork, info)
    call assert(info == 0, "workspace query failed for sgglse")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    B_in = B
    C_in = C
    D_in = D
    call sgglse(M, N, P, A_in, M, B_in, P, C_in, D_in, X, work, lwork, info)
    X_rf = X
    info_rf = info
    deallocate(work)
    call assert(info_rf == 0, "f77 sgglse failed")

    ! Test mfi interface (short form)
    A_in = A
    B_in = B
    C_in = C
    D_in = D
    X = 0.0_wp
    call mfi_sgglse(A_in, B_in, C_in, D_in, X, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(X - X_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_sgglse")

    ! Test mfi interface (full form)
    A_in = A
    B_in = B
    C_in = C
    D_in = D
    X = 0.0_wp
    call mfi_gglse(A_in, B_in, C_in, D_in, X, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(X - X_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_gglse")

    call mfi_force_cpu()
end subroutine
subroutine test_dgglse_gpu
    use f77_lapack, only: dgglse, f77_gglse
    use mfi_blas
    use mfi_lapack, only: mfi_gglse, mfi_dgglse

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 4, N = 2, P = 2
    real(REAL64) :: A(M,N), A_in(M,N), B(P,N), B_in(P,N)
    real(REAL64) :: C(M), C_in(M), D(P), D_in(P)
    real(REAL64) :: X(N), X_rf(N)
    real(REAL64), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    A = reshape([1.0_wp, 0.0_wp, 1.0_wp, 0.0_wp, &
                 0.0_wp, 1.0_wp, 1.0_wp, 1.0_wp], [M,N])
    B = reshape([1.0_wp, 1.0_wp, &
                 1.0_wp, -1.0_wp], [P,N])
    C = [1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp]
    D = [0.0_wp, 1.0_wp]
    X = 0.0_wp

    ! Test f77 interface - workspace query and actual call
    A_in = A
    B_in = B
    C_in = C
    D_in = D
    allocate(work(1))
    lwork = -1
    call dgglse(M, N, P, A_in, M, B_in, P, C_in, D_in, X, work, lwork, info)
    call assert(info == 0, "workspace query failed for dgglse")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    B_in = B
    C_in = C
    D_in = D
    call dgglse(M, N, P, A_in, M, B_in, P, C_in, D_in, X, work, lwork, info)
    X_rf = X
    info_rf = info
    deallocate(work)
    call assert(info_rf == 0, "f77 dgglse failed")

    ! Test mfi interface (short form)
    A_in = A
    B_in = B
    C_in = C
    D_in = D
    X = 0.0_wp
    call mfi_dgglse(A_in, B_in, C_in, D_in, X, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(X - X_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dgglse")

    ! Test mfi interface (full form)
    A_in = A
    B_in = B
    C_in = C
    D_in = D
    X = 0.0_wp
    call mfi_gglse(A_in, B_in, C_in, D_in, X, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(X - X_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_gglse")

    call mfi_force_cpu()
end subroutine
subroutine test_cgglse_gpu
    use f77_lapack, only: cgglse, f77_gglse
    use mfi_blas
    use mfi_lapack, only: mfi_gglse, mfi_cgglse

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 4, N = 2, P = 2
    complex(REAL32) :: A(M,N), A_in(M,N), B(P,N), B_in(P,N)
    complex(REAL32) :: C(M), C_in(M), D(P), D_in(P)
    complex(REAL32) :: X(N), X_rf(N)
    complex(REAL32), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    A = reshape([1.0_wp, 0.0_wp, 1.0_wp, 0.0_wp, &
                 0.0_wp, 1.0_wp, 1.0_wp, 1.0_wp], [M,N])
    B = reshape([1.0_wp, 1.0_wp, &
                 1.0_wp, -1.0_wp], [P,N])
    C = [1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp]
    D = [0.0_wp, 1.0_wp]
    X = 0.0_wp

    ! Test f77 interface - workspace query and actual call
    A_in = A
    B_in = B
    C_in = C
    D_in = D
    allocate(work(1))
    lwork = -1
    call cgglse(M, N, P, A_in, M, B_in, P, C_in, D_in, X, work, lwork, info)
    call assert(info == 0, "workspace query failed for cgglse")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    B_in = B
    C_in = C
    D_in = D
    call cgglse(M, N, P, A_in, M, B_in, P, C_in, D_in, X, work, lwork, info)
    X_rf = X
    info_rf = info
    deallocate(work)
    call assert(info_rf == 0, "f77 cgglse failed")

    ! Test mfi interface (short form)
    A_in = A
    B_in = B
    C_in = C
    D_in = D
    X = 0.0_wp
    call mfi_cgglse(A_in, B_in, C_in, D_in, X, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(X - X_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_cgglse")

    ! Test mfi interface (full form)
    A_in = A
    B_in = B
    C_in = C
    D_in = D
    X = 0.0_wp
    call mfi_gglse(A_in, B_in, C_in, D_in, X, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(X - X_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_gglse")

    call mfi_force_cpu()
end subroutine
subroutine test_zgglse_gpu
    use f77_lapack, only: zgglse, f77_gglse
    use mfi_blas
    use mfi_lapack, only: mfi_gglse, mfi_zgglse

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 4, N = 2, P = 2
    complex(REAL64) :: A(M,N), A_in(M,N), B(P,N), B_in(P,N)
    complex(REAL64) :: C(M), C_in(M), D(P), D_in(P)
    complex(REAL64) :: X(N), X_rf(N)
    complex(REAL64), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    A = reshape([1.0_wp, 0.0_wp, 1.0_wp, 0.0_wp, &
                 0.0_wp, 1.0_wp, 1.0_wp, 1.0_wp], [M,N])
    B = reshape([1.0_wp, 1.0_wp, &
                 1.0_wp, -1.0_wp], [P,N])
    C = [1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp]
    D = [0.0_wp, 1.0_wp]
    X = 0.0_wp

    ! Test f77 interface - workspace query and actual call
    A_in = A
    B_in = B
    C_in = C
    D_in = D
    allocate(work(1))
    lwork = -1
    call zgglse(M, N, P, A_in, M, B_in, P, C_in, D_in, X, work, lwork, info)
    call assert(info == 0, "workspace query failed for zgglse")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    B_in = B
    C_in = C
    D_in = D
    call zgglse(M, N, P, A_in, M, B_in, P, C_in, D_in, X, work, lwork, info)
    X_rf = X
    info_rf = info
    deallocate(work)
    call assert(info_rf == 0, "f77 zgglse failed")

    ! Test mfi interface (short form)
    A_in = A
    B_in = B
    C_in = C
    D_in = D
    X = 0.0_wp
    call mfi_zgglse(A_in, B_in, C_in, D_in, X, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(X - X_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_zgglse")

    ! Test mfi interface (full form)
    A_in = A
    B_in = B
    C_in = C
    D_in = D
    X = 0.0_wp
    call mfi_gglse(A_in, B_in, C_in, D_in, X, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(X - X_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_gglse")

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


