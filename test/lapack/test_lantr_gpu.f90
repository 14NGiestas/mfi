  program test_lantr_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: slantr, dlantr, clantr, zlantr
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
 call test_slantr_gpu 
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
        "testing [31ms[0m mfi_lantr ([32mGPU[0m) against [31mslantr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dlantr_gpu 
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
        "testing [32md[0m mfi_lantr ([32mGPU[0m) against [32mdlantr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_clantr_gpu 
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
        "testing [34mc[0m mfi_lantr ([32mGPU[0m) against [34mclantr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zlantr_gpu 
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
        "testing [33mz[0m mfi_lantr ([32mGPU[0m) against [33mzlantr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_slantr_gpu
    use f77_lapack, only: slantr
    use mfi_blas
    use mfi_lapack, only: mfi_lantr

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    real(REAL32) :: r_rf, r_mfi, tol, work(4)
    real(REAL32) :: A(N,N)
    real(REAL32) :: R(2,4), L(4,2)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    A(1,1) = 4.0_wp; A(1,2) = 1.0_wp; A(1,3) = -2.0_wp
                     A(2,2) = 5.0_wp; A(2,3) = 1.0_wp
                                      A(3,3) = 6.0_wp

    r_rf = slantr('1', 'U', 'N', N, N, A, N, work)
    r_mfi = mfi_lantr(A)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_lantr")

    r_rf = slantr('I', 'U', 'N', N, N, A, N, work)
    r_mfi = mfi_lantr(A, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different infinity-norm for mfi_lantr")

    ! Lower triangle: populate subdiagonal entries so L is meaningfully tested.
    A(2,1) = 3.0_wp; A(3,1) = -1.0_wp; A(3,2) = 2.0_wp
    r_rf = slantr('F', 'L', 'N', N, N, A, N, work)
    r_mfi = mfi_lantr(A, uplo='L', norm='F')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower Frobenius-norm for mfi_lantr")

    r_rf = slantr('M', 'U', 'U', N, N, A, N, work)
    r_mfi = mfi_lantr(A, diag='U', norm='M')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different unit-diag max-norm for mfi_lantr")

    ! Rectangular (trapezoidal) cases: the defining lantr shape.
    R = 0.0_wp
    R(1,1) = 2.0_wp; R(1,2) = -1.0_wp; R(1,3) = 3.0_wp; R(1,4) = 0.5_wp
                     R(2,2) =  4.0_wp; R(2,3) = -2.0_wp; R(2,4) = 1.0_wp
    r_rf = slantr('1', 'U', 'N', 2, 4, R, 2, work)
    r_mfi = mfi_lantr(R, uplo='U', norm='1')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different upper-trapezoidal 1-norm for mfi_lantr")

    L = 0.0_wp
    L(1,1) =  5.0_wp
    L(2,1) = -2.0_wp; L(2,2) = 1.0_wp
    L(3,1) =  1.0_wp; L(3,2) = -3.0_wp
    L(4,1) =  0.5_wp; L(4,2) =  2.0_wp
    r_rf = slantr('I', 'L', 'N', 4, 2, L, 4, work)
    r_mfi = mfi_lantr(L, uplo='L', norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower-trapezoidal infinity-norm for mfi_lantr")

    call mfi_force_cpu()
end subroutine
subroutine test_dlantr_gpu
    use f77_lapack, only: dlantr
    use mfi_blas
    use mfi_lapack, only: mfi_lantr

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    real(REAL64) :: r_rf, r_mfi, tol, work(4)
    real(REAL64) :: A(N,N)
    real(REAL64) :: R(2,4), L(4,2)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    A(1,1) = 4.0_wp; A(1,2) = 1.0_wp; A(1,3) = -2.0_wp
                     A(2,2) = 5.0_wp; A(2,3) = 1.0_wp
                                      A(3,3) = 6.0_wp

    r_rf = dlantr('1', 'U', 'N', N, N, A, N, work)
    r_mfi = mfi_lantr(A)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_lantr")

    r_rf = dlantr('I', 'U', 'N', N, N, A, N, work)
    r_mfi = mfi_lantr(A, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different infinity-norm for mfi_lantr")

    ! Lower triangle: populate subdiagonal entries so L is meaningfully tested.
    A(2,1) = 3.0_wp; A(3,1) = -1.0_wp; A(3,2) = 2.0_wp
    r_rf = dlantr('F', 'L', 'N', N, N, A, N, work)
    r_mfi = mfi_lantr(A, uplo='L', norm='F')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower Frobenius-norm for mfi_lantr")

    r_rf = dlantr('M', 'U', 'U', N, N, A, N, work)
    r_mfi = mfi_lantr(A, diag='U', norm='M')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different unit-diag max-norm for mfi_lantr")

    ! Rectangular (trapezoidal) cases: the defining lantr shape.
    R = 0.0_wp
    R(1,1) = 2.0_wp; R(1,2) = -1.0_wp; R(1,3) = 3.0_wp; R(1,4) = 0.5_wp
                     R(2,2) =  4.0_wp; R(2,3) = -2.0_wp; R(2,4) = 1.0_wp
    r_rf = dlantr('1', 'U', 'N', 2, 4, R, 2, work)
    r_mfi = mfi_lantr(R, uplo='U', norm='1')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different upper-trapezoidal 1-norm for mfi_lantr")

    L = 0.0_wp
    L(1,1) =  5.0_wp
    L(2,1) = -2.0_wp; L(2,2) = 1.0_wp
    L(3,1) =  1.0_wp; L(3,2) = -3.0_wp
    L(4,1) =  0.5_wp; L(4,2) =  2.0_wp
    r_rf = dlantr('I', 'L', 'N', 4, 2, L, 4, work)
    r_mfi = mfi_lantr(L, uplo='L', norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower-trapezoidal infinity-norm for mfi_lantr")

    call mfi_force_cpu()
end subroutine
subroutine test_clantr_gpu
    use f77_lapack, only: clantr
    use mfi_blas
    use mfi_lapack, only: mfi_lantr

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    real(REAL32) :: r_rf, r_mfi, tol, work(4)
    complex(REAL32) :: A(N,N)
    complex(REAL32) :: R(2,4), L(4,2)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    A(1,1) = 4.0_wp; A(1,2) = 1.0_wp; A(1,3) = -2.0_wp
                     A(2,2) = 5.0_wp; A(2,3) = 1.0_wp
                                      A(3,3) = 6.0_wp
    A(1,2) = cmplx(1.0_wp, 0.5_wp, wp)
    A(2,3) = cmplx(1.0_wp, -0.25_wp, wp)

    r_rf = clantr('1', 'U', 'N', N, N, A, N, work)
    r_mfi = mfi_lantr(A)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_lantr")

    r_rf = clantr('I', 'U', 'N', N, N, A, N, work)
    r_mfi = mfi_lantr(A, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different infinity-norm for mfi_lantr")

    ! Lower triangle: populate subdiagonal entries so L is meaningfully tested.
    A(2,1) = 3.0_wp; A(3,1) = -1.0_wp; A(3,2) = 2.0_wp
    A(3,1) = cmplx(-1.0_wp, 2.0_wp, wp)
    r_rf = clantr('F', 'L', 'N', N, N, A, N, work)
    r_mfi = mfi_lantr(A, uplo='L', norm='F')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower Frobenius-norm for mfi_lantr")

    r_rf = clantr('M', 'U', 'U', N, N, A, N, work)
    r_mfi = mfi_lantr(A, diag='U', norm='M')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different unit-diag max-norm for mfi_lantr")

    ! Rectangular (trapezoidal) cases: the defining lantr shape.
    R = 0.0_wp
    R(1,1) = 2.0_wp; R(1,2) = -1.0_wp; R(1,3) = 3.0_wp; R(1,4) = 0.5_wp
                     R(2,2) =  4.0_wp; R(2,3) = -2.0_wp; R(2,4) = 1.0_wp
    R(1,3) = cmplx(3.0_wp, -1.0_wp, wp)
    r_rf = clantr('1', 'U', 'N', 2, 4, R, 2, work)
    r_mfi = mfi_lantr(R, uplo='U', norm='1')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different upper-trapezoidal 1-norm for mfi_lantr")

    L = 0.0_wp
    L(1,1) =  5.0_wp
    L(2,1) = -2.0_wp; L(2,2) = 1.0_wp
    L(3,1) =  1.0_wp; L(3,2) = -3.0_wp
    L(4,1) =  0.5_wp; L(4,2) =  2.0_wp
    L(3,1) = cmplx(1.0_wp, 0.75_wp, wp)
    r_rf = clantr('I', 'L', 'N', 4, 2, L, 4, work)
    r_mfi = mfi_lantr(L, uplo='L', norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower-trapezoidal infinity-norm for mfi_lantr")

    call mfi_force_cpu()
end subroutine
subroutine test_zlantr_gpu
    use f77_lapack, only: zlantr
    use mfi_blas
    use mfi_lapack, only: mfi_lantr

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    real(REAL64) :: r_rf, r_mfi, tol, work(4)
    complex(REAL64) :: A(N,N)
    complex(REAL64) :: R(2,4), L(4,2)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    A(1,1) = 4.0_wp; A(1,2) = 1.0_wp; A(1,3) = -2.0_wp
                     A(2,2) = 5.0_wp; A(2,3) = 1.0_wp
                                      A(3,3) = 6.0_wp
    A(1,2) = cmplx(1.0_wp, 0.5_wp, wp)
    A(2,3) = cmplx(1.0_wp, -0.25_wp, wp)

    r_rf = zlantr('1', 'U', 'N', N, N, A, N, work)
    r_mfi = mfi_lantr(A)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_lantr")

    r_rf = zlantr('I', 'U', 'N', N, N, A, N, work)
    r_mfi = mfi_lantr(A, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different infinity-norm for mfi_lantr")

    ! Lower triangle: populate subdiagonal entries so L is meaningfully tested.
    A(2,1) = 3.0_wp; A(3,1) = -1.0_wp; A(3,2) = 2.0_wp
    A(3,1) = cmplx(-1.0_wp, 2.0_wp, wp)
    r_rf = zlantr('F', 'L', 'N', N, N, A, N, work)
    r_mfi = mfi_lantr(A, uplo='L', norm='F')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower Frobenius-norm for mfi_lantr")

    r_rf = zlantr('M', 'U', 'U', N, N, A, N, work)
    r_mfi = mfi_lantr(A, diag='U', norm='M')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different unit-diag max-norm for mfi_lantr")

    ! Rectangular (trapezoidal) cases: the defining lantr shape.
    R = 0.0_wp
    R(1,1) = 2.0_wp; R(1,2) = -1.0_wp; R(1,3) = 3.0_wp; R(1,4) = 0.5_wp
                     R(2,2) =  4.0_wp; R(2,3) = -2.0_wp; R(2,4) = 1.0_wp
    R(1,3) = cmplx(3.0_wp, -1.0_wp, wp)
    r_rf = zlantr('1', 'U', 'N', 2, 4, R, 2, work)
    r_mfi = mfi_lantr(R, uplo='U', norm='1')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different upper-trapezoidal 1-norm for mfi_lantr")

    L = 0.0_wp
    L(1,1) =  5.0_wp
    L(2,1) = -2.0_wp; L(2,2) = 1.0_wp
    L(3,1) =  1.0_wp; L(3,2) = -3.0_wp
    L(4,1) =  0.5_wp; L(4,2) =  2.0_wp
    L(3,1) = cmplx(1.0_wp, 0.75_wp, wp)
    r_rf = zlantr('I', 'L', 'N', 4, 2, L, 4, work)
    r_mfi = mfi_lantr(L, uplo='L', norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower-trapezoidal infinity-norm for mfi_lantr")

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


