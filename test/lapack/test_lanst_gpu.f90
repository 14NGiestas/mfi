  program test_lanst_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: slanst, dlanst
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
 call test_slanst_gpu 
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
        "testing [31ms[0m mfi_lanst ([32mGPU[0m) against [31mslanst[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dlanst_gpu 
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
        "testing [32md[0m mfi_lanst ([32mGPU[0m) against [32mdlanst[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_slanst_gpu
    use f77_lapack, only: slanst
    use mfi_blas
    use mfi_lapack, only: mfi_lanst

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    real(REAL32) :: r_rf, r_mfi, tol
    real(REAL32) :: d(N), d0(0), d1(1)
    real(REAL32) :: e(N-1), e0(0), e1(0)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    d = [4.0_wp, 5.0_wp, 6.0_wp, 7.0_wp]
    e = [1.0_wp, -2.0_wp, 3.0_wp]

    r_rf = slanst('1', N, d, e)
    r_mfi = mfi_lanst(d, e)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_lanst")

    r_rf = slanst('I', N, d, e)
    r_mfi = mfi_lanst(d, e, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different infinity-norm for mfi_lanst")

    r_rf = slanst('F', N, d, e)
    r_mfi = mfi_lanst(d, e, norm='F')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different Frobenius-norm for mfi_lanst")

    r_rf = slanst('M', N, d, e)
    r_mfi = mfi_lanst(d, e, norm='M')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different max-norm for mfi_lanst")

    r_rf = slanst('O', N, d, e)
    r_mfi = mfi_lanst(d, e, norm='O')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different one-norm alias for mfi_lanst")

    r_rf = slanst('E', N, d, e)
    r_mfi = mfi_lanst(d, e, norm='E')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different E-norm alias for mfi_lanst")

    ! n=1
    d1 = [3.0_wp]
    r_rf = slanst('1', 1, d1, e1)
    r_mfi = mfi_lanst(d1, e1)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different n=1 1-norm for mfi_lanst")

    ! n=0
    r_rf = slanst('1', 0, d0, e0)
    r_mfi = mfi_lanst(d0, e0)
    call assert(abs(r_mfi - r_rf) <= tol, "different n=0 1-norm for mfi_lanst")

    call mfi_force_cpu()
end subroutine
subroutine test_dlanst_gpu
    use f77_lapack, only: dlanst
    use mfi_blas
    use mfi_lapack, only: mfi_lanst

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    real(REAL64) :: r_rf, r_mfi, tol
    real(REAL64) :: d(N), d0(0), d1(1)
    real(REAL64) :: e(N-1), e0(0), e1(0)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    d = [4.0_wp, 5.0_wp, 6.0_wp, 7.0_wp]
    e = [1.0_wp, -2.0_wp, 3.0_wp]

    r_rf = dlanst('1', N, d, e)
    r_mfi = mfi_lanst(d, e)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_lanst")

    r_rf = dlanst('I', N, d, e)
    r_mfi = mfi_lanst(d, e, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different infinity-norm for mfi_lanst")

    r_rf = dlanst('F', N, d, e)
    r_mfi = mfi_lanst(d, e, norm='F')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different Frobenius-norm for mfi_lanst")

    r_rf = dlanst('M', N, d, e)
    r_mfi = mfi_lanst(d, e, norm='M')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different max-norm for mfi_lanst")

    r_rf = dlanst('O', N, d, e)
    r_mfi = mfi_lanst(d, e, norm='O')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different one-norm alias for mfi_lanst")

    r_rf = dlanst('E', N, d, e)
    r_mfi = mfi_lanst(d, e, norm='E')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different E-norm alias for mfi_lanst")

    ! n=1
    d1 = [3.0_wp]
    r_rf = dlanst('1', 1, d1, e1)
    r_mfi = mfi_lanst(d1, e1)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different n=1 1-norm for mfi_lanst")

    ! n=0
    r_rf = dlanst('1', 0, d0, e0)
    r_mfi = mfi_lanst(d0, e0)
    call assert(abs(r_mfi - r_rf) <= tol, "different n=0 1-norm for mfi_lanst")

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


