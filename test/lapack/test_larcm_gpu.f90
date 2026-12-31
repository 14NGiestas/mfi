  program test_larcm_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: clarcm, zlarcm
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
 call test_clarcm_gpu 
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
        "testing [34mc[0m mfi_larcm ([32mGPU[0m) against [34mclarcm[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zlarcm_gpu 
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
        "testing [33mz[0m mfi_larcm ([32mGPU[0m) against [33mzlarcm[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_clarcm_gpu
    use f77_lapack, only: clarcm
    use mfi_lapack, only: mfi_larcm

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 2, N = 3
    real(wp) :: a(M,M), rwork(2*M*N)
    complex(REAL32) :: b(M,N), c(M,N), c_rf(M,N), c_mfi(M,N)

    a = 0.0_wp
    a(1,1)=1.0_wp; a(1,2)=2.0_wp
    a(2,1)=-1.0_wp; a(2,2)=0.5_wp
    b = 0.0_wp
    b(1,1)=cmplx(1.0_wp,2.0_wp,wp); b(1,2)=cmplx(3.0_wp,-1.0_wp,wp); b(1,3)=cmplx(0.5_wp,0.5_wp,wp)
    b(2,1)=cmplx(-1.0_wp,1.0_wp,wp); b(2,2)=cmplx(2.0_wp,0.0_wp,wp); b(2,3)=cmplx(1.0_wp,-2.0_wp,wp)

    c_rf = 0.0_wp; c_mfi = 0.0_wp
    call clarcm(M, N, a, M, b, M, c_rf, M, rwork)
    call mfi_larcm(a, b, c_mfi)

    call assert(all(abs(c_mfi-c_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp,abs(c_rf))), "different result for mfi_larcm")

    block
        real(wp) :: a0(0,0)
        complex(REAL32) :: b0(0,2), c0(0,2)
        call mfi_larcm(a0, b0, c0)
    end block

    block
        real(wp) :: a2(2,2)
        complex(REAL32) :: b2(2,0), c2(2,0)
        a2 = 0.0_wp
        call mfi_larcm(a2, b2, c2)
    end block
end subroutine
subroutine test_zlarcm_gpu
    use f77_lapack, only: zlarcm
    use mfi_lapack, only: mfi_larcm

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 2, N = 3
    real(wp) :: a(M,M), rwork(2*M*N)
    complex(REAL64) :: b(M,N), c(M,N), c_rf(M,N), c_mfi(M,N)

    a = 0.0_wp
    a(1,1)=1.0_wp; a(1,2)=2.0_wp
    a(2,1)=-1.0_wp; a(2,2)=0.5_wp
    b = 0.0_wp
    b(1,1)=cmplx(1.0_wp,2.0_wp,wp); b(1,2)=cmplx(3.0_wp,-1.0_wp,wp); b(1,3)=cmplx(0.5_wp,0.5_wp,wp)
    b(2,1)=cmplx(-1.0_wp,1.0_wp,wp); b(2,2)=cmplx(2.0_wp,0.0_wp,wp); b(2,3)=cmplx(1.0_wp,-2.0_wp,wp)

    c_rf = 0.0_wp; c_mfi = 0.0_wp
    call zlarcm(M, N, a, M, b, M, c_rf, M, rwork)
    call mfi_larcm(a, b, c_mfi)

    call assert(all(abs(c_mfi-c_rf) <= 100*epsilon(1.0_wp)*max(1.0_wp,abs(c_rf))), "different result for mfi_larcm")

    block
        real(wp) :: a0(0,0)
        complex(REAL64) :: b0(0,2), c0(0,2)
        call mfi_larcm(a0, b0, c0)
    end block

    block
        real(wp) :: a2(2,2)
        complex(REAL64) :: b2(2,0), c2(2,0)
        a2 = 0.0_wp
        call mfi_larcm(a2, b2, c2)
    end block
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


