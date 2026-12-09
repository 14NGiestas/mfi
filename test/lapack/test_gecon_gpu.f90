  program test_gecon_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sgecon, dgecon, cgecon, zgecon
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
 call test_sgecon_gpu 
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
        "testing [31ms[0m mfi_gecon ([32mGPU[0m) against [31msgecon[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dgecon_gpu 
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
        "testing [32md[0m mfi_gecon ([32mGPU[0m) against [32mdgecon[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cgecon_gpu 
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
        "testing [34mc[0m mfi_gecon ([32mGPU[0m) against [34mcgecon[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zgecon_gpu 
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
        "testing [33mz[0m mfi_gecon ([32mGPU[0m) against [33mzgecon[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sgecon_gpu
    use f77_lapack, only: sgecon, f77_gecon, sgetrf
    use mfi_blas
    use mfi_lapack, only: mfi_gecon, mfi_sgecon

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    real(REAL32) :: A(N,N)
    real(REAL32) :: work(4*N)
    real(REAL32) :: anorm1, anormI, rcond_rf, rcond_mfi
    integer :: iwork(N)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! General (non-symmetric) matrix; the norms are those of the ORIGINAL A
    A = reshape([4.0_wp, 3.0_wp, 1.0_wp, &
                 2.0_wp, 5.0_wp, 3.0_wp, &
                 1.0_wp, 2.0_wp, 6.0_wp], [N,N])
    anorm1 = maxval(sum(abs(A), dim=1))   ! 1-norm
    anormI = maxval(sum(abs(A), dim=2))   ! infinity-norm

    ! gecon works on the LU factors
    block
        integer :: ipiv(N), info
        call sgetrf(N, N, A, N, ipiv, info)
        call assert(info == 0, "sgetrf failed")
    end block

    ! 1-norm: f77 reference (generic) then the MFI wrapper (generic)
    call f77_gecon('1', N, A, N, anorm1, rcond_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 sgecon failed")
    call mfi_gecon(A, anorm1, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_sgecon")

    ! Infinity-norm
    call f77_gecon('I', N, A, N, anormI, rcond_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 sgecon failed for infinity norm")
    call mfi_gecon(A, anormI, rcond_mfi, norm='I', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for infinity norm mfi_sgecon")

    ! Invalid norm is forwarded
    call mfi_gecon(A, anorm1, rcond_mfi, norm='X', info=info_mfi)
    call assert(info_mfi == -1, "invalid norm not reported by mfi_sgecon")

    ! n=0
    block
        real(REAL32) :: A0(0,0)
        integer :: info0
        call mfi_gecon(A0, 1.0_wp, rcond_mfi, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_sgecon")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dgecon_gpu
    use f77_lapack, only: dgecon, f77_gecon, dgetrf
    use mfi_blas
    use mfi_lapack, only: mfi_gecon, mfi_dgecon

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    real(REAL64) :: A(N,N)
    real(REAL64) :: work(4*N)
    real(REAL64) :: anorm1, anormI, rcond_rf, rcond_mfi
    integer :: iwork(N)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! General (non-symmetric) matrix; the norms are those of the ORIGINAL A
    A = reshape([4.0_wp, 3.0_wp, 1.0_wp, &
                 2.0_wp, 5.0_wp, 3.0_wp, &
                 1.0_wp, 2.0_wp, 6.0_wp], [N,N])
    anorm1 = maxval(sum(abs(A), dim=1))   ! 1-norm
    anormI = maxval(sum(abs(A), dim=2))   ! infinity-norm

    ! gecon works on the LU factors
    block
        integer :: ipiv(N), info
        call dgetrf(N, N, A, N, ipiv, info)
        call assert(info == 0, "dgetrf failed")
    end block

    ! 1-norm: f77 reference (generic) then the MFI wrapper (generic)
    call f77_gecon('1', N, A, N, anorm1, rcond_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 dgecon failed")
    call mfi_gecon(A, anorm1, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_dgecon")

    ! Infinity-norm
    call f77_gecon('I', N, A, N, anormI, rcond_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 dgecon failed for infinity norm")
    call mfi_gecon(A, anormI, rcond_mfi, norm='I', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for infinity norm mfi_dgecon")

    ! Invalid norm is forwarded
    call mfi_gecon(A, anorm1, rcond_mfi, norm='X', info=info_mfi)
    call assert(info_mfi == -1, "invalid norm not reported by mfi_dgecon")

    ! n=0
    block
        real(REAL64) :: A0(0,0)
        integer :: info0
        call mfi_gecon(A0, 1.0_wp, rcond_mfi, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_dgecon")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_cgecon_gpu
    use f77_lapack, only: cgecon, f77_gecon, cgetrf
    use mfi_blas
    use mfi_lapack, only: mfi_gecon, mfi_cgecon

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    complex(REAL32) :: A(N,N)
    complex(REAL32) :: work(4*N)
    real(REAL32) :: anorm1, anormI, rcond_rf, rcond_mfi
    real(REAL32) :: rwork(2*N)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! General (non-symmetric) matrix; the norms are those of the ORIGINAL A
    A = reshape([4.0_wp, 3.0_wp, 1.0_wp, &
                 2.0_wp, 5.0_wp, 3.0_wp, &
                 1.0_wp, 2.0_wp, 6.0_wp], [N,N])
    anorm1 = maxval(sum(abs(A), dim=1))   ! 1-norm
    anormI = maxval(sum(abs(A), dim=2))   ! infinity-norm

    ! gecon works on the LU factors
    block
        integer :: ipiv(N), info
        call cgetrf(N, N, A, N, ipiv, info)
        call assert(info == 0, "cgetrf failed")
    end block

    ! 1-norm: f77 reference (generic) then the MFI wrapper (generic)
    call f77_gecon('1', N, A, N, anorm1, rcond_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 cgecon failed")
    call mfi_gecon(A, anorm1, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_cgecon")

    ! Infinity-norm
    call f77_gecon('I', N, A, N, anormI, rcond_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 cgecon failed for infinity norm")
    call mfi_gecon(A, anormI, rcond_mfi, norm='I', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for infinity norm mfi_cgecon")

    ! Invalid norm is forwarded
    call mfi_gecon(A, anorm1, rcond_mfi, norm='X', info=info_mfi)
    call assert(info_mfi == -1, "invalid norm not reported by mfi_cgecon")

    ! n=0
    block
        complex(REAL32) :: A0(0,0)
        integer :: info0
        call mfi_gecon(A0, 1.0_wp, rcond_mfi, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_cgecon")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zgecon_gpu
    use f77_lapack, only: zgecon, f77_gecon, zgetrf
    use mfi_blas
    use mfi_lapack, only: mfi_gecon, mfi_zgecon

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    complex(REAL64) :: A(N,N)
    complex(REAL64) :: work(4*N)
    real(REAL64) :: anorm1, anormI, rcond_rf, rcond_mfi
    real(REAL64) :: rwork(2*N)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! General (non-symmetric) matrix; the norms are those of the ORIGINAL A
    A = reshape([4.0_wp, 3.0_wp, 1.0_wp, &
                 2.0_wp, 5.0_wp, 3.0_wp, &
                 1.0_wp, 2.0_wp, 6.0_wp], [N,N])
    anorm1 = maxval(sum(abs(A), dim=1))   ! 1-norm
    anormI = maxval(sum(abs(A), dim=2))   ! infinity-norm

    ! gecon works on the LU factors
    block
        integer :: ipiv(N), info
        call zgetrf(N, N, A, N, ipiv, info)
        call assert(info == 0, "zgetrf failed")
    end block

    ! 1-norm: f77 reference (generic) then the MFI wrapper (generic)
    call f77_gecon('1', N, A, N, anorm1, rcond_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 zgecon failed")
    call mfi_gecon(A, anorm1, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_zgecon")

    ! Infinity-norm
    call f77_gecon('I', N, A, N, anormI, rcond_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 zgecon failed for infinity norm")
    call mfi_gecon(A, anormI, rcond_mfi, norm='I', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for infinity norm mfi_zgecon")

    ! Invalid norm is forwarded
    call mfi_gecon(A, anorm1, rcond_mfi, norm='X', info=info_mfi)
    call assert(info_mfi == -1, "invalid norm not reported by mfi_zgecon")

    ! n=0
    block
        complex(REAL64) :: A0(0,0)
        integer :: info0
        call mfi_gecon(A0, 1.0_wp, rcond_mfi, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_zgecon")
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


