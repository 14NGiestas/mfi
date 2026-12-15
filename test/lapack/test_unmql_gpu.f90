  program test_unmql_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: cunmql, zunmql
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
 call test_cunmql_gpu 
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
        "testing [34mc[0m mfi_unmql ([32mGPU[0m) against [34mcunmql[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zunmql_gpu 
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
        "testing [33mz[0m mfi_unmql ([32mGPU[0m) against [33mzunmql[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_cunmql_gpu
    use f77_lapack, only: cunmql, f77_unmql, cgeqlf
    use mfi_blas
    use mfi_lapack, only: mfi_unmql, mfi_cunmql

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 3, N = 2, K = 2
    complex(REAL32) :: A(M,K), A_save(M,K), C(M,N), C_orig(M,N), C_rf(M,N), tau(K)
    complex(REAL32), allocatable :: work(:)
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! QL-factorize an M x K matrix: A holds the reflectors, tau the scalars
    A = reshape([cmplx(2.0_wp, 0.5_wp), cmplx(1.0_wp, -0.3_wp), cmplx(1.0_wp, 0.2_wp), &
                 cmplx(1.0_wp, -0.2_wp), cmplx(2.0_wp, 0.1_wp), cmplx(1.0_wp, -0.1_wp)], [M,K])
    allocate(work(M*N))
    call cgeqlf(M, K, A, M, tau, work, size(work), info)
    call assert(info == 0, "cgeqlf failed")
    A_save = A

    ! C matrix to multiply
    C = reshape([cmplx(2.0_wp, 0.1_wp), cmplx(1.0_wp, -0.1_wp), cmplx(1.0_wp, 0.2_wp), &
                 cmplx(1.0_wp, -0.1_wp), cmplx(2.0_wp, 0.3_wp), cmplx(1.0_wp, -0.2_wp)], [M,N], order=[2,1])
    C_orig = C

    ! Reference call: Q from the QL factorization applied to C from the left
    C_rf = C
    call cunmql('L', 'N', M, N, K, A_save, M, tau, C_rf, M, work, size(work), info_rf)
    call assert(info_rf == 0, "cunmql failed")
    call assert(any(abs(C_rf - C_orig) > sqrt(epsilon(1.0_wp))), "reference transform was the identity")

    ! Test mfi interface (short form)
    C = C_orig
    call mfi_cunmql(A_save, tau, C, side='L', trans='N', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(C - C_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_cunmql")

    ! Test mfi interface (full form)
    C = C_orig
    call mfi_unmql(A_save, tau, C, side='L', trans='N', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(C - C_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_unmql")

    deallocate(work)
    call mfi_force_cpu()
end subroutine
subroutine test_zunmql_gpu
    use f77_lapack, only: zunmql, f77_unmql, zgeqlf
    use mfi_blas
    use mfi_lapack, only: mfi_unmql, mfi_zunmql

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 3, N = 2, K = 2
    complex(REAL64) :: A(M,K), A_save(M,K), C(M,N), C_orig(M,N), C_rf(M,N), tau(K)
    complex(REAL64), allocatable :: work(:)
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! QL-factorize an M x K matrix: A holds the reflectors, tau the scalars
    A = reshape([cmplx(2.0_wp, 0.5_wp), cmplx(1.0_wp, -0.3_wp), cmplx(1.0_wp, 0.2_wp), &
                 cmplx(1.0_wp, -0.2_wp), cmplx(2.0_wp, 0.1_wp), cmplx(1.0_wp, -0.1_wp)], [M,K])
    allocate(work(M*N))
    call zgeqlf(M, K, A, M, tau, work, size(work), info)
    call assert(info == 0, "zgeqlf failed")
    A_save = A

    ! C matrix to multiply
    C = reshape([cmplx(2.0_wp, 0.1_wp), cmplx(1.0_wp, -0.1_wp), cmplx(1.0_wp, 0.2_wp), &
                 cmplx(1.0_wp, -0.1_wp), cmplx(2.0_wp, 0.3_wp), cmplx(1.0_wp, -0.2_wp)], [M,N], order=[2,1])
    C_orig = C

    ! Reference call: Q from the QL factorization applied to C from the left
    C_rf = C
    call zunmql('L', 'N', M, N, K, A_save, M, tau, C_rf, M, work, size(work), info_rf)
    call assert(info_rf == 0, "zunmql failed")
    call assert(any(abs(C_rf - C_orig) > sqrt(epsilon(1.0_wp))), "reference transform was the identity")

    ! Test mfi interface (short form)
    C = C_orig
    call mfi_zunmql(A_save, tau, C, side='L', trans='N', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(C - C_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_zunmql")

    ! Test mfi interface (full form)
    C = C_orig
    call mfi_unmql(A_save, tau, C, side='L', trans='N', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(C - C_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_unmql")

    deallocate(work)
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


