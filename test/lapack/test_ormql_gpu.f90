  program test_ormql_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sormql, dormql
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
 call test_sormql_gpu 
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
        "testing [31ms[0m mfi_ormql ([32mGPU[0m) against [31msormql[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dormql_gpu 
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
        "testing [32md[0m mfi_ormql ([32mGPU[0m) against [32mdormql[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sormql_gpu
    use f77_lapack, only: sormql, f77_ormql, sgeqlf
    use mfi_blas
    use mfi_lapack, only: mfi_ormql, mfi_sormql

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 3, N = 2, K = 2
    real(REAL32) :: A(M,K), A_save(M,K), C(M,N), C_orig(M,N), C_rf(M,N), tau(K)
    real(REAL32), allocatable :: work(:)
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! QL-factorize an M x K matrix: A holds the reflectors, tau the scalars
    A = reshape([2.0_wp, 1.0_wp, 1.0_wp, &
                 1.0_wp, 2.0_wp, 1.0_wp], [M,K])
    allocate(work(M*N))
    call sgeqlf(M, K, A, M, tau, work, size(work), info)
    call assert(info == 0, "sgeqlf failed")
    A_save = A

    ! C matrix to multiply
    C = reshape([2.0_wp, 1.0_wp, 1.0_wp, &
                 1.0_wp, 2.0_wp, 1.0_wp], [M,N], order=[2,1])
    C_orig = C

    ! Reference call: Q from the QL factorization applied to C from the left
    C_rf = C
    call sormql('L', 'N', M, N, K, A_save, M, tau, C_rf, M, work, size(work), info_rf)
    call assert(info_rf == 0, "sormql failed")
    call assert(any(abs(C_rf - C_orig) > sqrt(epsilon(1.0_wp))), "reference transform was the identity")

    ! Test mfi interface (short form)
    C = C_orig
    call mfi_sormql(A_save, tau, C, side='L', trans='N', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(C - C_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_sormql")

    ! Test mfi interface (full form)
    C = C_orig
    call mfi_ormql(A_save, tau, C, side='L', trans='N', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(C - C_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_ormql")

    deallocate(work)
    call mfi_force_cpu()
end subroutine
subroutine test_dormql_gpu
    use f77_lapack, only: dormql, f77_ormql, dgeqlf
    use mfi_blas
    use mfi_lapack, only: mfi_ormql, mfi_dormql

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 3, N = 2, K = 2
    real(REAL64) :: A(M,K), A_save(M,K), C(M,N), C_orig(M,N), C_rf(M,N), tau(K)
    real(REAL64), allocatable :: work(:)
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! QL-factorize an M x K matrix: A holds the reflectors, tau the scalars
    A = reshape([2.0_wp, 1.0_wp, 1.0_wp, &
                 1.0_wp, 2.0_wp, 1.0_wp], [M,K])
    allocate(work(M*N))
    call dgeqlf(M, K, A, M, tau, work, size(work), info)
    call assert(info == 0, "dgeqlf failed")
    A_save = A

    ! C matrix to multiply
    C = reshape([2.0_wp, 1.0_wp, 1.0_wp, &
                 1.0_wp, 2.0_wp, 1.0_wp], [M,N], order=[2,1])
    C_orig = C

    ! Reference call: Q from the QL factorization applied to C from the left
    C_rf = C
    call dormql('L', 'N', M, N, K, A_save, M, tau, C_rf, M, work, size(work), info_rf)
    call assert(info_rf == 0, "dormql failed")
    call assert(any(abs(C_rf - C_orig) > sqrt(epsilon(1.0_wp))), "reference transform was the identity")

    ! Test mfi interface (short form)
    C = C_orig
    call mfi_dormql(A_save, tau, C, side='L', trans='N', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(C - C_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dormql")

    ! Test mfi interface (full form)
    C = C_orig
    call mfi_ormql(A_save, tau, C, side='L', trans='N', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(C - C_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_ormql")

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


