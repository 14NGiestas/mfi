  program test_ormlq_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sormlq, dormlq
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
 call test_sormlq_gpu 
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
        "testing [31ms[0m mfi_ormlq ([32mGPU[0m) against [31msormlq[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dormlq_gpu 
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
        "testing [32md[0m mfi_ormlq ([32mGPU[0m) against [32mdormlq[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sormlq_gpu
    use f77_lapack, only: sormlq, f77_ormlq, sgelqf
    use mfi_blas
    use mfi_lapack, only: mfi_ormlq, mfi_sormlq

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 3, N = 2, K = 2
    real(REAL32) :: A(K,M), A_save(K,M), C(M,N), C_orig(M,N), C_rf(M,N), tau(K)
    real(REAL32), allocatable :: work(:)
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! LQ-factorize a K x M matrix: A holds the reflectors, tau the scalars
    A = reshape([2.0_wp, 1.0_wp, 1.0_wp, &
                 1.0_wp, 2.0_wp, 1.0_wp], [K,M])
    allocate(work(M*N))
    call sgelqf(K, M, A, K, tau, work, size(work), info)
    call assert(info == 0, "sgelqf failed")
    A_save = A

    ! C matrix to multiply
    C = reshape([2.0_wp, 1.0_wp, 1.0_wp, &
                 1.0_wp, 2.0_wp, 1.0_wp], [M,N], order=[2,1])
    C_orig = C

    ! Reference call: Q from the LQ factorization applied to C from the left
    C_rf = C
    call sormlq('L', 'N', M, N, K, A_save, K, tau, C_rf, M, work, size(work), info_rf)
    call assert(info_rf == 0, "sormlq failed")
    call assert(any(abs(C_rf - C_orig) > sqrt(epsilon(1.0_wp))), "reference transform was the identity")

    ! Test mfi interface (short form)
    C = C_orig
    call mfi_sormlq(A_save, tau, C, side='L', trans='N', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(C - C_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_sormlq")

    ! Test mfi interface (full form)
    C = C_orig
    call mfi_ormlq(A_save, tau, C, side='L', trans='N', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(C - C_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_ormlq")

    deallocate(work)
    call mfi_force_cpu()
end subroutine
subroutine test_dormlq_gpu
    use f77_lapack, only: dormlq, f77_ormlq, dgelqf
    use mfi_blas
    use mfi_lapack, only: mfi_ormlq, mfi_dormlq

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 3, N = 2, K = 2
    real(REAL64) :: A(K,M), A_save(K,M), C(M,N), C_orig(M,N), C_rf(M,N), tau(K)
    real(REAL64), allocatable :: work(:)
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! LQ-factorize a K x M matrix: A holds the reflectors, tau the scalars
    A = reshape([2.0_wp, 1.0_wp, 1.0_wp, &
                 1.0_wp, 2.0_wp, 1.0_wp], [K,M])
    allocate(work(M*N))
    call dgelqf(K, M, A, K, tau, work, size(work), info)
    call assert(info == 0, "dgelqf failed")
    A_save = A

    ! C matrix to multiply
    C = reshape([2.0_wp, 1.0_wp, 1.0_wp, &
                 1.0_wp, 2.0_wp, 1.0_wp], [M,N], order=[2,1])
    C_orig = C

    ! Reference call: Q from the LQ factorization applied to C from the left
    C_rf = C
    call dormlq('L', 'N', M, N, K, A_save, K, tau, C_rf, M, work, size(work), info_rf)
    call assert(info_rf == 0, "dormlq failed")
    call assert(any(abs(C_rf - C_orig) > sqrt(epsilon(1.0_wp))), "reference transform was the identity")

    ! Test mfi interface (short form)
    C = C_orig
    call mfi_dormlq(A_save, tau, C, side='L', trans='N', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(C - C_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dormlq")

    ! Test mfi interface (full form)
    C = C_orig
    call mfi_ormlq(A_save, tau, C, side='L', trans='N', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(C - C_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_ormlq")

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


