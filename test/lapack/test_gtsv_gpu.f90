  program test_gtsv_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sgtsv, dgtsv, cgtsv, zgtsv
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
 call test_sgtsv_gpu 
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
        "testing [31ms[0m mfi_gtsv ([32mGPU[0m) against [31msgtsv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dgtsv_gpu 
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
        "testing [32md[0m mfi_gtsv ([32mGPU[0m) against [32mdgtsv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cgtsv_gpu 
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
        "testing [34mc[0m mfi_gtsv ([32mGPU[0m) against [34mcgtsv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zgtsv_gpu 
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
        "testing [33mz[0m mfi_gtsv ([32mGPU[0m) against [33mzgtsv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sgtsv_gpu
    use f77_lapack, only: sgtsv, f77_gtsv
    use mfi_blas
    use mfi_lapack, only: mfi_gtsv, mfi_sgtsv

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2
    real(REAL32) :: DL(N-1), D(N), DU(N-1), B(N,NRHS), B_rf(N,NRHS)
    real(REAL32) :: DL_in(N-1), D_in(N), DU_in(N-1), B_in(N,NRHS)
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! Tridiagonal matrix (-1, 4, -1) and two right-hand sides
    DL = -1.0_wp
    D = 4.0_wp
    DU = -1.0_wp
    B = reshape([1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp, &
                -1.0_wp, 0.5_wp, 2.0_wp, 1.0_wp], [N,NRHS])

    ! Test f77 interface
    DL_in = DL
    D_in = D
    DU_in = DU
    B_in = B
    call sgtsv(N, NRHS, DL_in, D_in, DU_in, B_in, N, info_rf)
    B_rf = B_in
    call assert(info_rf == 0, "f77 sgtsv failed")

    ! Test mfi interface (short form)
    DL_in = DL
    D_in = D
    DU_in = DU
    B_in = B
    call mfi_sgtsv(DL_in, D_in, DU_in, B_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_sgtsv")

    ! Test mfi interface (full form)
    DL_in = DL
    D_in = D
    DU_in = DU
    B_in = B
    call mfi_gtsv(DL_in, D_in, DU_in, B_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_gtsv")

    call mfi_force_cpu()
end subroutine
subroutine test_dgtsv_gpu
    use f77_lapack, only: dgtsv, f77_gtsv
    use mfi_blas
    use mfi_lapack, only: mfi_gtsv, mfi_dgtsv

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2
    real(REAL64) :: DL(N-1), D(N), DU(N-1), B(N,NRHS), B_rf(N,NRHS)
    real(REAL64) :: DL_in(N-1), D_in(N), DU_in(N-1), B_in(N,NRHS)
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! Tridiagonal matrix (-1, 4, -1) and two right-hand sides
    DL = -1.0_wp
    D = 4.0_wp
    DU = -1.0_wp
    B = reshape([1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp, &
                -1.0_wp, 0.5_wp, 2.0_wp, 1.0_wp], [N,NRHS])

    ! Test f77 interface
    DL_in = DL
    D_in = D
    DU_in = DU
    B_in = B
    call dgtsv(N, NRHS, DL_in, D_in, DU_in, B_in, N, info_rf)
    B_rf = B_in
    call assert(info_rf == 0, "f77 dgtsv failed")

    ! Test mfi interface (short form)
    DL_in = DL
    D_in = D
    DU_in = DU
    B_in = B
    call mfi_dgtsv(DL_in, D_in, DU_in, B_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dgtsv")

    ! Test mfi interface (full form)
    DL_in = DL
    D_in = D
    DU_in = DU
    B_in = B
    call mfi_gtsv(DL_in, D_in, DU_in, B_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_gtsv")

    call mfi_force_cpu()
end subroutine
subroutine test_cgtsv_gpu
    use f77_lapack, only: cgtsv, f77_gtsv
    use mfi_blas
    use mfi_lapack, only: mfi_gtsv, mfi_cgtsv

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2
    complex(REAL32) :: DL(N-1), D(N), DU(N-1), B(N,NRHS), B_rf(N,NRHS)
    complex(REAL32) :: DL_in(N-1), D_in(N), DU_in(N-1), B_in(N,NRHS)
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! Tridiagonal matrix (-1, 4, -1) and two right-hand sides
    DL = -1.0_wp
    D = 4.0_wp
    DU = -1.0_wp
    B = reshape([1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp, &
                -1.0_wp, 0.5_wp, 2.0_wp, 1.0_wp], [N,NRHS])

    ! Test f77 interface
    DL_in = DL
    D_in = D
    DU_in = DU
    B_in = B
    call cgtsv(N, NRHS, DL_in, D_in, DU_in, B_in, N, info_rf)
    B_rf = B_in
    call assert(info_rf == 0, "f77 cgtsv failed")

    ! Test mfi interface (short form)
    DL_in = DL
    D_in = D
    DU_in = DU
    B_in = B
    call mfi_cgtsv(DL_in, D_in, DU_in, B_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_cgtsv")

    ! Test mfi interface (full form)
    DL_in = DL
    D_in = D
    DU_in = DU
    B_in = B
    call mfi_gtsv(DL_in, D_in, DU_in, B_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_gtsv")

    call mfi_force_cpu()
end subroutine
subroutine test_zgtsv_gpu
    use f77_lapack, only: zgtsv, f77_gtsv
    use mfi_blas
    use mfi_lapack, only: mfi_gtsv, mfi_zgtsv

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2
    complex(REAL64) :: DL(N-1), D(N), DU(N-1), B(N,NRHS), B_rf(N,NRHS)
    complex(REAL64) :: DL_in(N-1), D_in(N), DU_in(N-1), B_in(N,NRHS)
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! Tridiagonal matrix (-1, 4, -1) and two right-hand sides
    DL = -1.0_wp
    D = 4.0_wp
    DU = -1.0_wp
    B = reshape([1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp, &
                -1.0_wp, 0.5_wp, 2.0_wp, 1.0_wp], [N,NRHS])

    ! Test f77 interface
    DL_in = DL
    D_in = D
    DU_in = DU
    B_in = B
    call zgtsv(N, NRHS, DL_in, D_in, DU_in, B_in, N, info_rf)
    B_rf = B_in
    call assert(info_rf == 0, "f77 zgtsv failed")

    ! Test mfi interface (short form)
    DL_in = DL
    D_in = D
    DU_in = DU
    B_in = B
    call mfi_zgtsv(DL_in, D_in, DU_in, B_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_zgtsv")

    ! Test mfi interface (full form)
    DL_in = DL
    D_in = D
    DU_in = DU
    B_in = B
    call mfi_gtsv(DL_in, D_in, DU_in, B_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_gtsv")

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


