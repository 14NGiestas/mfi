  program test_stev_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sstev, dstev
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
 call test_sstev_gpu 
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
        "testing [31ms[0m mfi_stev ([32mGPU[0m) against [31msstev[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dstev_gpu 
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
        "testing [32md[0m mfi_stev ([32mGPU[0m) against [32mdstev[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sstev_gpu
    use f77_lapack, only: sstev, f77_stev
    use mfi_blas
    use mfi_lapack, only: mfi_stev, mfi_sstev

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    real(REAL32) :: D(N), E(N-1), W_rf(N), W_mfi(N)
    real(REAL32) :: D_in(N), E_in(N-1)
    real(REAL32) :: Z(N,N), Z_short(N,N-1)
    real(REAL32) :: E_short(1)
    real(REAL32) :: work_ref(max(1,2*N-2))
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! Symmetric tridiagonal matrix (d=4, e=-1)
    D = 4.0_wp
    E = -1.0_wp

    ! Test f77 interface
    D_in = D
    E_in = E
    call sstev('N', N, D_in, E_in, Z, 1, work_ref, info_rf)
    W_rf = D_in
    call assert(info_rf == 0, "f77 sstev failed")

    ! Test mfi interface (short form, eigenvalues only)
    D_in = D
    E_in = E
    W_mfi = 0.0_wp
    call mfi_sstev(D_in, E_in, info=info_mfi)
    W_mfi = D_in
    call assert(info_mfi == info_rf .and. all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_sstev")

    ! Test mfi interface (full form, eigenvectors)
    D_in = D
    E_in = E
    W_mfi = 0.0_wp
    Z = 0.0_wp
    call mfi_stev(D_in, E_in, jobz='V', z=Z, info=info_mfi)
    W_mfi = D_in
    call assert(info_mfi == info_rf .and. all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_stev")
    call assert(all(abs(matmul(transpose(Z), Z) - reshape([ &
        1.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, &
        0.0_wp, 1.0_wp, 0.0_wp, 0.0_wp, &
        0.0_wp, 0.0_wp, 1.0_wp, 0.0_wp, &
        0.0_wp, 0.0_wp, 0.0_wp, 1.0_wp], [N,N])) < sqrt(epsilon(1.0_wp))), &
        "eigenvectors are not orthonormal for mfi_stev")

    ! n=0 is a valid empty problem, even with z
    block
        real(REAL32) :: D_empty(0), E_empty(0), W_empty(0), Z_empty(0,0)
        integer :: info_empty
        call mfi_sstev(D_empty, E_empty, jobz='V', z=Z_empty, info=info_empty)
        call assert(info_empty == 0, "n=0 should succeed for mfi_sstev")
    end block

    ! Wrapper paths: jobz='V' without z and the short-E guard
    D_in = D
    E_in = E
    call mfi_sstev(D_in, E_in, jobz='V', info=info_mfi)
    call assert(info_mfi == -1001, "jobz='V' without z not rejected by mfi_sstev")

    Z_short = 0.0_wp
    call mfi_sstev(D_in, E_in, jobz='V', z=Z_short, info=info_mfi)
    call assert(info_mfi == -1001, "short z not rejected by mfi_sstev")

    D_in = D
    call mfi_sstev(D_in, E_short, info=info_mfi)
    call assert(info_mfi == -1001, "short e not rejected by mfi_sstev")

    call mfi_force_cpu()
end subroutine
subroutine test_dstev_gpu
    use f77_lapack, only: dstev, f77_stev
    use mfi_blas
    use mfi_lapack, only: mfi_stev, mfi_dstev

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    real(REAL64) :: D(N), E(N-1), W_rf(N), W_mfi(N)
    real(REAL64) :: D_in(N), E_in(N-1)
    real(REAL64) :: Z(N,N), Z_short(N,N-1)
    real(REAL64) :: E_short(1)
    real(REAL64) :: work_ref(max(1,2*N-2))
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ! Symmetric tridiagonal matrix (d=4, e=-1)
    D = 4.0_wp
    E = -1.0_wp

    ! Test f77 interface
    D_in = D
    E_in = E
    call dstev('N', N, D_in, E_in, Z, 1, work_ref, info_rf)
    W_rf = D_in
    call assert(info_rf == 0, "f77 dstev failed")

    ! Test mfi interface (short form, eigenvalues only)
    D_in = D
    E_in = E
    W_mfi = 0.0_wp
    call mfi_dstev(D_in, E_in, info=info_mfi)
    W_mfi = D_in
    call assert(info_mfi == info_rf .and. all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dstev")

    ! Test mfi interface (full form, eigenvectors)
    D_in = D
    E_in = E
    W_mfi = 0.0_wp
    Z = 0.0_wp
    call mfi_stev(D_in, E_in, jobz='V', z=Z, info=info_mfi)
    W_mfi = D_in
    call assert(info_mfi == info_rf .and. all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_stev")
    call assert(all(abs(matmul(transpose(Z), Z) - reshape([ &
        1.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, &
        0.0_wp, 1.0_wp, 0.0_wp, 0.0_wp, &
        0.0_wp, 0.0_wp, 1.0_wp, 0.0_wp, &
        0.0_wp, 0.0_wp, 0.0_wp, 1.0_wp], [N,N])) < sqrt(epsilon(1.0_wp))), &
        "eigenvectors are not orthonormal for mfi_stev")

    ! n=0 is a valid empty problem, even with z
    block
        real(REAL64) :: D_empty(0), E_empty(0), W_empty(0), Z_empty(0,0)
        integer :: info_empty
        call mfi_dstev(D_empty, E_empty, jobz='V', z=Z_empty, info=info_empty)
        call assert(info_empty == 0, "n=0 should succeed for mfi_dstev")
    end block

    ! Wrapper paths: jobz='V' without z and the short-E guard
    D_in = D
    E_in = E
    call mfi_dstev(D_in, E_in, jobz='V', info=info_mfi)
    call assert(info_mfi == -1001, "jobz='V' without z not rejected by mfi_dstev")

    Z_short = 0.0_wp
    call mfi_dstev(D_in, E_in, jobz='V', z=Z_short, info=info_mfi)
    call assert(info_mfi == -1001, "short z not rejected by mfi_dstev")

    D_in = D
    call mfi_dstev(D_in, E_short, info=info_mfi)
    call assert(info_mfi == -1001, "short e not rejected by mfi_dstev")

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


