  program test_steqr_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: ssteqr, dsteqr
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
 call test_ssteqr_gpu 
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
        "testing [31ms[0m mfi_steqr ([32mGPU[0m) against [31mssteqr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dsteqr_gpu 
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
        "testing [32md[0m mfi_steqr ([32mGPU[0m) against [32mdsteqr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_ssteqr_gpu
    use f77_lapack, only: ssteqr
    use mfi_blas
    use mfi_lapack, only: mfi_steqr, mfi_ssteqr

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    real(REAL32) :: D(N), D_rf(N), D_mfi(N)
    real(REAL32) :: E(N-1), E_rf(N-1), E_mfi(N-1)
    real(REAL32) :: Z(N,N), Z_rf(N,N), Z_mfi(N,N), Z_dummy(1,1)
    real(REAL32) :: work(max(1,2*N-2))
    integer :: info, info_rf, info_mfi, i, j
    real(REAL32) :: ident(N,N)

    call mfi_force_gpu()

    ! Tridiagonal data with distinct eigenvalues
    D = [1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp]
    E = 0.5_wp

    ! Reference: eigenvalues only
    D_rf = D
    E_rf = E
    call ssteqr('N', N, D_rf, E_rf, Z_dummy, 1, work, info_rf)
    call assert(info_rf == 0, "f77 ssteqr failed")

    ! MFI: eigenvalues only
    D_mfi = D
    E_mfi = E
    call mfi_ssteqr(D_mfi, E_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_ssteqr")
    call assert(all([(abs(D_rf(i+1) - D_rf(i)) > sqrt(epsilon(1.0_wp)), i=1,N-1)]), &
                "test eigenvalues are not distinct")

    ! Reference: eigenvectors (Z starts as identity)
    D_rf = D
    E_rf = E
    Z_rf = 0.0_wp
    do i = 1, N
        Z_rf(i,i) = 1.0_wp
    end do
    call ssteqr('I', N, D_rf, E_rf, Z_rf, N, work, info_rf)
    call assert(info_rf == 0, "f77 ssteqr failed (compz='I')")

    ! MFI: eigenvectors
    D_mfi = D
    E_mfi = E
    Z_mfi = 0.0_wp
    do i = 1, N
        Z_mfi(i,i) = 1.0_wp
    end do
    call mfi_steqr(D_mfi, E_mfi, Z_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(Z_mfi - Z_rf) < sqrt(epsilon(1.0_wp))), &
                "different eigenvector results for mfi_steqr")
    ident = 0.0_wp
    do j = 1, N
        ident(j,j) = 1.0_wp
    end do
    call assert(all(abs(matmul(transpose(Z_mfi), Z_mfi) - ident) < sqrt(epsilon(1.0_wp))), &
                "eigenvectors are not orthonormal for mfi_steqr")

    ! n=0 with z(0,0) succeeds; short E and short Z must be rejected
    block
        real(REAL32) :: D0(0), E0(0), E_bad(1), Z0(0,0), Z_bad(1,1)
        integer :: info0
        E_bad = 0.0_wp
        Z_bad = 0.0_wp
        call mfi_ssteqr(D0, E0, Z0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_ssteqr")
        call mfi_ssteqr(D_mfi, E_bad, info=info0)
        call assert(info0 == -1001, "short e not rejected by mfi_ssteqr")
        call mfi_ssteqr(D_mfi, E_mfi, Z_bad, info=info0)
        call assert(info0 == -1001, "short z not rejected by mfi_ssteqr")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dsteqr_gpu
    use f77_lapack, only: dsteqr
    use mfi_blas
    use mfi_lapack, only: mfi_steqr, mfi_dsteqr

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    real(REAL64) :: D(N), D_rf(N), D_mfi(N)
    real(REAL64) :: E(N-1), E_rf(N-1), E_mfi(N-1)
    real(REAL64) :: Z(N,N), Z_rf(N,N), Z_mfi(N,N), Z_dummy(1,1)
    real(REAL64) :: work(max(1,2*N-2))
    integer :: info, info_rf, info_mfi, i, j
    real(REAL64) :: ident(N,N)

    call mfi_force_gpu()

    ! Tridiagonal data with distinct eigenvalues
    D = [1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp]
    E = 0.5_wp

    ! Reference: eigenvalues only
    D_rf = D
    E_rf = E
    call dsteqr('N', N, D_rf, E_rf, Z_dummy, 1, work, info_rf)
    call assert(info_rf == 0, "f77 dsteqr failed")

    ! MFI: eigenvalues only
    D_mfi = D
    E_mfi = E
    call mfi_dsteqr(D_mfi, E_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dsteqr")
    call assert(all([(abs(D_rf(i+1) - D_rf(i)) > sqrt(epsilon(1.0_wp)), i=1,N-1)]), &
                "test eigenvalues are not distinct")

    ! Reference: eigenvectors (Z starts as identity)
    D_rf = D
    E_rf = E
    Z_rf = 0.0_wp
    do i = 1, N
        Z_rf(i,i) = 1.0_wp
    end do
    call dsteqr('I', N, D_rf, E_rf, Z_rf, N, work, info_rf)
    call assert(info_rf == 0, "f77 dsteqr failed (compz='I')")

    ! MFI: eigenvectors
    D_mfi = D
    E_mfi = E
    Z_mfi = 0.0_wp
    do i = 1, N
        Z_mfi(i,i) = 1.0_wp
    end do
    call mfi_steqr(D_mfi, E_mfi, Z_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(Z_mfi - Z_rf) < sqrt(epsilon(1.0_wp))), &
                "different eigenvector results for mfi_steqr")
    ident = 0.0_wp
    do j = 1, N
        ident(j,j) = 1.0_wp
    end do
    call assert(all(abs(matmul(transpose(Z_mfi), Z_mfi) - ident) < sqrt(epsilon(1.0_wp))), &
                "eigenvectors are not orthonormal for mfi_steqr")

    ! n=0 with z(0,0) succeeds; short E and short Z must be rejected
    block
        real(REAL64) :: D0(0), E0(0), E_bad(1), Z0(0,0), Z_bad(1,1)
        integer :: info0
        E_bad = 0.0_wp
        Z_bad = 0.0_wp
        call mfi_dsteqr(D0, E0, Z0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_dsteqr")
        call mfi_dsteqr(D_mfi, E_bad, info=info0)
        call assert(info0 == -1001, "short e not rejected by mfi_dsteqr")
        call mfi_dsteqr(D_mfi, E_mfi, Z_bad, info=info0)
        call assert(info0 == -1001, "short z not rejected by mfi_dsteqr")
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


