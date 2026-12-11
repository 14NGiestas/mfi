  program test_pteqr_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: spteqr, dpteqr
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
 call test_spteqr_gpu 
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
        "testing [31ms[0m mfi_pteqr ([32mGPU[0m) against [31mspteqr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dpteqr_gpu 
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
        "testing [32md[0m mfi_pteqr ([32mGPU[0m) against [32mdpteqr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_spteqr_gpu
    use f77_lapack, only: spteqr
    use mfi_blas
    use mfi_lapack, only: mfi_pteqr, mfi_spteqr

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    real(REAL32) :: D(N), D_rf(N), D_mfi(N)
    real(REAL32) :: E(N-1), E_rf(N-1), E_mfi(N-1)
    real(REAL32) :: Z_rf(N,N), Z_mfi(N,N), Z_dummy(1,1)
    real(REAL32) :: A(N,N), D0(N), E0(N-1)
    real(REAL32) :: work(4*N)
    integer :: info_rf, info_mfi, i, j
    real(REAL32) :: ident(N,N)

    call mfi_force_gpu()

    ! Tridiagonal data of a positive definite matrix, distinct eigenvalues
    D = 4.0_wp
    E = -1.0_wp
    D0 = D
    E0 = E

    ! Reference: eigenvalues only
    D_rf = D
    E_rf = E
    call spteqr('N', N, D_rf, E_rf, Z_dummy, 1, work, info_rf)
    call assert(info_rf == 0, "f77 spteqr failed")

    ! MFI: eigenvalues only
    D_mfi = D
    E_mfi = E
    call mfi_spteqr(D_mfi, E_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_spteqr")
    call assert(all([(abs(D_rf(i+1) - D_rf(i)) > sqrt(epsilon(1.0_wp)), i=1,N-1)]), &
                "test eigenvalues are not distinct")

    ! Reference: eigenvectors (Z starts as identity)
    D_rf = D
    E_rf = E
    Z_rf = 0.0_wp
    do i = 1, N
        Z_rf(i,i) = 1.0_wp
    end do
    call spteqr('I', N, D_rf, E_rf, Z_rf, N, work, info_rf)
    call assert(info_rf == 0, "f77 spteqr failed (compz='I')")

    ! MFI: eigenvectors
    D_mfi = D
    E_mfi = E
    Z_mfi = 0.0_wp
    do i = 1, N
        Z_mfi(i,i) = 1.0_wp
    end do
    call mfi_pteqr(D_mfi, E_mfi, Z_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(Z_mfi - Z_rf) < sqrt(epsilon(1.0_wp))), &
                "different eigenvector results for mfi_pteqr")
    ident = 0.0_wp
    do j = 1, N
        ident(j,j) = 1.0_wp
    end do
    call assert(all(abs(matmul(transpose(Z_mfi), Z_mfi) - ident) < sqrt(epsilon(1.0_wp))), &
                "eigenvectors are not orthonormal for mfi_pteqr")
    ! Residual: A Z = Z diag(D)
    A = 0.0_wp
    do j = 1, N
        A(j,j) = D0(j)
        if (j < N) then
            A(j,j+1) = E0(j)
            A(j+1,j) = E0(j)
        end if
    end do
    call assert(maxval(abs(matmul(A, Z_mfi) - Z_mfi*spread(D_mfi, 1, N))) < &
                sqrt(epsilon(1.0_wp))*maxval(abs(A)), "eigenvector residual too large for mfi_pteqr")

    ! Non-positive-definite input reports info > 0 (same as the reference)
    block
        real(REAL32) :: Dn(N), En(N-1)
        integer :: info_n, info_n_rf
        Dn = D0
        En = E0
        Dn(1) = -1.0_wp
        call spteqr('N', N, Dn, En, Z_dummy, 1, work, info_n_rf)
        call assert(info_n_rf > 0, "reference did not flag the non-PD input")
        Dn = D0
        En = E0
        Dn(1) = -1.0_wp
        call mfi_spteqr(Dn, En, info=info_n)
        call assert(info_n == info_n_rf .and. info_n > 0, &
            "non-PD input not reported by mfi_spteqr")
    end block

    ! n=1 with and without z
    block
        real(REAL32) :: D1(1), E1(0), Z1(1,1)
        integer :: info1
        D1 = 2.0_wp
        call mfi_spteqr(D1, E1, info=info1)
        call assert(info1 == 0 .and. abs(D1(1) - 2.0_wp) < sqrt(epsilon(1.0_wp)), &
            "n=1 results differ for mfi_spteqr")
        D1 = 2.0_wp
        Z1 = 0.0_wp
        call mfi_spteqr(D1, E1, Z1, info=info1)
        call assert(info1 == 0 .and. abs(Z1(1,1) - 1.0_wp) < sqrt(epsilon(1.0_wp)), &
            "n=1 eigenvector differs for mfi_spteqr")
    end block

    ! n=0 with z(0,0) succeeds; short E and short Z must be rejected
    block
        real(REAL32) :: D0(0), E0(0), E_bad(1), Z0(0,0), Z_bad(1,1)
        integer :: info0
        E_bad = 0.0_wp
        Z_bad = 0.0_wp
        call mfi_spteqr(D0, E0, Z0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_spteqr")
        call mfi_spteqr(D_mfi, E_bad, info=info0)
        call assert(info0 == -1001, "short e not rejected by mfi_spteqr")
        call mfi_spteqr(D_mfi, E_mfi, Z_bad, info=info0)
        call assert(info0 == -1001, "short z not rejected by mfi_spteqr")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dpteqr_gpu
    use f77_lapack, only: dpteqr
    use mfi_blas
    use mfi_lapack, only: mfi_pteqr, mfi_dpteqr

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    real(REAL64) :: D(N), D_rf(N), D_mfi(N)
    real(REAL64) :: E(N-1), E_rf(N-1), E_mfi(N-1)
    real(REAL64) :: Z_rf(N,N), Z_mfi(N,N), Z_dummy(1,1)
    real(REAL64) :: A(N,N), D0(N), E0(N-1)
    real(REAL64) :: work(4*N)
    integer :: info_rf, info_mfi, i, j
    real(REAL64) :: ident(N,N)

    call mfi_force_gpu()

    ! Tridiagonal data of a positive definite matrix, distinct eigenvalues
    D = 4.0_wp
    E = -1.0_wp
    D0 = D
    E0 = E

    ! Reference: eigenvalues only
    D_rf = D
    E_rf = E
    call dpteqr('N', N, D_rf, E_rf, Z_dummy, 1, work, info_rf)
    call assert(info_rf == 0, "f77 dpteqr failed")

    ! MFI: eigenvalues only
    D_mfi = D
    E_mfi = E
    call mfi_dpteqr(D_mfi, E_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dpteqr")
    call assert(all([(abs(D_rf(i+1) - D_rf(i)) > sqrt(epsilon(1.0_wp)), i=1,N-1)]), &
                "test eigenvalues are not distinct")

    ! Reference: eigenvectors (Z starts as identity)
    D_rf = D
    E_rf = E
    Z_rf = 0.0_wp
    do i = 1, N
        Z_rf(i,i) = 1.0_wp
    end do
    call dpteqr('I', N, D_rf, E_rf, Z_rf, N, work, info_rf)
    call assert(info_rf == 0, "f77 dpteqr failed (compz='I')")

    ! MFI: eigenvectors
    D_mfi = D
    E_mfi = E
    Z_mfi = 0.0_wp
    do i = 1, N
        Z_mfi(i,i) = 1.0_wp
    end do
    call mfi_pteqr(D_mfi, E_mfi, Z_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(Z_mfi - Z_rf) < sqrt(epsilon(1.0_wp))), &
                "different eigenvector results for mfi_pteqr")
    ident = 0.0_wp
    do j = 1, N
        ident(j,j) = 1.0_wp
    end do
    call assert(all(abs(matmul(transpose(Z_mfi), Z_mfi) - ident) < sqrt(epsilon(1.0_wp))), &
                "eigenvectors are not orthonormal for mfi_pteqr")
    ! Residual: A Z = Z diag(D)
    A = 0.0_wp
    do j = 1, N
        A(j,j) = D0(j)
        if (j < N) then
            A(j,j+1) = E0(j)
            A(j+1,j) = E0(j)
        end if
    end do
    call assert(maxval(abs(matmul(A, Z_mfi) - Z_mfi*spread(D_mfi, 1, N))) < &
                sqrt(epsilon(1.0_wp))*maxval(abs(A)), "eigenvector residual too large for mfi_pteqr")

    ! Non-positive-definite input reports info > 0 (same as the reference)
    block
        real(REAL64) :: Dn(N), En(N-1)
        integer :: info_n, info_n_rf
        Dn = D0
        En = E0
        Dn(1) = -1.0_wp
        call dpteqr('N', N, Dn, En, Z_dummy, 1, work, info_n_rf)
        call assert(info_n_rf > 0, "reference did not flag the non-PD input")
        Dn = D0
        En = E0
        Dn(1) = -1.0_wp
        call mfi_dpteqr(Dn, En, info=info_n)
        call assert(info_n == info_n_rf .and. info_n > 0, &
            "non-PD input not reported by mfi_dpteqr")
    end block

    ! n=1 with and without z
    block
        real(REAL64) :: D1(1), E1(0), Z1(1,1)
        integer :: info1
        D1 = 2.0_wp
        call mfi_dpteqr(D1, E1, info=info1)
        call assert(info1 == 0 .and. abs(D1(1) - 2.0_wp) < sqrt(epsilon(1.0_wp)), &
            "n=1 results differ for mfi_dpteqr")
        D1 = 2.0_wp
        Z1 = 0.0_wp
        call mfi_dpteqr(D1, E1, Z1, info=info1)
        call assert(info1 == 0 .and. abs(Z1(1,1) - 1.0_wp) < sqrt(epsilon(1.0_wp)), &
            "n=1 eigenvector differs for mfi_dpteqr")
    end block

    ! n=0 with z(0,0) succeeds; short E and short Z must be rejected
    block
        real(REAL64) :: D0(0), E0(0), E_bad(1), Z0(0,0), Z_bad(1,1)
        integer :: info0
        E_bad = 0.0_wp
        Z_bad = 0.0_wp
        call mfi_dpteqr(D0, E0, Z0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_dpteqr")
        call mfi_dpteqr(D_mfi, E_bad, info=info0)
        call assert(info0 == -1001, "short e not rejected by mfi_dpteqr")
        call mfi_dpteqr(D_mfi, E_mfi, Z_bad, info=info0)
        call assert(info0 == -1001, "short z not rejected by mfi_dpteqr")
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


