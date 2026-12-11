  program test_stedc_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sstedc, dstedc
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
 call test_sstedc_gpu 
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
        "testing [31ms[0m mfi_stedc ([32mGPU[0m) against [31msstedc[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dstedc_gpu 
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
        "testing [32md[0m mfi_stedc ([32mGPU[0m) against [32mdstedc[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sstedc_gpu
    use mfi_blas
    use mfi_lapack, only: mfi_stedc, mfi_sstedc

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    real(REAL32) :: D(N), E(N-1), D_mfi(N), Z(N,N), ident(N,N), A(N,N)
    integer :: info, i, j

    call mfi_force_gpu()

    ! Tridiagonal Toeplitz matrix (diagonal 4, off-diagonal -1): the
    ! eigenvalues are 4 - 2*cos(k*pi/(N+1)), an independent reference.
    D = 4.0_wp
    E = -1.0_wp

    ! Eigenvalues only
    D_mfi = D
    call mfi_sstedc(D_mfi, E, info=info)
    call assert(info == 0, "mfi_sstedc failed")
    do i = 1, N
        call assert(abs(D_mfi(i) - (4.0_wp - 2.0_wp*cos(real(i, wp)*acos(-1.0_wp)/real(N+1, wp)))) &
            < sqrt(epsilon(1.0_wp)), "eigenvalue mismatch for mfi_sstedc")
    end do

    ! Eigenvectors (E was destroyed by the previous call)
    E = -1.0_wp
    Z = 0.0_wp
    do j = 1, N
        Z(j,j) = 1.0_wp
    end do
    D_mfi = D
    call mfi_sstedc(D_mfi, E, Z, info=info)
    call assert(info == 0, "mfi_sstedc failed (vectors)")
    ident = 0.0_wp
    do j = 1, N
        ident(j,j) = 1.0_wp
    end do
    call assert(all(abs(matmul(transpose(Z), Z) - ident) < sqrt(epsilon(1.0_wp))), &
        "eigenvectors are not orthonormal for mfi_sstedc")
    ! Residual: A Z = Z diag(D)
    A = 0.0_wp
    do j = 1, N
        A(j,j) = 4.0_wp
        if (j < N) then
            A(j,j+1) = -1.0_wp
            A(j+1,j) = -1.0_wp
        end if
    end do
    call assert(maxval(abs(matmul(A, Z) - Z*spread(D_mfi, 1, N))) < &
        sqrt(epsilon(1.0_wp))*maxval(abs(A)), "eigenvector residual too large for mfi_sstedc")

    ! n=0 and n=1
    block
        real(REAL32) :: D0(0), E0(0), D1(1), E1(0)
        integer :: info0
        call mfi_sstedc(D0, E0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_sstedc")
        D1 = 2.0_wp
        call mfi_sstedc(D1, E1, info=info0)
        call assert(info0 == 0 .and. abs(D1(1) - 2.0_wp) < sqrt(epsilon(1.0_wp)), &
            "n=1 results differ for mfi_sstedc")
    end block

    ! Larger case: exercises the actual divide-and-conquer path
    block
        integer, parameter :: N2 = 40
        real(REAL32) :: D2(N2), E2(N2-1), W2(N2), Z2(N2,N2)
        integer :: info2, k
        D2 = 4.0_wp
        E2 = -1.0_wp
        W2 = D2
        Z2 = 0.0_wp
        do k = 1, N2
            Z2(k,k) = 1.0_wp
        end do
        call mfi_sstedc(W2, E2, Z2, info=info2)
        call assert(info2 == 0, "mfi_sstedc failed (n=40)")
        do k = 1, N2
            call assert(abs(W2(k) - (4.0_wp - 2.0_wp*cos(real(k, wp)*acos(-1.0_wp)/real(N2+1, wp)))) &
                < 10.0_wp*sqrt(epsilon(1.0_wp)), "n=40 eigenvalue mismatch for mfi_sstedc")
        end do
    end block

    ! Short E must be rejected
    block
        real(REAL32) :: D_bad(N), E_bad(1)
        D_bad = D
        E_bad = 0.0_wp
        call mfi_sstedc(D_bad, E_bad, info=info)
        call assert(info == -1001, "short e not rejected by mfi_sstedc")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dstedc_gpu
    use mfi_blas
    use mfi_lapack, only: mfi_stedc, mfi_dstedc

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    real(REAL64) :: D(N), E(N-1), D_mfi(N), Z(N,N), ident(N,N), A(N,N)
    integer :: info, i, j

    call mfi_force_gpu()

    ! Tridiagonal Toeplitz matrix (diagonal 4, off-diagonal -1): the
    ! eigenvalues are 4 - 2*cos(k*pi/(N+1)), an independent reference.
    D = 4.0_wp
    E = -1.0_wp

    ! Eigenvalues only
    D_mfi = D
    call mfi_dstedc(D_mfi, E, info=info)
    call assert(info == 0, "mfi_dstedc failed")
    do i = 1, N
        call assert(abs(D_mfi(i) - (4.0_wp - 2.0_wp*cos(real(i, wp)*acos(-1.0_wp)/real(N+1, wp)))) &
            < sqrt(epsilon(1.0_wp)), "eigenvalue mismatch for mfi_dstedc")
    end do

    ! Eigenvectors (E was destroyed by the previous call)
    E = -1.0_wp
    Z = 0.0_wp
    do j = 1, N
        Z(j,j) = 1.0_wp
    end do
    D_mfi = D
    call mfi_dstedc(D_mfi, E, Z, info=info)
    call assert(info == 0, "mfi_dstedc failed (vectors)")
    ident = 0.0_wp
    do j = 1, N
        ident(j,j) = 1.0_wp
    end do
    call assert(all(abs(matmul(transpose(Z), Z) - ident) < sqrt(epsilon(1.0_wp))), &
        "eigenvectors are not orthonormal for mfi_dstedc")
    ! Residual: A Z = Z diag(D)
    A = 0.0_wp
    do j = 1, N
        A(j,j) = 4.0_wp
        if (j < N) then
            A(j,j+1) = -1.0_wp
            A(j+1,j) = -1.0_wp
        end if
    end do
    call assert(maxval(abs(matmul(A, Z) - Z*spread(D_mfi, 1, N))) < &
        sqrt(epsilon(1.0_wp))*maxval(abs(A)), "eigenvector residual too large for mfi_dstedc")

    ! n=0 and n=1
    block
        real(REAL64) :: D0(0), E0(0), D1(1), E1(0)
        integer :: info0
        call mfi_dstedc(D0, E0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_dstedc")
        D1 = 2.0_wp
        call mfi_dstedc(D1, E1, info=info0)
        call assert(info0 == 0 .and. abs(D1(1) - 2.0_wp) < sqrt(epsilon(1.0_wp)), &
            "n=1 results differ for mfi_dstedc")
    end block

    ! Larger case: exercises the actual divide-and-conquer path
    block
        integer, parameter :: N2 = 40
        real(REAL64) :: D2(N2), E2(N2-1), W2(N2), Z2(N2,N2)
        integer :: info2, k
        D2 = 4.0_wp
        E2 = -1.0_wp
        W2 = D2
        Z2 = 0.0_wp
        do k = 1, N2
            Z2(k,k) = 1.0_wp
        end do
        call mfi_dstedc(W2, E2, Z2, info=info2)
        call assert(info2 == 0, "mfi_dstedc failed (n=40)")
        do k = 1, N2
            call assert(abs(W2(k) - (4.0_wp - 2.0_wp*cos(real(k, wp)*acos(-1.0_wp)/real(N2+1, wp)))) &
                < 10.0_wp*sqrt(epsilon(1.0_wp)), "n=40 eigenvalue mismatch for mfi_dstedc")
        end do
    end block

    ! Short E must be rejected
    block
        real(REAL64) :: D_bad(N), E_bad(1)
        D_bad = D
        E_bad = 0.0_wp
        call mfi_dstedc(D_bad, E_bad, info=info)
        call assert(info == -1001, "short e not rejected by mfi_dstedc")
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


