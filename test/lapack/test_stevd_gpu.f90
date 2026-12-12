  program test_stevd_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sstevd, dstevd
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
 call test_sstevd_gpu 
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
        "testing [31ms[0m mfi_stevd ([32mGPU[0m) against [31msstevd[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dstevd_gpu 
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
        "testing [32md[0m mfi_stevd ([32mGPU[0m) against [32mdstevd[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sstevd_gpu
    use mfi_blas
    use mfi_lapack, only: mfi_stevd, mfi_sstevd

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
    call mfi_sstevd(D_mfi, E, info=info)
    call assert(info == 0, "mfi_sstevd failed")
    do i = 1, N
        call assert(abs(D_mfi(i) - (4.0_wp - 2.0_wp*cos(real(i, wp)*acos(-1.0_wp)/real(N+1, wp)))) &
            < sqrt(epsilon(1.0_wp)), "eigenvalue mismatch for mfi_sstevd")
    end do

    ! Eigenvectors (E was destroyed by the previous call; Z is intent(out))
    E = -1.0_wp
    D_mfi = D
    call mfi_stevd(D_mfi, E, Z, info=info)
    call assert(info == 0, "mfi_sstevd failed (vectors)")
    ident = 0.0_wp
    do j = 1, N
        ident(j,j) = 1.0_wp
    end do
    call assert(all(abs(matmul(transpose(Z), Z) - ident) < sqrt(epsilon(1.0_wp))), &
        "eigenvectors are not orthonormal for mfi_sstevd")
    do i = 1, N
        call assert(abs(D_mfi(i) - (4.0_wp - 2.0_wp*cos(real(i, wp)*acos(-1.0_wp)/real(N+1, wp)))) &
            < sqrt(epsilon(1.0_wp)), "eigenvalue mismatch after the vector call for mfi_sstevd")
    end do
    ! Residual: A Z = Z diag(D) for the Toeplitz matrix
    A = 0.0_wp
    do j = 1, N
        A(j,j) = 4.0_wp
        if (j < N) then
            A(j,j+1) = -1.0_wp
            A(j+1,j) = -1.0_wp
        end if
    end do
    call assert(maxval(abs(matmul(A, Z) - Z*spread(D_mfi, 1, N))) < &
        sqrt(epsilon(1.0_wp))*maxval(abs(A)), "eigenvector residual too large for mfi_sstevd")

    ! Short Z and empty/single problems
    block
        real(REAL32) :: D0(0), E0(0), Z0(0,0), D1(1), E1(0), Z1(1,1), Z_short(N,N-1)
        integer :: info0
        Z_short = 0.0_wp
        call mfi_sstevd(D_mfi, E, Z_short, info=info0)
        call assert(info0 == -1001, "short z not rejected by mfi_sstevd")
        call mfi_sstevd(D0, E0, Z0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_sstevd")
        D1 = 2.0_wp
        call mfi_sstevd(D1, E1, Z1, info=info0)
        call assert(info0 == 0 .and. abs(Z1(1,1) - 1.0_wp) < sqrt(epsilon(1.0_wp)), &
            "n=1 results differ for mfi_sstevd")
    end block

    ! Short E must be rejected
    block
        real(REAL32) :: D_bad(N), E_bad(1)
        D_bad = D
        E_bad = 0.0_wp
        call mfi_sstevd(D_bad, E_bad, info=info)
        call assert(info == -1001, "short e not rejected by mfi_sstevd")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dstevd_gpu
    use mfi_blas
    use mfi_lapack, only: mfi_stevd, mfi_dstevd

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
    call mfi_dstevd(D_mfi, E, info=info)
    call assert(info == 0, "mfi_dstevd failed")
    do i = 1, N
        call assert(abs(D_mfi(i) - (4.0_wp - 2.0_wp*cos(real(i, wp)*acos(-1.0_wp)/real(N+1, wp)))) &
            < sqrt(epsilon(1.0_wp)), "eigenvalue mismatch for mfi_dstevd")
    end do

    ! Eigenvectors (E was destroyed by the previous call; Z is intent(out))
    E = -1.0_wp
    D_mfi = D
    call mfi_stevd(D_mfi, E, Z, info=info)
    call assert(info == 0, "mfi_dstevd failed (vectors)")
    ident = 0.0_wp
    do j = 1, N
        ident(j,j) = 1.0_wp
    end do
    call assert(all(abs(matmul(transpose(Z), Z) - ident) < sqrt(epsilon(1.0_wp))), &
        "eigenvectors are not orthonormal for mfi_dstevd")
    do i = 1, N
        call assert(abs(D_mfi(i) - (4.0_wp - 2.0_wp*cos(real(i, wp)*acos(-1.0_wp)/real(N+1, wp)))) &
            < sqrt(epsilon(1.0_wp)), "eigenvalue mismatch after the vector call for mfi_dstevd")
    end do
    ! Residual: A Z = Z diag(D) for the Toeplitz matrix
    A = 0.0_wp
    do j = 1, N
        A(j,j) = 4.0_wp
        if (j < N) then
            A(j,j+1) = -1.0_wp
            A(j+1,j) = -1.0_wp
        end if
    end do
    call assert(maxval(abs(matmul(A, Z) - Z*spread(D_mfi, 1, N))) < &
        sqrt(epsilon(1.0_wp))*maxval(abs(A)), "eigenvector residual too large for mfi_dstevd")

    ! Short Z and empty/single problems
    block
        real(REAL64) :: D0(0), E0(0), Z0(0,0), D1(1), E1(0), Z1(1,1), Z_short(N,N-1)
        integer :: info0
        Z_short = 0.0_wp
        call mfi_dstevd(D_mfi, E, Z_short, info=info0)
        call assert(info0 == -1001, "short z not rejected by mfi_dstevd")
        call mfi_dstevd(D0, E0, Z0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_dstevd")
        D1 = 2.0_wp
        call mfi_dstevd(D1, E1, Z1, info=info0)
        call assert(info0 == 0 .and. abs(Z1(1,1) - 1.0_wp) < sqrt(epsilon(1.0_wp)), &
            "n=1 results differ for mfi_dstevd")
    end block

    ! Short E must be rejected
    block
        real(REAL64) :: D_bad(N), E_bad(1)
        D_bad = D
        E_bad = 0.0_wp
        call mfi_dstevd(D_bad, E_bad, info=info)
        call assert(info == -1001, "short e not rejected by mfi_dstevd")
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


