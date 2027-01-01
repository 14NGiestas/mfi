  program test_gghrd_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sgghrd, dgghrd, cgghrd, zgghrd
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
 call test_sgghrd_gpu 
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
        "testing [31ms[0m mfi_gghrd ([32mGPU[0m) against [31msgghrd[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dgghrd_gpu 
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
        "testing [32md[0m mfi_gghrd ([32mGPU[0m) against [32mdgghrd[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cgghrd_gpu 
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
        "testing [34mc[0m mfi_gghrd ([32mGPU[0m) against [34mcgghrd[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zgghrd_gpu 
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
        "testing [33mz[0m mfi_gghrd ([32mGPU[0m) against [33mzgghrd[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sgghrd_gpu
    use f77_lapack, only: sgghrd
    use mfi_blas
    use mfi_lapack, only: mfi_gghrd, mfi_sgghrd

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    real(REAL32) :: A(N,N), B(N,N), A_rf(N,N), B_rf(N,N), A_mfi(N,N), B_mfi(N,N)
    real(REAL32) :: Q_rf(N,N), Z_rf(N,N), Q_mfi(N,N), Z_mfi(N,N)
    integer :: info_rf, info_mfi, i, j

    call mfi_force_gpu()

    A = 0.0_wp; B = 0.0_wp
    do i = 1, N
        do j = 1, N
            A(i,j) = real(i + 2*j, wp)
        end do
        do j = i, N
            B(i,j) = real(2*i + j, wp)
        end do
    end do

    ! Reference f77: compute Q and Z
    A_rf = A; B_rf = B; Q_rf = 0.0_wp; Z_rf = 0.0_wp
    call sgghrd('I', 'I', N, 1, N, A_rf, N, B_rf, N, Q_rf, N, Z_rf, N, info_rf)
    call assert(info_rf == 0, "f77 sgghrd failed")

    ! MFI: compute Q and Z (compq/compz inferred as 'I')
    A_mfi = A; B_mfi = B; Q_mfi = 0.0_wp; Z_mfi = 0.0_wp
    call mfi_sgghrd(A_mfi, B_mfi, ilo=1, ihi=N, q=Q_mfi, z=Z_mfi, info=info_mfi)
    call assert(info_mfi == info_rf, "info mismatch for mfi_sgghrd")
    call assert(all(abs(A_mfi - A_rf) < 100*epsilon(1.0_wp)*max(1.0_wp,abs(A_rf))), &
                "A mismatch for mfi_sgghrd")
    call assert(all(abs(B_mfi - B_rf) < 100*epsilon(1.0_wp)*max(1.0_wp,abs(B_rf))), &
                "B mismatch for mfi_sgghrd")
    call assert(all(abs(Q_mfi - Q_rf) < 100*epsilon(1.0_wp)*max(1.0_wp,abs(Q_rf))), &
                "Q mismatch for mfi_sgghrd")
    call assert(all(abs(Z_mfi - Z_rf) < 100*epsilon(1.0_wp)*max(1.0_wp,abs(Z_rf))), &
                "Z mismatch for mfi_sgghrd")

    ! Structural checks: B upper triangular, A upper Hessenberg
    do j = 1, N
        do i = j+1, N
            call assert(abs(B_mfi(i,j)) < 100*epsilon(1.0_wp)*max(1.0_wp,abs(B_rf(j,j))), &
                        "B not upper triangular after mfi_sgghrd")
        end do
        do i = j+2, N
            call assert(abs(A_mfi(i,j)) < 100*epsilon(1.0_wp)*max(1.0_wp,maxval(abs(A_rf))), &
                        "A not upper Hessenberg after mfi_sgghrd")
        end do
    end do

    ! compq/compz = 'N' path
    A_mfi = A; B_mfi = B
    call mfi_gghrd(A_mfi, B_mfi, ilo=1, ihi=N, compq='N', compz='N', info=info_mfi)
    call assert(info_mfi == 0, "mfi_sgghrd compq/compz='N' failed")
    do j = 1, N
        do i = j+2, N
            call assert(abs(A_mfi(i,j)) < 100*epsilon(1.0_wp)*max(1.0_wp,maxval(abs(A))), &
                        "A not Hessenberg for compq/compz='N'")
        end do
    end do

    ! n=0 is a valid empty problem
    block
        real(REAL32) :: A0(0,0), B0(0,0)
        integer :: info0
        call mfi_sgghrd(A0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_sgghrd")
    end block

    ! invalid ilo/ihi rejected
    block
        real(REAL32) :: A2(N,N), B2(N,N)
        integer :: info1
        A2 = A; B2 = B
        call mfi_sgghrd(A2, B2, ilo=0, ihi=N, info=info1)
        call assert(info1 == -1001, "invalid ilo not rejected by mfi_sgghrd")
        A2 = A; B2 = B
        call mfi_sgghrd(A2, B2, ilo=2, ihi=1, info=info1)
        call assert(info1 == -1001, "invalid ihi not rejected by mfi_sgghrd")
    end block

    ! missing Q for compq='I' rejected
    block
        real(REAL32) :: A2(N,N), B2(N,N)
        integer :: info1
        A2 = A; B2 = B
        call mfi_sgghrd(A2, B2, compq='I', compz='N', info=info1)
        call assert(info1 == -1001, "missing Q not rejected by mfi_sgghrd")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dgghrd_gpu
    use f77_lapack, only: dgghrd
    use mfi_blas
    use mfi_lapack, only: mfi_gghrd, mfi_dgghrd

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    real(REAL64) :: A(N,N), B(N,N), A_rf(N,N), B_rf(N,N), A_mfi(N,N), B_mfi(N,N)
    real(REAL64) :: Q_rf(N,N), Z_rf(N,N), Q_mfi(N,N), Z_mfi(N,N)
    integer :: info_rf, info_mfi, i, j

    call mfi_force_gpu()

    A = 0.0_wp; B = 0.0_wp
    do i = 1, N
        do j = 1, N
            A(i,j) = real(i + 2*j, wp)
        end do
        do j = i, N
            B(i,j) = real(2*i + j, wp)
        end do
    end do

    ! Reference f77: compute Q and Z
    A_rf = A; B_rf = B; Q_rf = 0.0_wp; Z_rf = 0.0_wp
    call dgghrd('I', 'I', N, 1, N, A_rf, N, B_rf, N, Q_rf, N, Z_rf, N, info_rf)
    call assert(info_rf == 0, "f77 dgghrd failed")

    ! MFI: compute Q and Z (compq/compz inferred as 'I')
    A_mfi = A; B_mfi = B; Q_mfi = 0.0_wp; Z_mfi = 0.0_wp
    call mfi_dgghrd(A_mfi, B_mfi, ilo=1, ihi=N, q=Q_mfi, z=Z_mfi, info=info_mfi)
    call assert(info_mfi == info_rf, "info mismatch for mfi_dgghrd")
    call assert(all(abs(A_mfi - A_rf) < 100*epsilon(1.0_wp)*max(1.0_wp,abs(A_rf))), &
                "A mismatch for mfi_dgghrd")
    call assert(all(abs(B_mfi - B_rf) < 100*epsilon(1.0_wp)*max(1.0_wp,abs(B_rf))), &
                "B mismatch for mfi_dgghrd")
    call assert(all(abs(Q_mfi - Q_rf) < 100*epsilon(1.0_wp)*max(1.0_wp,abs(Q_rf))), &
                "Q mismatch for mfi_dgghrd")
    call assert(all(abs(Z_mfi - Z_rf) < 100*epsilon(1.0_wp)*max(1.0_wp,abs(Z_rf))), &
                "Z mismatch for mfi_dgghrd")

    ! Structural checks: B upper triangular, A upper Hessenberg
    do j = 1, N
        do i = j+1, N
            call assert(abs(B_mfi(i,j)) < 100*epsilon(1.0_wp)*max(1.0_wp,abs(B_rf(j,j))), &
                        "B not upper triangular after mfi_dgghrd")
        end do
        do i = j+2, N
            call assert(abs(A_mfi(i,j)) < 100*epsilon(1.0_wp)*max(1.0_wp,maxval(abs(A_rf))), &
                        "A not upper Hessenberg after mfi_dgghrd")
        end do
    end do

    ! compq/compz = 'N' path
    A_mfi = A; B_mfi = B
    call mfi_gghrd(A_mfi, B_mfi, ilo=1, ihi=N, compq='N', compz='N', info=info_mfi)
    call assert(info_mfi == 0, "mfi_dgghrd compq/compz='N' failed")
    do j = 1, N
        do i = j+2, N
            call assert(abs(A_mfi(i,j)) < 100*epsilon(1.0_wp)*max(1.0_wp,maxval(abs(A))), &
                        "A not Hessenberg for compq/compz='N'")
        end do
    end do

    ! n=0 is a valid empty problem
    block
        real(REAL64) :: A0(0,0), B0(0,0)
        integer :: info0
        call mfi_dgghrd(A0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_dgghrd")
    end block

    ! invalid ilo/ihi rejected
    block
        real(REAL64) :: A2(N,N), B2(N,N)
        integer :: info1
        A2 = A; B2 = B
        call mfi_dgghrd(A2, B2, ilo=0, ihi=N, info=info1)
        call assert(info1 == -1001, "invalid ilo not rejected by mfi_dgghrd")
        A2 = A; B2 = B
        call mfi_dgghrd(A2, B2, ilo=2, ihi=1, info=info1)
        call assert(info1 == -1001, "invalid ihi not rejected by mfi_dgghrd")
    end block

    ! missing Q for compq='I' rejected
    block
        real(REAL64) :: A2(N,N), B2(N,N)
        integer :: info1
        A2 = A; B2 = B
        call mfi_dgghrd(A2, B2, compq='I', compz='N', info=info1)
        call assert(info1 == -1001, "missing Q not rejected by mfi_dgghrd")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_cgghrd_gpu
    use f77_lapack, only: cgghrd
    use mfi_blas
    use mfi_lapack, only: mfi_gghrd, mfi_cgghrd

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    complex(REAL32) :: A(N,N), B(N,N), A_rf(N,N), B_rf(N,N), A_mfi(N,N), B_mfi(N,N)
    complex(REAL32) :: Q_rf(N,N), Z_rf(N,N), Q_mfi(N,N), Z_mfi(N,N)
    integer :: info_rf, info_mfi, i, j

    call mfi_force_gpu()

    A = 0.0_wp; B = 0.0_wp
    do i = 1, N
        do j = 1, N
            A(i,j) = real(i + 2*j, wp)
        end do
        do j = i, N
            B(i,j) = real(2*i + j, wp)
        end do
    end do
    A(1,2) = A(1,2) + cmplx(0.5_wp, -1.0_wp, wp)
    A(3,1) = A(3,1) + cmplx(-0.3_wp, 0.7_wp, wp)
    B(2,3) = B(2,3) + cmplx(0.2_wp, 0.4_wp, wp)
    B(1,4) = B(1,4) + cmplx(-0.1_wp, 0.3_wp, wp)

    ! Reference f77: compute Q and Z
    A_rf = A; B_rf = B; Q_rf = 0.0_wp; Z_rf = 0.0_wp
    call cgghrd('I', 'I', N, 1, N, A_rf, N, B_rf, N, Q_rf, N, Z_rf, N, info_rf)
    call assert(info_rf == 0, "f77 cgghrd failed")

    ! MFI: compute Q and Z (compq/compz inferred as 'I')
    A_mfi = A; B_mfi = B; Q_mfi = 0.0_wp; Z_mfi = 0.0_wp
    call mfi_cgghrd(A_mfi, B_mfi, ilo=1, ihi=N, q=Q_mfi, z=Z_mfi, info=info_mfi)
    call assert(info_mfi == info_rf, "info mismatch for mfi_cgghrd")
    call assert(all(abs(A_mfi - A_rf) < 100*epsilon(1.0_wp)*max(1.0_wp,abs(A_rf))), &
                "A mismatch for mfi_cgghrd")
    call assert(all(abs(B_mfi - B_rf) < 100*epsilon(1.0_wp)*max(1.0_wp,abs(B_rf))), &
                "B mismatch for mfi_cgghrd")
    call assert(all(abs(Q_mfi - Q_rf) < 100*epsilon(1.0_wp)*max(1.0_wp,abs(Q_rf))), &
                "Q mismatch for mfi_cgghrd")
    call assert(all(abs(Z_mfi - Z_rf) < 100*epsilon(1.0_wp)*max(1.0_wp,abs(Z_rf))), &
                "Z mismatch for mfi_cgghrd")

    ! Structural checks: B upper triangular, A upper Hessenberg
    do j = 1, N
        do i = j+1, N
            call assert(abs(B_mfi(i,j)) < 100*epsilon(1.0_wp)*max(1.0_wp,abs(B_rf(j,j))), &
                        "B not upper triangular after mfi_cgghrd")
        end do
        do i = j+2, N
            call assert(abs(A_mfi(i,j)) < 100*epsilon(1.0_wp)*max(1.0_wp,maxval(abs(A_rf))), &
                        "A not upper Hessenberg after mfi_cgghrd")
        end do
    end do

    ! compq/compz = 'N' path
    A_mfi = A; B_mfi = B
    call mfi_gghrd(A_mfi, B_mfi, ilo=1, ihi=N, compq='N', compz='N', info=info_mfi)
    call assert(info_mfi == 0, "mfi_cgghrd compq/compz='N' failed")
    do j = 1, N
        do i = j+2, N
            call assert(abs(A_mfi(i,j)) < 100*epsilon(1.0_wp)*max(1.0_wp,maxval(abs(A))), &
                        "A not Hessenberg for compq/compz='N'")
        end do
    end do

    ! n=0 is a valid empty problem
    block
        complex(REAL32) :: A0(0,0), B0(0,0)
        integer :: info0
        call mfi_cgghrd(A0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_cgghrd")
    end block

    ! invalid ilo/ihi rejected
    block
        complex(REAL32) :: A2(N,N), B2(N,N)
        integer :: info1
        A2 = A; B2 = B
        call mfi_cgghrd(A2, B2, ilo=0, ihi=N, info=info1)
        call assert(info1 == -1001, "invalid ilo not rejected by mfi_cgghrd")
        A2 = A; B2 = B
        call mfi_cgghrd(A2, B2, ilo=2, ihi=1, info=info1)
        call assert(info1 == -1001, "invalid ihi not rejected by mfi_cgghrd")
    end block

    ! missing Q for compq='I' rejected
    block
        complex(REAL32) :: A2(N,N), B2(N,N)
        integer :: info1
        A2 = A; B2 = B
        call mfi_cgghrd(A2, B2, compq='I', compz='N', info=info1)
        call assert(info1 == -1001, "missing Q not rejected by mfi_cgghrd")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zgghrd_gpu
    use f77_lapack, only: zgghrd
    use mfi_blas
    use mfi_lapack, only: mfi_gghrd, mfi_zgghrd

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    complex(REAL64) :: A(N,N), B(N,N), A_rf(N,N), B_rf(N,N), A_mfi(N,N), B_mfi(N,N)
    complex(REAL64) :: Q_rf(N,N), Z_rf(N,N), Q_mfi(N,N), Z_mfi(N,N)
    integer :: info_rf, info_mfi, i, j

    call mfi_force_gpu()

    A = 0.0_wp; B = 0.0_wp
    do i = 1, N
        do j = 1, N
            A(i,j) = real(i + 2*j, wp)
        end do
        do j = i, N
            B(i,j) = real(2*i + j, wp)
        end do
    end do
    A(1,2) = A(1,2) + cmplx(0.5_wp, -1.0_wp, wp)
    A(3,1) = A(3,1) + cmplx(-0.3_wp, 0.7_wp, wp)
    B(2,3) = B(2,3) + cmplx(0.2_wp, 0.4_wp, wp)
    B(1,4) = B(1,4) + cmplx(-0.1_wp, 0.3_wp, wp)

    ! Reference f77: compute Q and Z
    A_rf = A; B_rf = B; Q_rf = 0.0_wp; Z_rf = 0.0_wp
    call zgghrd('I', 'I', N, 1, N, A_rf, N, B_rf, N, Q_rf, N, Z_rf, N, info_rf)
    call assert(info_rf == 0, "f77 zgghrd failed")

    ! MFI: compute Q and Z (compq/compz inferred as 'I')
    A_mfi = A; B_mfi = B; Q_mfi = 0.0_wp; Z_mfi = 0.0_wp
    call mfi_zgghrd(A_mfi, B_mfi, ilo=1, ihi=N, q=Q_mfi, z=Z_mfi, info=info_mfi)
    call assert(info_mfi == info_rf, "info mismatch for mfi_zgghrd")
    call assert(all(abs(A_mfi - A_rf) < 100*epsilon(1.0_wp)*max(1.0_wp,abs(A_rf))), &
                "A mismatch for mfi_zgghrd")
    call assert(all(abs(B_mfi - B_rf) < 100*epsilon(1.0_wp)*max(1.0_wp,abs(B_rf))), &
                "B mismatch for mfi_zgghrd")
    call assert(all(abs(Q_mfi - Q_rf) < 100*epsilon(1.0_wp)*max(1.0_wp,abs(Q_rf))), &
                "Q mismatch for mfi_zgghrd")
    call assert(all(abs(Z_mfi - Z_rf) < 100*epsilon(1.0_wp)*max(1.0_wp,abs(Z_rf))), &
                "Z mismatch for mfi_zgghrd")

    ! Structural checks: B upper triangular, A upper Hessenberg
    do j = 1, N
        do i = j+1, N
            call assert(abs(B_mfi(i,j)) < 100*epsilon(1.0_wp)*max(1.0_wp,abs(B_rf(j,j))), &
                        "B not upper triangular after mfi_zgghrd")
        end do
        do i = j+2, N
            call assert(abs(A_mfi(i,j)) < 100*epsilon(1.0_wp)*max(1.0_wp,maxval(abs(A_rf))), &
                        "A not upper Hessenberg after mfi_zgghrd")
        end do
    end do

    ! compq/compz = 'N' path
    A_mfi = A; B_mfi = B
    call mfi_gghrd(A_mfi, B_mfi, ilo=1, ihi=N, compq='N', compz='N', info=info_mfi)
    call assert(info_mfi == 0, "mfi_zgghrd compq/compz='N' failed")
    do j = 1, N
        do i = j+2, N
            call assert(abs(A_mfi(i,j)) < 100*epsilon(1.0_wp)*max(1.0_wp,maxval(abs(A))), &
                        "A not Hessenberg for compq/compz='N'")
        end do
    end do

    ! n=0 is a valid empty problem
    block
        complex(REAL64) :: A0(0,0), B0(0,0)
        integer :: info0
        call mfi_zgghrd(A0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_zgghrd")
    end block

    ! invalid ilo/ihi rejected
    block
        complex(REAL64) :: A2(N,N), B2(N,N)
        integer :: info1
        A2 = A; B2 = B
        call mfi_zgghrd(A2, B2, ilo=0, ihi=N, info=info1)
        call assert(info1 == -1001, "invalid ilo not rejected by mfi_zgghrd")
        A2 = A; B2 = B
        call mfi_zgghrd(A2, B2, ilo=2, ihi=1, info=info1)
        call assert(info1 == -1001, "invalid ihi not rejected by mfi_zgghrd")
    end block

    ! missing Q for compq='I' rejected
    block
        complex(REAL64) :: A2(N,N), B2(N,N)
        integer :: info1
        A2 = A; B2 = B
        call mfi_zgghrd(A2, B2, compq='I', compz='N', info=info1)
        call assert(info1 == -1001, "missing Q not rejected by mfi_zgghrd")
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


