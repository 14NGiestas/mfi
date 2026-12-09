  program test_gttrs_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sgttrs, dgttrs, cgttrs, zgttrs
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
 call test_sgttrs_gpu 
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
        "testing [31ms[0m mfi_gttrs ([32mGPU[0m) against [31msgttrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dgttrs_gpu 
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
        "testing [32md[0m mfi_gttrs ([32mGPU[0m) against [32mdgttrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cgttrs_gpu 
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
        "testing [34mc[0m mfi_gttrs ([32mGPU[0m) against [34mcgttrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zgttrs_gpu 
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
        "testing [33mz[0m mfi_gttrs ([32mGPU[0m) against [33mzgttrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sgttrs_gpu
    use f77_lapack, only: sgttrs, f77_gttrs, sgttrf
    use mfi_blas
    use mfi_lapack, only: mfi_gttrs, mfi_sgttrs, mfi_gttrf

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2
    real(REAL32) :: DL(N-1), D(N), DU(N-1), DU2(N-2)
    real(REAL32) :: DL_rf(N-1), D_rf(N), DU_rf(N-1), DU2_rf(N-2)
    real(REAL32) :: DL_mfi(N-1), D_mfi(N), DU_mfi(N-1), DU2_mfi(N-2)
    real(REAL32) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: IPIV(N), IPIV_rf(N), IPIV_mfi(N)
    integer :: info, info_rf, info_mfi, i

    call mfi_force_gpu()

    ! Tridiagonal matrix that forces row interchanges
    DL = cmplx(-10.0_wp, 2.0_wp, wp)
    D = cmplx(1.0_wp, 0.5_wp, wp)
    DU = [cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), cmplx(3.0_wp, 0.5_wp, wp)]
    B = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                 cmplx(3.0_wp, 0.5_wp, wp), cmplx(4.0_wp, 0.0_wp, wp), &
                 cmplx(-1.0_wp, 0.0_wp, wp), cmplx(0.5_wp, 1.0_wp, wp), &
                 cmplx(2.0_wp, -0.5_wp, wp), cmplx(1.0_wp, 0.0_wp, wp)], [N,NRHS])

    ! Reference: f77 factorization + f77 solve
    DL_rf = DL
    D_rf = D
    DU_rf = DU
    DU2_rf = -1234.0_wp
    call sgttrf(N, DL_rf, D_rf, DU_rf, DU2_rf, IPIV_rf, info)
    call assert(info == 0, "f77 sgttrf failed")
    call assert(any(IPIV_rf /= [(i, i=1,N)]), "reference did not pivot")
    B_rf = B
    call sgttrs('N', N, NRHS, DL_rf, D_rf, DU_rf, DU2_rf, IPIV_rf, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 sgttrs failed")

    ! MFI: factor with the wrapper, then solve (default trans)
    DL_mfi = DL
    D_mfi = D
    DU_mfi = DU
    DU2_mfi = -1234.0_wp
    call mfi_gttrf(DL_mfi, D_mfi, DU_mfi, DU2_mfi, IPIV_mfi, info=info_mfi)
    call assert(info_mfi == 0, "mfi_gttrf failed")
    B_mfi = B
    call mfi_sgttrs(DL_mfi, D_mfi, DU_mfi, DU2_mfi, IPIV_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_sgttrs")

    ! Generic entry, transpose and conjugate-transpose
    B_mfi = B
    call mfi_gttrs(DL_mfi, D_mfi, DU_mfi, DU2_mfi, IPIV_mfi, B_mfi, trans='T', info=info_mfi)
    B_rf = B
    call sgttrs('T', N, NRHS, DL_rf, D_rf, DU_rf, DU2_rf, IPIV_rf, B_rf, N, info_rf)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for transposed mfi_gttrs")

    B_mfi = B
    call mfi_sgttrs(DL_mfi, D_mfi, DU_mfi, DU2_mfi, IPIV_mfi, B_mfi, trans='C', info=info_mfi)
    B_rf = B
    call sgttrs('C', N, NRHS, DL_rf, D_rf, DU_rf, DU2_rf, IPIV_rf, B_rf, N, info_rf)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for conjugate-transposed mfi_sgttrs")

    ! n=1 (empty off-diagonals)
    block
        real(REAL32) :: D1(1), DL0(0), DU0(0), DU20(0), B1(1,NRHS)
        integer :: IPIV1(1), info1
        D1 = 2.0_wp
        B1 = 1.0_wp
        call mfi_gttrf(DL0, D1, DU0, DU20, IPIV1, info=info1)
        call mfi_sgttrs(DL0, D1, DU0, DU20, IPIV1, B1, info=info1)
        call assert(info1 == 0 .and. all(abs(B1 - 0.5_wp) < sqrt(epsilon(1.0_wp))), &
            "n=1 results differ for mfi_sgttrs")
    end block

    ! Short buffers must be rejected
    block
        real(REAL32) :: DL_bad(1), DU_bad(1), DU2_bad(1), B_bad(1,NRHS)
        integer :: IPIV_bad(1)
        DL_bad = 0.0_wp
        DU_bad = 0.0_wp
        DU2_bad = 0.0_wp
        B_bad = 0.0_wp
        IPIV_bad = 0
        call mfi_sgttrs(DL_bad, D_mfi, DU_mfi, DU2_mfi, IPIV_mfi, B_mfi, info=info_mfi)
        call assert(info_mfi == -1001, "short dl not rejected by mfi_sgttrs")
        call mfi_sgttrs(DL_mfi, D_mfi, DU_bad, DU2_mfi, IPIV_mfi, B_mfi, info=info_mfi)
        call assert(info_mfi == -1001, "short du not rejected by mfi_sgttrs")
        call mfi_sgttrs(DL_mfi, D_mfi, DU_mfi, DU2_bad, IPIV_mfi, B_mfi, info=info_mfi)
        call assert(info_mfi == -1001, "short du2 not rejected by mfi_sgttrs")
        call mfi_sgttrs(DL_mfi, D_mfi, DU_mfi, DU2_mfi, IPIV_bad, B_mfi, info=info_mfi)
        call assert(info_mfi == -1001, "short ipiv not rejected by mfi_sgttrs")
        call mfi_sgttrs(DL_mfi, D_mfi, DU_mfi, DU2_mfi, IPIV_mfi, B_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short b not rejected by mfi_sgttrs")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dgttrs_gpu
    use f77_lapack, only: dgttrs, f77_gttrs, dgttrf
    use mfi_blas
    use mfi_lapack, only: mfi_gttrs, mfi_dgttrs, mfi_gttrf

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2
    real(REAL64) :: DL(N-1), D(N), DU(N-1), DU2(N-2)
    real(REAL64) :: DL_rf(N-1), D_rf(N), DU_rf(N-1), DU2_rf(N-2)
    real(REAL64) :: DL_mfi(N-1), D_mfi(N), DU_mfi(N-1), DU2_mfi(N-2)
    real(REAL64) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: IPIV(N), IPIV_rf(N), IPIV_mfi(N)
    integer :: info, info_rf, info_mfi, i

    call mfi_force_gpu()

    ! Tridiagonal matrix that forces row interchanges
    DL = cmplx(-10.0_wp, 2.0_wp, wp)
    D = cmplx(1.0_wp, 0.5_wp, wp)
    DU = [cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), cmplx(3.0_wp, 0.5_wp, wp)]
    B = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                 cmplx(3.0_wp, 0.5_wp, wp), cmplx(4.0_wp, 0.0_wp, wp), &
                 cmplx(-1.0_wp, 0.0_wp, wp), cmplx(0.5_wp, 1.0_wp, wp), &
                 cmplx(2.0_wp, -0.5_wp, wp), cmplx(1.0_wp, 0.0_wp, wp)], [N,NRHS])

    ! Reference: f77 factorization + f77 solve
    DL_rf = DL
    D_rf = D
    DU_rf = DU
    DU2_rf = -1234.0_wp
    call dgttrf(N, DL_rf, D_rf, DU_rf, DU2_rf, IPIV_rf, info)
    call assert(info == 0, "f77 dgttrf failed")
    call assert(any(IPIV_rf /= [(i, i=1,N)]), "reference did not pivot")
    B_rf = B
    call dgttrs('N', N, NRHS, DL_rf, D_rf, DU_rf, DU2_rf, IPIV_rf, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 dgttrs failed")

    ! MFI: factor with the wrapper, then solve (default trans)
    DL_mfi = DL
    D_mfi = D
    DU_mfi = DU
    DU2_mfi = -1234.0_wp
    call mfi_gttrf(DL_mfi, D_mfi, DU_mfi, DU2_mfi, IPIV_mfi, info=info_mfi)
    call assert(info_mfi == 0, "mfi_gttrf failed")
    B_mfi = B
    call mfi_dgttrs(DL_mfi, D_mfi, DU_mfi, DU2_mfi, IPIV_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dgttrs")

    ! Generic entry, transpose and conjugate-transpose
    B_mfi = B
    call mfi_gttrs(DL_mfi, D_mfi, DU_mfi, DU2_mfi, IPIV_mfi, B_mfi, trans='T', info=info_mfi)
    B_rf = B
    call dgttrs('T', N, NRHS, DL_rf, D_rf, DU_rf, DU2_rf, IPIV_rf, B_rf, N, info_rf)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for transposed mfi_gttrs")

    B_mfi = B
    call mfi_dgttrs(DL_mfi, D_mfi, DU_mfi, DU2_mfi, IPIV_mfi, B_mfi, trans='C', info=info_mfi)
    B_rf = B
    call dgttrs('C', N, NRHS, DL_rf, D_rf, DU_rf, DU2_rf, IPIV_rf, B_rf, N, info_rf)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for conjugate-transposed mfi_dgttrs")

    ! n=1 (empty off-diagonals)
    block
        real(REAL64) :: D1(1), DL0(0), DU0(0), DU20(0), B1(1,NRHS)
        integer :: IPIV1(1), info1
        D1 = 2.0_wp
        B1 = 1.0_wp
        call mfi_gttrf(DL0, D1, DU0, DU20, IPIV1, info=info1)
        call mfi_dgttrs(DL0, D1, DU0, DU20, IPIV1, B1, info=info1)
        call assert(info1 == 0 .and. all(abs(B1 - 0.5_wp) < sqrt(epsilon(1.0_wp))), &
            "n=1 results differ for mfi_dgttrs")
    end block

    ! Short buffers must be rejected
    block
        real(REAL64) :: DL_bad(1), DU_bad(1), DU2_bad(1), B_bad(1,NRHS)
        integer :: IPIV_bad(1)
        DL_bad = 0.0_wp
        DU_bad = 0.0_wp
        DU2_bad = 0.0_wp
        B_bad = 0.0_wp
        IPIV_bad = 0
        call mfi_dgttrs(DL_bad, D_mfi, DU_mfi, DU2_mfi, IPIV_mfi, B_mfi, info=info_mfi)
        call assert(info_mfi == -1001, "short dl not rejected by mfi_dgttrs")
        call mfi_dgttrs(DL_mfi, D_mfi, DU_bad, DU2_mfi, IPIV_mfi, B_mfi, info=info_mfi)
        call assert(info_mfi == -1001, "short du not rejected by mfi_dgttrs")
        call mfi_dgttrs(DL_mfi, D_mfi, DU_mfi, DU2_bad, IPIV_mfi, B_mfi, info=info_mfi)
        call assert(info_mfi == -1001, "short du2 not rejected by mfi_dgttrs")
        call mfi_dgttrs(DL_mfi, D_mfi, DU_mfi, DU2_mfi, IPIV_bad, B_mfi, info=info_mfi)
        call assert(info_mfi == -1001, "short ipiv not rejected by mfi_dgttrs")
        call mfi_dgttrs(DL_mfi, D_mfi, DU_mfi, DU2_mfi, IPIV_mfi, B_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short b not rejected by mfi_dgttrs")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_cgttrs_gpu
    use f77_lapack, only: cgttrs, f77_gttrs, cgttrf
    use mfi_blas
    use mfi_lapack, only: mfi_gttrs, mfi_cgttrs, mfi_gttrf

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2
    complex(REAL32) :: DL(N-1), D(N), DU(N-1), DU2(N-2)
    complex(REAL32) :: DL_rf(N-1), D_rf(N), DU_rf(N-1), DU2_rf(N-2)
    complex(REAL32) :: DL_mfi(N-1), D_mfi(N), DU_mfi(N-1), DU2_mfi(N-2)
    complex(REAL32) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: IPIV(N), IPIV_rf(N), IPIV_mfi(N)
    integer :: info, info_rf, info_mfi, i

    call mfi_force_gpu()

    ! Tridiagonal matrix that forces row interchanges
    DL = cmplx(-10.0_wp, 2.0_wp, wp)
    D = cmplx(1.0_wp, 0.5_wp, wp)
    DU = [cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), cmplx(3.0_wp, 0.5_wp, wp)]
    B = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                 cmplx(3.0_wp, 0.5_wp, wp), cmplx(4.0_wp, 0.0_wp, wp), &
                 cmplx(-1.0_wp, 0.0_wp, wp), cmplx(0.5_wp, 1.0_wp, wp), &
                 cmplx(2.0_wp, -0.5_wp, wp), cmplx(1.0_wp, 0.0_wp, wp)], [N,NRHS])

    ! Reference: f77 factorization + f77 solve
    DL_rf = DL
    D_rf = D
    DU_rf = DU
    DU2_rf = -1234.0_wp
    call cgttrf(N, DL_rf, D_rf, DU_rf, DU2_rf, IPIV_rf, info)
    call assert(info == 0, "f77 cgttrf failed")
    call assert(any(IPIV_rf /= [(i, i=1,N)]), "reference did not pivot")
    B_rf = B
    call cgttrs('N', N, NRHS, DL_rf, D_rf, DU_rf, DU2_rf, IPIV_rf, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 cgttrs failed")

    ! MFI: factor with the wrapper, then solve (default trans)
    DL_mfi = DL
    D_mfi = D
    DU_mfi = DU
    DU2_mfi = -1234.0_wp
    call mfi_gttrf(DL_mfi, D_mfi, DU_mfi, DU2_mfi, IPIV_mfi, info=info_mfi)
    call assert(info_mfi == 0, "mfi_gttrf failed")
    B_mfi = B
    call mfi_cgttrs(DL_mfi, D_mfi, DU_mfi, DU2_mfi, IPIV_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_cgttrs")

    ! Generic entry, transpose and conjugate-transpose
    B_mfi = B
    call mfi_gttrs(DL_mfi, D_mfi, DU_mfi, DU2_mfi, IPIV_mfi, B_mfi, trans='T', info=info_mfi)
    B_rf = B
    call cgttrs('T', N, NRHS, DL_rf, D_rf, DU_rf, DU2_rf, IPIV_rf, B_rf, N, info_rf)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for transposed mfi_gttrs")

    B_mfi = B
    call mfi_cgttrs(DL_mfi, D_mfi, DU_mfi, DU2_mfi, IPIV_mfi, B_mfi, trans='C', info=info_mfi)
    B_rf = B
    call cgttrs('C', N, NRHS, DL_rf, D_rf, DU_rf, DU2_rf, IPIV_rf, B_rf, N, info_rf)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for conjugate-transposed mfi_cgttrs")

    ! n=1 (empty off-diagonals)
    block
        complex(REAL32) :: D1(1), DL0(0), DU0(0), DU20(0), B1(1,NRHS)
        integer :: IPIV1(1), info1
        D1 = 2.0_wp
        B1 = 1.0_wp
        call mfi_gttrf(DL0, D1, DU0, DU20, IPIV1, info=info1)
        call mfi_cgttrs(DL0, D1, DU0, DU20, IPIV1, B1, info=info1)
        call assert(info1 == 0 .and. all(abs(B1 - 0.5_wp) < sqrt(epsilon(1.0_wp))), &
            "n=1 results differ for mfi_cgttrs")
    end block

    ! Short buffers must be rejected
    block
        complex(REAL32) :: DL_bad(1), DU_bad(1), DU2_bad(1), B_bad(1,NRHS)
        integer :: IPIV_bad(1)
        DL_bad = 0.0_wp
        DU_bad = 0.0_wp
        DU2_bad = 0.0_wp
        B_bad = 0.0_wp
        IPIV_bad = 0
        call mfi_cgttrs(DL_bad, D_mfi, DU_mfi, DU2_mfi, IPIV_mfi, B_mfi, info=info_mfi)
        call assert(info_mfi == -1001, "short dl not rejected by mfi_cgttrs")
        call mfi_cgttrs(DL_mfi, D_mfi, DU_bad, DU2_mfi, IPIV_mfi, B_mfi, info=info_mfi)
        call assert(info_mfi == -1001, "short du not rejected by mfi_cgttrs")
        call mfi_cgttrs(DL_mfi, D_mfi, DU_mfi, DU2_bad, IPIV_mfi, B_mfi, info=info_mfi)
        call assert(info_mfi == -1001, "short du2 not rejected by mfi_cgttrs")
        call mfi_cgttrs(DL_mfi, D_mfi, DU_mfi, DU2_mfi, IPIV_bad, B_mfi, info=info_mfi)
        call assert(info_mfi == -1001, "short ipiv not rejected by mfi_cgttrs")
        call mfi_cgttrs(DL_mfi, D_mfi, DU_mfi, DU2_mfi, IPIV_mfi, B_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short b not rejected by mfi_cgttrs")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zgttrs_gpu
    use f77_lapack, only: zgttrs, f77_gttrs, zgttrf
    use mfi_blas
    use mfi_lapack, only: mfi_gttrs, mfi_zgttrs, mfi_gttrf

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2
    complex(REAL64) :: DL(N-1), D(N), DU(N-1), DU2(N-2)
    complex(REAL64) :: DL_rf(N-1), D_rf(N), DU_rf(N-1), DU2_rf(N-2)
    complex(REAL64) :: DL_mfi(N-1), D_mfi(N), DU_mfi(N-1), DU2_mfi(N-2)
    complex(REAL64) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: IPIV(N), IPIV_rf(N), IPIV_mfi(N)
    integer :: info, info_rf, info_mfi, i

    call mfi_force_gpu()

    ! Tridiagonal matrix that forces row interchanges
    DL = cmplx(-10.0_wp, 2.0_wp, wp)
    D = cmplx(1.0_wp, 0.5_wp, wp)
    DU = [cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), cmplx(3.0_wp, 0.5_wp, wp)]
    B = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                 cmplx(3.0_wp, 0.5_wp, wp), cmplx(4.0_wp, 0.0_wp, wp), &
                 cmplx(-1.0_wp, 0.0_wp, wp), cmplx(0.5_wp, 1.0_wp, wp), &
                 cmplx(2.0_wp, -0.5_wp, wp), cmplx(1.0_wp, 0.0_wp, wp)], [N,NRHS])

    ! Reference: f77 factorization + f77 solve
    DL_rf = DL
    D_rf = D
    DU_rf = DU
    DU2_rf = -1234.0_wp
    call zgttrf(N, DL_rf, D_rf, DU_rf, DU2_rf, IPIV_rf, info)
    call assert(info == 0, "f77 zgttrf failed")
    call assert(any(IPIV_rf /= [(i, i=1,N)]), "reference did not pivot")
    B_rf = B
    call zgttrs('N', N, NRHS, DL_rf, D_rf, DU_rf, DU2_rf, IPIV_rf, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 zgttrs failed")

    ! MFI: factor with the wrapper, then solve (default trans)
    DL_mfi = DL
    D_mfi = D
    DU_mfi = DU
    DU2_mfi = -1234.0_wp
    call mfi_gttrf(DL_mfi, D_mfi, DU_mfi, DU2_mfi, IPIV_mfi, info=info_mfi)
    call assert(info_mfi == 0, "mfi_gttrf failed")
    B_mfi = B
    call mfi_zgttrs(DL_mfi, D_mfi, DU_mfi, DU2_mfi, IPIV_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_zgttrs")

    ! Generic entry, transpose and conjugate-transpose
    B_mfi = B
    call mfi_gttrs(DL_mfi, D_mfi, DU_mfi, DU2_mfi, IPIV_mfi, B_mfi, trans='T', info=info_mfi)
    B_rf = B
    call zgttrs('T', N, NRHS, DL_rf, D_rf, DU_rf, DU2_rf, IPIV_rf, B_rf, N, info_rf)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for transposed mfi_gttrs")

    B_mfi = B
    call mfi_zgttrs(DL_mfi, D_mfi, DU_mfi, DU2_mfi, IPIV_mfi, B_mfi, trans='C', info=info_mfi)
    B_rf = B
    call zgttrs('C', N, NRHS, DL_rf, D_rf, DU_rf, DU2_rf, IPIV_rf, B_rf, N, info_rf)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for conjugate-transposed mfi_zgttrs")

    ! n=1 (empty off-diagonals)
    block
        complex(REAL64) :: D1(1), DL0(0), DU0(0), DU20(0), B1(1,NRHS)
        integer :: IPIV1(1), info1
        D1 = 2.0_wp
        B1 = 1.0_wp
        call mfi_gttrf(DL0, D1, DU0, DU20, IPIV1, info=info1)
        call mfi_zgttrs(DL0, D1, DU0, DU20, IPIV1, B1, info=info1)
        call assert(info1 == 0 .and. all(abs(B1 - 0.5_wp) < sqrt(epsilon(1.0_wp))), &
            "n=1 results differ for mfi_zgttrs")
    end block

    ! Short buffers must be rejected
    block
        complex(REAL64) :: DL_bad(1), DU_bad(1), DU2_bad(1), B_bad(1,NRHS)
        integer :: IPIV_bad(1)
        DL_bad = 0.0_wp
        DU_bad = 0.0_wp
        DU2_bad = 0.0_wp
        B_bad = 0.0_wp
        IPIV_bad = 0
        call mfi_zgttrs(DL_bad, D_mfi, DU_mfi, DU2_mfi, IPIV_mfi, B_mfi, info=info_mfi)
        call assert(info_mfi == -1001, "short dl not rejected by mfi_zgttrs")
        call mfi_zgttrs(DL_mfi, D_mfi, DU_bad, DU2_mfi, IPIV_mfi, B_mfi, info=info_mfi)
        call assert(info_mfi == -1001, "short du not rejected by mfi_zgttrs")
        call mfi_zgttrs(DL_mfi, D_mfi, DU_mfi, DU2_bad, IPIV_mfi, B_mfi, info=info_mfi)
        call assert(info_mfi == -1001, "short du2 not rejected by mfi_zgttrs")
        call mfi_zgttrs(DL_mfi, D_mfi, DU_mfi, DU2_mfi, IPIV_bad, B_mfi, info=info_mfi)
        call assert(info_mfi == -1001, "short ipiv not rejected by mfi_zgttrs")
        call mfi_zgttrs(DL_mfi, D_mfi, DU_mfi, DU2_mfi, IPIV_mfi, B_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short b not rejected by mfi_zgttrs")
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


