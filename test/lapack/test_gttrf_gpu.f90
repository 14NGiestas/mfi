  program test_gttrf_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sgttrf, dgttrf, cgttrf, zgttrf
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
 call test_sgttrf_gpu 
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
        "testing [31ms[0m mfi_gttrf ([32mGPU[0m) against [31msgttrf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dgttrf_gpu 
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
        "testing [32md[0m mfi_gttrf ([32mGPU[0m) against [32mdgttrf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cgttrf_gpu 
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
        "testing [34mc[0m mfi_gttrf ([32mGPU[0m) against [34mcgttrf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zgttrf_gpu 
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
        "testing [33mz[0m mfi_gttrf ([32mGPU[0m) against [33mzgttrf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sgttrf_gpu
    use f77_lapack, only: sgttrf, f77_gttrf
    use mfi_blas
    use mfi_lapack, only: mfi_gttrf, mfi_sgttrf

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    real(REAL32) :: DL(N-1), D(N), DU(N-1), DU2(N-2)
    real(REAL32) :: DL_rf(N-1), D_rf(N), DU_rf(N-1), DU2_rf(N-2)
    real(REAL32) :: DL_mfi(N-1), D_mfi(N), DU_mfi(N-1), DU2_mfi(N-2)
    integer :: IPIV(N), IPIV_rf(N), IPIV_mfi(N)
    integer :: info_rf, info_mfi, i

    call mfi_force_gpu()

    ! Tridiagonal matrix that forces row interchanges (|dl| > |d|)
    DL = -10.0_wp
    D = 1.0_wp
    DU = [1.0_wp, 2.0_wp, 3.0_wp]

    ! Test f77 interface (DU2 with a sentinel so a missing write is visible)
    DL_rf = DL
    D_rf = D
    DU_rf = DU
    DU2_rf = -1234.0_wp
    call sgttrf(N, DL_rf, D_rf, DU_rf, DU2_rf, IPIV_rf, info_rf)
    call assert(info_rf == 0, "f77 sgttrf failed")
    call assert(any(IPIV_rf /= [(i, i=1,N)]), "reference did not pivot")
    call assert(any(DU2_rf /= -1234.0_wp), "reference did not write DU2")

    ! Test mfi interface (ipiv omitted)
    DL_mfi = DL
    D_mfi = D
    DU_mfi = DU
    DU2_mfi = -1234.0_wp
    call mfi_sgttrf(DL_mfi, D_mfi, DU_mfi, DU2_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(DL_mfi - DL_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(DU_mfi - DU_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(DU2_mfi - DU2_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_sgttrf")

    ! Test mfi interface (full form, ipiv present)
    DL_mfi = DL
    D_mfi = D
    DU_mfi = DU
    DU2_mfi = -1234.0_wp
    IPIV_mfi = 0
    call mfi_gttrf(DL_mfi, D_mfi, DU_mfi, DU2_mfi, IPIV_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(DL_mfi - DL_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(DU_mfi - DU_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(DU2_mfi - DU2_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(IPIV_mfi == IPIV_rf), &
                "different results for mfi_gttrf with ipiv")

    ! n=1 (empty off-diagonals)
    block
        real(REAL32) :: D1(1), DL0(0), DU0(0), DU20(0)
        integer :: info1
        D1 = 2.0_wp
        call mfi_sgttrf(DL0, D1, DU0, DU20, info=info1)
        call assert(info1 == 0 .and. abs(D1(1) - 2.0_wp) < sqrt(epsilon(1.0_wp)), &
            "n=1 results differ for mfi_sgttrf")
    end block

    ! Singular matrix reports info > 0
    block
        real(REAL32) :: D0(2), DL0(1), DU0(1), DU20(0)
        real(REAL32) :: D0_rf(2), DL0_rf(1), DU0_rf(1)
        integer :: IPIV0(2), info0, info0_rf
        D0 = 0.0_wp
        DL0 = 0.0_wp
        DU0 = 0.0_wp
        D0_rf = D0
        DL0_rf = DL0
        DU0_rf = DU0
        call sgttrf(2, DL0_rf, D0_rf, DU0_rf, DU20, IPIV0, info0_rf)
        call mfi_sgttrf(DL0, D0, DU0, DU20, info=info0)
        call assert(info0 == info0_rf .and. info0 > 0, &
            "singular matrix not reported by mfi_sgttrf")
    end block

    ! Short buffers must be rejected
    block
        real(REAL32) :: DL_bad(1), DU_bad(1), DU2_bad(1)
        integer :: IPIV_bad(1)
        DL_bad = 0.0_wp
        DU_bad = 0.0_wp
        DU2_bad = 0.0_wp
        IPIV_bad = 0
        call mfi_sgttrf(DL_bad, D_mfi, DU_mfi, DU2_mfi, info=info_mfi)
        call assert(info_mfi == -1001, "short dl not rejected by mfi_sgttrf")
        call mfi_sgttrf(DL_mfi, D_mfi, DU_bad, DU2_mfi, info=info_mfi)
        call assert(info_mfi == -1001, "short du not rejected by mfi_sgttrf")
        call mfi_sgttrf(DL_mfi, D_mfi, DU_mfi, DU2_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short du2 not rejected by mfi_sgttrf")
        call mfi_sgttrf(DL_mfi, D_mfi, DU_mfi, DU2_mfi, IPIV_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short ipiv not rejected by mfi_sgttrf")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dgttrf_gpu
    use f77_lapack, only: dgttrf, f77_gttrf
    use mfi_blas
    use mfi_lapack, only: mfi_gttrf, mfi_dgttrf

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    real(REAL64) :: DL(N-1), D(N), DU(N-1), DU2(N-2)
    real(REAL64) :: DL_rf(N-1), D_rf(N), DU_rf(N-1), DU2_rf(N-2)
    real(REAL64) :: DL_mfi(N-1), D_mfi(N), DU_mfi(N-1), DU2_mfi(N-2)
    integer :: IPIV(N), IPIV_rf(N), IPIV_mfi(N)
    integer :: info_rf, info_mfi, i

    call mfi_force_gpu()

    ! Tridiagonal matrix that forces row interchanges (|dl| > |d|)
    DL = -10.0_wp
    D = 1.0_wp
    DU = [1.0_wp, 2.0_wp, 3.0_wp]

    ! Test f77 interface (DU2 with a sentinel so a missing write is visible)
    DL_rf = DL
    D_rf = D
    DU_rf = DU
    DU2_rf = -1234.0_wp
    call dgttrf(N, DL_rf, D_rf, DU_rf, DU2_rf, IPIV_rf, info_rf)
    call assert(info_rf == 0, "f77 dgttrf failed")
    call assert(any(IPIV_rf /= [(i, i=1,N)]), "reference did not pivot")
    call assert(any(DU2_rf /= -1234.0_wp), "reference did not write DU2")

    ! Test mfi interface (ipiv omitted)
    DL_mfi = DL
    D_mfi = D
    DU_mfi = DU
    DU2_mfi = -1234.0_wp
    call mfi_dgttrf(DL_mfi, D_mfi, DU_mfi, DU2_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(DL_mfi - DL_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(DU_mfi - DU_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(DU2_mfi - DU2_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dgttrf")

    ! Test mfi interface (full form, ipiv present)
    DL_mfi = DL
    D_mfi = D
    DU_mfi = DU
    DU2_mfi = -1234.0_wp
    IPIV_mfi = 0
    call mfi_gttrf(DL_mfi, D_mfi, DU_mfi, DU2_mfi, IPIV_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(DL_mfi - DL_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(DU_mfi - DU_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(DU2_mfi - DU2_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(IPIV_mfi == IPIV_rf), &
                "different results for mfi_gttrf with ipiv")

    ! n=1 (empty off-diagonals)
    block
        real(REAL64) :: D1(1), DL0(0), DU0(0), DU20(0)
        integer :: info1
        D1 = 2.0_wp
        call mfi_dgttrf(DL0, D1, DU0, DU20, info=info1)
        call assert(info1 == 0 .and. abs(D1(1) - 2.0_wp) < sqrt(epsilon(1.0_wp)), &
            "n=1 results differ for mfi_dgttrf")
    end block

    ! Singular matrix reports info > 0
    block
        real(REAL64) :: D0(2), DL0(1), DU0(1), DU20(0)
        real(REAL64) :: D0_rf(2), DL0_rf(1), DU0_rf(1)
        integer :: IPIV0(2), info0, info0_rf
        D0 = 0.0_wp
        DL0 = 0.0_wp
        DU0 = 0.0_wp
        D0_rf = D0
        DL0_rf = DL0
        DU0_rf = DU0
        call dgttrf(2, DL0_rf, D0_rf, DU0_rf, DU20, IPIV0, info0_rf)
        call mfi_dgttrf(DL0, D0, DU0, DU20, info=info0)
        call assert(info0 == info0_rf .and. info0 > 0, &
            "singular matrix not reported by mfi_dgttrf")
    end block

    ! Short buffers must be rejected
    block
        real(REAL64) :: DL_bad(1), DU_bad(1), DU2_bad(1)
        integer :: IPIV_bad(1)
        DL_bad = 0.0_wp
        DU_bad = 0.0_wp
        DU2_bad = 0.0_wp
        IPIV_bad = 0
        call mfi_dgttrf(DL_bad, D_mfi, DU_mfi, DU2_mfi, info=info_mfi)
        call assert(info_mfi == -1001, "short dl not rejected by mfi_dgttrf")
        call mfi_dgttrf(DL_mfi, D_mfi, DU_bad, DU2_mfi, info=info_mfi)
        call assert(info_mfi == -1001, "short du not rejected by mfi_dgttrf")
        call mfi_dgttrf(DL_mfi, D_mfi, DU_mfi, DU2_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short du2 not rejected by mfi_dgttrf")
        call mfi_dgttrf(DL_mfi, D_mfi, DU_mfi, DU2_mfi, IPIV_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short ipiv not rejected by mfi_dgttrf")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_cgttrf_gpu
    use f77_lapack, only: cgttrf, f77_gttrf
    use mfi_blas
    use mfi_lapack, only: mfi_gttrf, mfi_cgttrf

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    complex(REAL32) :: DL(N-1), D(N), DU(N-1), DU2(N-2)
    complex(REAL32) :: DL_rf(N-1), D_rf(N), DU_rf(N-1), DU2_rf(N-2)
    complex(REAL32) :: DL_mfi(N-1), D_mfi(N), DU_mfi(N-1), DU2_mfi(N-2)
    integer :: IPIV(N), IPIV_rf(N), IPIV_mfi(N)
    integer :: info_rf, info_mfi, i

    call mfi_force_gpu()

    ! Tridiagonal matrix that forces row interchanges (|dl| > |d|)
    DL = -10.0_wp
    D = 1.0_wp
    DU = [1.0_wp, 2.0_wp, 3.0_wp]

    ! Test f77 interface (DU2 with a sentinel so a missing write is visible)
    DL_rf = DL
    D_rf = D
    DU_rf = DU
    DU2_rf = -1234.0_wp
    call cgttrf(N, DL_rf, D_rf, DU_rf, DU2_rf, IPIV_rf, info_rf)
    call assert(info_rf == 0, "f77 cgttrf failed")
    call assert(any(IPIV_rf /= [(i, i=1,N)]), "reference did not pivot")
    call assert(any(DU2_rf /= -1234.0_wp), "reference did not write DU2")

    ! Test mfi interface (ipiv omitted)
    DL_mfi = DL
    D_mfi = D
    DU_mfi = DU
    DU2_mfi = -1234.0_wp
    call mfi_cgttrf(DL_mfi, D_mfi, DU_mfi, DU2_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(DL_mfi - DL_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(DU_mfi - DU_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(DU2_mfi - DU2_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_cgttrf")

    ! Test mfi interface (full form, ipiv present)
    DL_mfi = DL
    D_mfi = D
    DU_mfi = DU
    DU2_mfi = -1234.0_wp
    IPIV_mfi = 0
    call mfi_gttrf(DL_mfi, D_mfi, DU_mfi, DU2_mfi, IPIV_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(DL_mfi - DL_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(DU_mfi - DU_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(DU2_mfi - DU2_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(IPIV_mfi == IPIV_rf), &
                "different results for mfi_gttrf with ipiv")

    ! n=1 (empty off-diagonals)
    block
        complex(REAL32) :: D1(1), DL0(0), DU0(0), DU20(0)
        integer :: info1
        D1 = 2.0_wp
        call mfi_cgttrf(DL0, D1, DU0, DU20, info=info1)
        call assert(info1 == 0 .and. abs(D1(1) - 2.0_wp) < sqrt(epsilon(1.0_wp)), &
            "n=1 results differ for mfi_cgttrf")
    end block

    ! Singular matrix reports info > 0
    block
        complex(REAL32) :: D0(2), DL0(1), DU0(1), DU20(0)
        complex(REAL32) :: D0_rf(2), DL0_rf(1), DU0_rf(1)
        integer :: IPIV0(2), info0, info0_rf
        D0 = 0.0_wp
        DL0 = 0.0_wp
        DU0 = 0.0_wp
        D0_rf = D0
        DL0_rf = DL0
        DU0_rf = DU0
        call cgttrf(2, DL0_rf, D0_rf, DU0_rf, DU20, IPIV0, info0_rf)
        call mfi_cgttrf(DL0, D0, DU0, DU20, info=info0)
        call assert(info0 == info0_rf .and. info0 > 0, &
            "singular matrix not reported by mfi_cgttrf")
    end block

    ! Short buffers must be rejected
    block
        complex(REAL32) :: DL_bad(1), DU_bad(1), DU2_bad(1)
        integer :: IPIV_bad(1)
        DL_bad = 0.0_wp
        DU_bad = 0.0_wp
        DU2_bad = 0.0_wp
        IPIV_bad = 0
        call mfi_cgttrf(DL_bad, D_mfi, DU_mfi, DU2_mfi, info=info_mfi)
        call assert(info_mfi == -1001, "short dl not rejected by mfi_cgttrf")
        call mfi_cgttrf(DL_mfi, D_mfi, DU_bad, DU2_mfi, info=info_mfi)
        call assert(info_mfi == -1001, "short du not rejected by mfi_cgttrf")
        call mfi_cgttrf(DL_mfi, D_mfi, DU_mfi, DU2_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short du2 not rejected by mfi_cgttrf")
        call mfi_cgttrf(DL_mfi, D_mfi, DU_mfi, DU2_mfi, IPIV_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short ipiv not rejected by mfi_cgttrf")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zgttrf_gpu
    use f77_lapack, only: zgttrf, f77_gttrf
    use mfi_blas
    use mfi_lapack, only: mfi_gttrf, mfi_zgttrf

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    complex(REAL64) :: DL(N-1), D(N), DU(N-1), DU2(N-2)
    complex(REAL64) :: DL_rf(N-1), D_rf(N), DU_rf(N-1), DU2_rf(N-2)
    complex(REAL64) :: DL_mfi(N-1), D_mfi(N), DU_mfi(N-1), DU2_mfi(N-2)
    integer :: IPIV(N), IPIV_rf(N), IPIV_mfi(N)
    integer :: info_rf, info_mfi, i

    call mfi_force_gpu()

    ! Tridiagonal matrix that forces row interchanges (|dl| > |d|)
    DL = -10.0_wp
    D = 1.0_wp
    DU = [1.0_wp, 2.0_wp, 3.0_wp]

    ! Test f77 interface (DU2 with a sentinel so a missing write is visible)
    DL_rf = DL
    D_rf = D
    DU_rf = DU
    DU2_rf = -1234.0_wp
    call zgttrf(N, DL_rf, D_rf, DU_rf, DU2_rf, IPIV_rf, info_rf)
    call assert(info_rf == 0, "f77 zgttrf failed")
    call assert(any(IPIV_rf /= [(i, i=1,N)]), "reference did not pivot")
    call assert(any(DU2_rf /= -1234.0_wp), "reference did not write DU2")

    ! Test mfi interface (ipiv omitted)
    DL_mfi = DL
    D_mfi = D
    DU_mfi = DU
    DU2_mfi = -1234.0_wp
    call mfi_zgttrf(DL_mfi, D_mfi, DU_mfi, DU2_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(DL_mfi - DL_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(DU_mfi - DU_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(DU2_mfi - DU2_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_zgttrf")

    ! Test mfi interface (full form, ipiv present)
    DL_mfi = DL
    D_mfi = D
    DU_mfi = DU
    DU2_mfi = -1234.0_wp
    IPIV_mfi = 0
    call mfi_gttrf(DL_mfi, D_mfi, DU_mfi, DU2_mfi, IPIV_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(DL_mfi - DL_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(DU_mfi - DU_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(DU2_mfi - DU2_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(IPIV_mfi == IPIV_rf), &
                "different results for mfi_gttrf with ipiv")

    ! n=1 (empty off-diagonals)
    block
        complex(REAL64) :: D1(1), DL0(0), DU0(0), DU20(0)
        integer :: info1
        D1 = 2.0_wp
        call mfi_zgttrf(DL0, D1, DU0, DU20, info=info1)
        call assert(info1 == 0 .and. abs(D1(1) - 2.0_wp) < sqrt(epsilon(1.0_wp)), &
            "n=1 results differ for mfi_zgttrf")
    end block

    ! Singular matrix reports info > 0
    block
        complex(REAL64) :: D0(2), DL0(1), DU0(1), DU20(0)
        complex(REAL64) :: D0_rf(2), DL0_rf(1), DU0_rf(1)
        integer :: IPIV0(2), info0, info0_rf
        D0 = 0.0_wp
        DL0 = 0.0_wp
        DU0 = 0.0_wp
        D0_rf = D0
        DL0_rf = DL0
        DU0_rf = DU0
        call zgttrf(2, DL0_rf, D0_rf, DU0_rf, DU20, IPIV0, info0_rf)
        call mfi_zgttrf(DL0, D0, DU0, DU20, info=info0)
        call assert(info0 == info0_rf .and. info0 > 0, &
            "singular matrix not reported by mfi_zgttrf")
    end block

    ! Short buffers must be rejected
    block
        complex(REAL64) :: DL_bad(1), DU_bad(1), DU2_bad(1)
        integer :: IPIV_bad(1)
        DL_bad = 0.0_wp
        DU_bad = 0.0_wp
        DU2_bad = 0.0_wp
        IPIV_bad = 0
        call mfi_zgttrf(DL_bad, D_mfi, DU_mfi, DU2_mfi, info=info_mfi)
        call assert(info_mfi == -1001, "short dl not rejected by mfi_zgttrf")
        call mfi_zgttrf(DL_mfi, D_mfi, DU_bad, DU2_mfi, info=info_mfi)
        call assert(info_mfi == -1001, "short du not rejected by mfi_zgttrf")
        call mfi_zgttrf(DL_mfi, D_mfi, DU_mfi, DU2_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short du2 not rejected by mfi_zgttrf")
        call mfi_zgttrf(DL_mfi, D_mfi, DU_mfi, DU2_mfi, IPIV_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short ipiv not rejected by mfi_zgttrf")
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


