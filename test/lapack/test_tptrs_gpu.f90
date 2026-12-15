  program test_tptrs_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: stptrs, dtptrs, ctptrs, ztptrs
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
 call test_stptrs_gpu 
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
        "testing [31ms[0m mfi_tptrs ([32mGPU[0m) against [31mstptrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dtptrs_gpu 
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
        "testing [32md[0m mfi_tptrs ([32mGPU[0m) against [32mdtptrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ctptrs_gpu 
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
        "testing [34mc[0m mfi_tptrs ([32mGPU[0m) against [34mctptrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ztptrs_gpu 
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
        "testing [33mz[0m mfi_tptrs ([32mGPU[0m) against [33mztptrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_stptrs_gpu
    use f77_lapack, only: stptrs
    use mfi_blas
    use mfi_lapack, only: mfi_tptrs, mfi_stptrs

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3, NRHS = 2, NP = N*(N+1)/2
    real(REAL32) :: AP(NP)
    real(REAL32) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: info_rf, info_mfi, i, j

    call mfi_force_gpu()

    ! Upper triangular packed matrix
    AP = 0.0_wp
    AP(1) = 2.0_wp; AP(2) = cmplx(1.0_wp, -0.5_wp, wp); AP(3) = 3.0_wp
    AP(4) = cmplx(4.0_wp, 1.0_wp, wp); AP(5) = cmplx(5.0_wp, 0.5_wp, wp); AP(6) = 6.0_wp
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = cmplx(real(i+j, wp), real(i-j, wp), wp)
        end do
    end do

    ! Test f77 interface
    B_rf = B
    call stptrs('U', 'N', 'N', N, NRHS, AP, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 stptrs failed")

    ! Test mfi interface
    B_mfi = B
    call mfi_stptrs(AP, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_stptrs")

    ! Transposed and lower triangle via the generic entry
    B_rf = B
    call stptrs('L', 'T', 'U', N, NRHS, AP, B_rf, N, info_rf)
    B_mfi = B
    call mfi_tptrs(AP, B_mfi, uplo='L', trans='T', diag='U', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "uplo='L', trans='T' results differ for mfi_tptrs")

    ! Conjugate-transpose for complex (plain transpose for real)
    B_rf = B
    ! 'C' is the conjugate transpose for complex types and a transpose for real
    call stptrs('U', 'C', 'N', N, NRHS, AP, B_rf, N, info_rf)
    B_mfi = B
    call mfi_stptrs(AP, B_mfi, trans='C', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "trans='C' results differ for mfi_stptrs")

    ! ldb > n and extra ap capacity
    block
        integer, parameter :: NX = N + 1
        real(REAL32) :: APX(NP+1), BX(NX,NRHS), BX_rf(NX,NRHS)
        integer :: info_x, info_x_rf
        APX(1:NP) = AP
        APX(NP+1) = -99.0_wp
        BX = -999.0_wp
        BX(1:N,:) = B
        BX_rf = BX
        call stptrs('U', 'N', 'N', N, NRHS, AP, BX_rf, NX, info_x_rf)
        BX = -999.0_wp
        BX(1:N,:) = B
        call mfi_stptrs(APX, BX, info=info_x)
        call assert(info_x == info_x_rf .and. all(abs(BX - BX_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    abs(APX(NP+1) - (-99.0_wp)) < sqrt(epsilon(1.0_wp)), &
                    "ldb > n results differ for mfi_stptrs")
    end block

    ! n=0
    block
        real(REAL32) :: AP0(0), B0(0,NRHS)
        integer :: info0
        call mfi_stptrs(AP0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_stptrs")
    end block

    ! Singular matrix reports info > 0 like the reference
    block
        real(REAL32) :: AP_s(NP), B_s(N,NRHS)
        integer :: info_s, info_s_rf
        AP_s = 0.0_wp
        B_s = 1.0_wp
        call stptrs('U', 'N', 'N', N, NRHS, AP_s, B_s, N, info_s_rf)
        B_mfi = 1.0_wp
        call mfi_stptrs(AP_s, B_mfi, info=info_s)
        call assert(info_s == info_s_rf .and. info_s > 0, &
            "singular matrix not reported by mfi_stptrs")
    end block

    ! Short b and invalid uplo are rejected
    block
        real(REAL32) :: B_bad(1,NRHS)
        integer :: info0
        B_bad = 0.0_wp
        call mfi_stptrs(AP, B_bad, info=info0)
        call assert(info0 == -1001, "short b not rejected by mfi_stptrs")
        call mfi_stptrs(AP, B_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_stptrs")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dtptrs_gpu
    use f77_lapack, only: dtptrs
    use mfi_blas
    use mfi_lapack, only: mfi_tptrs, mfi_dtptrs

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3, NRHS = 2, NP = N*(N+1)/2
    real(REAL64) :: AP(NP)
    real(REAL64) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: info_rf, info_mfi, i, j

    call mfi_force_gpu()

    ! Upper triangular packed matrix
    AP = 0.0_wp
    AP(1) = 2.0_wp; AP(2) = cmplx(1.0_wp, -0.5_wp, wp); AP(3) = 3.0_wp
    AP(4) = cmplx(4.0_wp, 1.0_wp, wp); AP(5) = cmplx(5.0_wp, 0.5_wp, wp); AP(6) = 6.0_wp
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = cmplx(real(i+j, wp), real(i-j, wp), wp)
        end do
    end do

    ! Test f77 interface
    B_rf = B
    call dtptrs('U', 'N', 'N', N, NRHS, AP, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 dtptrs failed")

    ! Test mfi interface
    B_mfi = B
    call mfi_dtptrs(AP, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dtptrs")

    ! Transposed and lower triangle via the generic entry
    B_rf = B
    call dtptrs('L', 'T', 'U', N, NRHS, AP, B_rf, N, info_rf)
    B_mfi = B
    call mfi_tptrs(AP, B_mfi, uplo='L', trans='T', diag='U', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "uplo='L', trans='T' results differ for mfi_tptrs")

    ! Conjugate-transpose for complex (plain transpose for real)
    B_rf = B
    ! 'C' is the conjugate transpose for complex types and a transpose for real
    call dtptrs('U', 'C', 'N', N, NRHS, AP, B_rf, N, info_rf)
    B_mfi = B
    call mfi_dtptrs(AP, B_mfi, trans='C', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "trans='C' results differ for mfi_dtptrs")

    ! ldb > n and extra ap capacity
    block
        integer, parameter :: NX = N + 1
        real(REAL64) :: APX(NP+1), BX(NX,NRHS), BX_rf(NX,NRHS)
        integer :: info_x, info_x_rf
        APX(1:NP) = AP
        APX(NP+1) = -99.0_wp
        BX = -999.0_wp
        BX(1:N,:) = B
        BX_rf = BX
        call dtptrs('U', 'N', 'N', N, NRHS, AP, BX_rf, NX, info_x_rf)
        BX = -999.0_wp
        BX(1:N,:) = B
        call mfi_dtptrs(APX, BX, info=info_x)
        call assert(info_x == info_x_rf .and. all(abs(BX - BX_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    abs(APX(NP+1) - (-99.0_wp)) < sqrt(epsilon(1.0_wp)), &
                    "ldb > n results differ for mfi_dtptrs")
    end block

    ! n=0
    block
        real(REAL64) :: AP0(0), B0(0,NRHS)
        integer :: info0
        call mfi_dtptrs(AP0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_dtptrs")
    end block

    ! Singular matrix reports info > 0 like the reference
    block
        real(REAL64) :: AP_s(NP), B_s(N,NRHS)
        integer :: info_s, info_s_rf
        AP_s = 0.0_wp
        B_s = 1.0_wp
        call dtptrs('U', 'N', 'N', N, NRHS, AP_s, B_s, N, info_s_rf)
        B_mfi = 1.0_wp
        call mfi_dtptrs(AP_s, B_mfi, info=info_s)
        call assert(info_s == info_s_rf .and. info_s > 0, &
            "singular matrix not reported by mfi_dtptrs")
    end block

    ! Short b and invalid uplo are rejected
    block
        real(REAL64) :: B_bad(1,NRHS)
        integer :: info0
        B_bad = 0.0_wp
        call mfi_dtptrs(AP, B_bad, info=info0)
        call assert(info0 == -1001, "short b not rejected by mfi_dtptrs")
        call mfi_dtptrs(AP, B_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_dtptrs")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_ctptrs_gpu
    use f77_lapack, only: ctptrs
    use mfi_blas
    use mfi_lapack, only: mfi_tptrs, mfi_ctptrs

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3, NRHS = 2, NP = N*(N+1)/2
    complex(REAL32) :: AP(NP)
    complex(REAL32) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: info_rf, info_mfi, i, j

    call mfi_force_gpu()

    ! Upper triangular packed matrix
    AP = 0.0_wp
    AP(1) = 2.0_wp; AP(2) = cmplx(1.0_wp, -0.5_wp, wp); AP(3) = 3.0_wp
    AP(4) = cmplx(4.0_wp, 1.0_wp, wp); AP(5) = cmplx(5.0_wp, 0.5_wp, wp); AP(6) = 6.0_wp
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = cmplx(real(i+j, wp), real(i-j, wp), wp)
        end do
    end do

    ! Test f77 interface
    B_rf = B
    call ctptrs('U', 'N', 'N', N, NRHS, AP, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 ctptrs failed")

    ! Test mfi interface
    B_mfi = B
    call mfi_ctptrs(AP, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_ctptrs")

    ! Transposed and lower triangle via the generic entry
    B_rf = B
    call ctptrs('L', 'T', 'U', N, NRHS, AP, B_rf, N, info_rf)
    B_mfi = B
    call mfi_tptrs(AP, B_mfi, uplo='L', trans='T', diag='U', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "uplo='L', trans='T' results differ for mfi_tptrs")

    ! Conjugate-transpose for complex (plain transpose for real)
    B_rf = B
    ! 'C' is the conjugate transpose for complex types and a transpose for real
    call ctptrs('U', 'C', 'N', N, NRHS, AP, B_rf, N, info_rf)
    B_mfi = B
    call mfi_ctptrs(AP, B_mfi, trans='C', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "trans='C' results differ for mfi_ctptrs")

    ! ldb > n and extra ap capacity
    block
        integer, parameter :: NX = N + 1
        complex(REAL32) :: APX(NP+1), BX(NX,NRHS), BX_rf(NX,NRHS)
        integer :: info_x, info_x_rf
        APX(1:NP) = AP
        APX(NP+1) = -99.0_wp
        BX = -999.0_wp
        BX(1:N,:) = B
        BX_rf = BX
        call ctptrs('U', 'N', 'N', N, NRHS, AP, BX_rf, NX, info_x_rf)
        BX = -999.0_wp
        BX(1:N,:) = B
        call mfi_ctptrs(APX, BX, info=info_x)
        call assert(info_x == info_x_rf .and. all(abs(BX - BX_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    abs(APX(NP+1) - (-99.0_wp)) < sqrt(epsilon(1.0_wp)), &
                    "ldb > n results differ for mfi_ctptrs")
    end block

    ! n=0
    block
        complex(REAL32) :: AP0(0), B0(0,NRHS)
        integer :: info0
        call mfi_ctptrs(AP0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_ctptrs")
    end block

    ! Singular matrix reports info > 0 like the reference
    block
        complex(REAL32) :: AP_s(NP), B_s(N,NRHS)
        integer :: info_s, info_s_rf
        AP_s = 0.0_wp
        B_s = 1.0_wp
        call ctptrs('U', 'N', 'N', N, NRHS, AP_s, B_s, N, info_s_rf)
        B_mfi = 1.0_wp
        call mfi_ctptrs(AP_s, B_mfi, info=info_s)
        call assert(info_s == info_s_rf .and. info_s > 0, &
            "singular matrix not reported by mfi_ctptrs")
    end block

    ! Short b and invalid uplo are rejected
    block
        complex(REAL32) :: B_bad(1,NRHS)
        integer :: info0
        B_bad = 0.0_wp
        call mfi_ctptrs(AP, B_bad, info=info0)
        call assert(info0 == -1001, "short b not rejected by mfi_ctptrs")
        call mfi_ctptrs(AP, B_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_ctptrs")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_ztptrs_gpu
    use f77_lapack, only: ztptrs
    use mfi_blas
    use mfi_lapack, only: mfi_tptrs, mfi_ztptrs

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3, NRHS = 2, NP = N*(N+1)/2
    complex(REAL64) :: AP(NP)
    complex(REAL64) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: info_rf, info_mfi, i, j

    call mfi_force_gpu()

    ! Upper triangular packed matrix
    AP = 0.0_wp
    AP(1) = 2.0_wp; AP(2) = cmplx(1.0_wp, -0.5_wp, wp); AP(3) = 3.0_wp
    AP(4) = cmplx(4.0_wp, 1.0_wp, wp); AP(5) = cmplx(5.0_wp, 0.5_wp, wp); AP(6) = 6.0_wp
    do j = 1, NRHS
        do i = 1, N
            B(i,j) = cmplx(real(i+j, wp), real(i-j, wp), wp)
        end do
    end do

    ! Test f77 interface
    B_rf = B
    call ztptrs('U', 'N', 'N', N, NRHS, AP, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 ztptrs failed")

    ! Test mfi interface
    B_mfi = B
    call mfi_ztptrs(AP, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_ztptrs")

    ! Transposed and lower triangle via the generic entry
    B_rf = B
    call ztptrs('L', 'T', 'U', N, NRHS, AP, B_rf, N, info_rf)
    B_mfi = B
    call mfi_tptrs(AP, B_mfi, uplo='L', trans='T', diag='U', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "uplo='L', trans='T' results differ for mfi_tptrs")

    ! Conjugate-transpose for complex (plain transpose for real)
    B_rf = B
    ! 'C' is the conjugate transpose for complex types and a transpose for real
    call ztptrs('U', 'C', 'N', N, NRHS, AP, B_rf, N, info_rf)
    B_mfi = B
    call mfi_ztptrs(AP, B_mfi, trans='C', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "trans='C' results differ for mfi_ztptrs")

    ! ldb > n and extra ap capacity
    block
        integer, parameter :: NX = N + 1
        complex(REAL64) :: APX(NP+1), BX(NX,NRHS), BX_rf(NX,NRHS)
        integer :: info_x, info_x_rf
        APX(1:NP) = AP
        APX(NP+1) = -99.0_wp
        BX = -999.0_wp
        BX(1:N,:) = B
        BX_rf = BX
        call ztptrs('U', 'N', 'N', N, NRHS, AP, BX_rf, NX, info_x_rf)
        BX = -999.0_wp
        BX(1:N,:) = B
        call mfi_ztptrs(APX, BX, info=info_x)
        call assert(info_x == info_x_rf .and. all(abs(BX - BX_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    abs(APX(NP+1) - (-99.0_wp)) < sqrt(epsilon(1.0_wp)), &
                    "ldb > n results differ for mfi_ztptrs")
    end block

    ! n=0
    block
        complex(REAL64) :: AP0(0), B0(0,NRHS)
        integer :: info0
        call mfi_ztptrs(AP0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_ztptrs")
    end block

    ! Singular matrix reports info > 0 like the reference
    block
        complex(REAL64) :: AP_s(NP), B_s(N,NRHS)
        integer :: info_s, info_s_rf
        AP_s = 0.0_wp
        B_s = 1.0_wp
        call ztptrs('U', 'N', 'N', N, NRHS, AP_s, B_s, N, info_s_rf)
        B_mfi = 1.0_wp
        call mfi_ztptrs(AP_s, B_mfi, info=info_s)
        call assert(info_s == info_s_rf .and. info_s > 0, &
            "singular matrix not reported by mfi_ztptrs")
    end block

    ! Short b and invalid uplo are rejected
    block
        complex(REAL64) :: B_bad(1,NRHS)
        integer :: info0
        B_bad = 0.0_wp
        call mfi_ztptrs(AP, B_bad, info=info0)
        call assert(info0 == -1001, "short b not rejected by mfi_ztptrs")
        call mfi_ztptrs(AP, B_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_ztptrs")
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


