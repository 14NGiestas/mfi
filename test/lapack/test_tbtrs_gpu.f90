  program test_tbtrs_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: stbtrs, dtbtrs, ctbtrs, ztbtrs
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
 call test_stbtrs_gpu 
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
        "testing [31ms[0m mfi_tbtrs ([32mGPU[0m) against [31mstbtrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dtbtrs_gpu 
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
        "testing [32md[0m mfi_tbtrs ([32mGPU[0m) against [32mdtbtrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ctbtrs_gpu 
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
        "testing [34mc[0m mfi_tbtrs ([32mGPU[0m) against [34mctbtrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ztbtrs_gpu 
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
        "testing [33mz[0m mfi_tbtrs ([32mGPU[0m) against [33mztbtrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_stbtrs_gpu
    use f77_lapack, only: stbtrs
    use mfi_blas
    use mfi_lapack, only: mfi_tbtrs, mfi_stbtrs

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, KD = 1, NRHS = 2
    real(REAL32), parameter :: tol = sqrt(epsilon(1.0_wp))
    real(REAL32) :: AB(KD+1,N)
    real(REAL32) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Upper triangular banded matrix (kd=1): diagonal 4, superdiagonal -1
    AB = 0.0_wp
    AB(1,2:N) = -1.0_wp   ! superdiagonal
    AB(2,:)   =  4.0_wp   ! diagonal
    B = reshape([1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp, &
                 -1.0_wp, 0.5_wp, 2.0_wp, 1.0_wp], [N,NRHS])

    ! Reference: f77 interface
    B_rf = B
    call stbtrs('U', 'N', 'N', N, KD, NRHS, AB, KD+1, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 stbtrs failed")

    ! MFI specific entry
    B_mfi = B
    call mfi_stbtrs(AB, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < tol), &
                "different results for mfi_stbtrs")

    ! Generic entry point
    B_mfi = B
    call mfi_tbtrs(AB, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < tol), &
                "different results for mfi_tbtrs")

    ! Lower triangle
    block
        real(REAL32) :: AB_L(KD+1,N)
        AB_L = 0.0_wp
        AB_L(1,:)     = 4.0_wp   ! diagonal
        AB_L(2,1:N-1) = -0.5_wp  ! subdiagonal
        B_rf = B
        call stbtrs('L', 'N', 'N', N, KD, NRHS, AB_L, KD+1, B_rf, N, info_rf)
        call assert(info_rf == 0, "f77 stbtrs failed (uplo='L')")
        B_mfi = B
        call mfi_stbtrs(AB_L, B_mfi, uplo='L', info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < tol), &
                    "uplo='L' results differ for mfi_stbtrs")
    end block

    ! Transpose (and conjugate-transpose for complex / transpose for real)
    B_rf = B
    call stbtrs('U', 'T', 'N', N, KD, NRHS, AB, KD+1, B_rf, N, info_rf)
    B_mfi = B
    call mfi_stbtrs(AB, B_mfi, trans='T', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < tol), &
                "trans='T' results differ for mfi_stbtrs")

    B_rf = B
    call stbtrs('U', 'C', 'N', N, KD, NRHS, AB, KD+1, B_rf, N, info_rf)
    B_mfi = B
    call mfi_stbtrs(AB, B_mfi, trans='C', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < tol), &
                "trans='C' results differ for mfi_stbtrs")

    ! Unit diagonal
    B_rf = B
    call stbtrs('U', 'N', 'U', N, KD, NRHS, AB, KD+1, B_rf, N, info_rf)
    B_mfi = B
    call mfi_stbtrs(AB, B_mfi, diag='U', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < tol), &
                "diag='U' results differ for mfi_stbtrs")

    ! ldb > n
    block
        integer, parameter :: NX = N + 1
        real(REAL32) :: BX(NX,NRHS), BX_rf(NX,NRHS)
        BX = -999.0_wp
        BX(1:N,:) = B
        BX_rf = BX
        call stbtrs('U', 'N', 'N', N, KD, NRHS, AB, KD+1, BX_rf, NX, info_rf)
        BX = -999.0_wp
        BX(1:N,:) = B
        call mfi_stbtrs(AB, BX, info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(BX - BX_rf) < tol), &
                    "ldb > n results differ for mfi_stbtrs")
    end block

    ! Empty problems
    block
        real(REAL32) :: AB0(0,0), AB_bad(0,2), B0(1,0)
        real(REAL32) :: B_N0(N,0)
        integer :: info0
        call mfi_stbtrs(AB0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_stbtrs")
        call mfi_stbtrs(AB, B_N0, info=info0)
        call assert(info0 == 0, "nrhs=0 should succeed for mfi_stbtrs")
        call mfi_stbtrs(AB_bad, B, info=info0)
        call assert(info0 == -1001, "empty band with n>0 not rejected by mfi_stbtrs")
    end block

    ! Singular matrix reports info > 0 like the reference
    block
        real(REAL32) :: AB_s(KD+1,N), B_s(N,NRHS)
        integer :: info_s, info_s_rf
        AB_s = 0.0_wp
        B_s = 1.0_wp
        call stbtrs('U', 'N', 'N', N, KD, NRHS, AB_s, KD+1, B_s, N, info_s_rf)
        B_mfi = 1.0_wp
        call mfi_stbtrs(AB_s, B_mfi, info=info_s)
        call assert(info_s == info_s_rf .and. info_s > 0, &
            "singular matrix not reported by mfi_stbtrs")
    end block

    ! Short b and invalid selectors are rejected
    block
        real(REAL32) :: B_bad(1,NRHS)
        integer :: info_bad
        B_bad = 0.0_wp
        call mfi_stbtrs(AB, B_bad, info=info_bad)
        call assert(info_bad == -1001, "short b not rejected by mfi_stbtrs")
        call mfi_stbtrs(AB, B_mfi, uplo='X', info=info_bad)
        call assert(info_bad == -1001, "invalid uplo not rejected by mfi_stbtrs")
        call mfi_stbtrs(AB, B_mfi, trans='X', info=info_bad)
        call assert(info_bad == -1001, "invalid trans not rejected by mfi_stbtrs")
        call mfi_stbtrs(AB, B_mfi, diag='X', info=info_bad)
        call assert(info_bad == -1001, "invalid diag not rejected by mfi_stbtrs")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dtbtrs_gpu
    use f77_lapack, only: dtbtrs
    use mfi_blas
    use mfi_lapack, only: mfi_tbtrs, mfi_dtbtrs

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, KD = 1, NRHS = 2
    real(REAL64), parameter :: tol = sqrt(epsilon(1.0_wp))
    real(REAL64) :: AB(KD+1,N)
    real(REAL64) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Upper triangular banded matrix (kd=1): diagonal 4, superdiagonal -1
    AB = 0.0_wp
    AB(1,2:N) = -1.0_wp   ! superdiagonal
    AB(2,:)   =  4.0_wp   ! diagonal
    B = reshape([1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp, &
                 -1.0_wp, 0.5_wp, 2.0_wp, 1.0_wp], [N,NRHS])

    ! Reference: f77 interface
    B_rf = B
    call dtbtrs('U', 'N', 'N', N, KD, NRHS, AB, KD+1, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 dtbtrs failed")

    ! MFI specific entry
    B_mfi = B
    call mfi_dtbtrs(AB, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < tol), &
                "different results for mfi_dtbtrs")

    ! Generic entry point
    B_mfi = B
    call mfi_tbtrs(AB, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < tol), &
                "different results for mfi_tbtrs")

    ! Lower triangle
    block
        real(REAL64) :: AB_L(KD+1,N)
        AB_L = 0.0_wp
        AB_L(1,:)     = 4.0_wp   ! diagonal
        AB_L(2,1:N-1) = -0.5_wp  ! subdiagonal
        B_rf = B
        call dtbtrs('L', 'N', 'N', N, KD, NRHS, AB_L, KD+1, B_rf, N, info_rf)
        call assert(info_rf == 0, "f77 dtbtrs failed (uplo='L')")
        B_mfi = B
        call mfi_dtbtrs(AB_L, B_mfi, uplo='L', info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < tol), &
                    "uplo='L' results differ for mfi_dtbtrs")
    end block

    ! Transpose (and conjugate-transpose for complex / transpose for real)
    B_rf = B
    call dtbtrs('U', 'T', 'N', N, KD, NRHS, AB, KD+1, B_rf, N, info_rf)
    B_mfi = B
    call mfi_dtbtrs(AB, B_mfi, trans='T', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < tol), &
                "trans='T' results differ for mfi_dtbtrs")

    B_rf = B
    call dtbtrs('U', 'C', 'N', N, KD, NRHS, AB, KD+1, B_rf, N, info_rf)
    B_mfi = B
    call mfi_dtbtrs(AB, B_mfi, trans='C', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < tol), &
                "trans='C' results differ for mfi_dtbtrs")

    ! Unit diagonal
    B_rf = B
    call dtbtrs('U', 'N', 'U', N, KD, NRHS, AB, KD+1, B_rf, N, info_rf)
    B_mfi = B
    call mfi_dtbtrs(AB, B_mfi, diag='U', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < tol), &
                "diag='U' results differ for mfi_dtbtrs")

    ! ldb > n
    block
        integer, parameter :: NX = N + 1
        real(REAL64) :: BX(NX,NRHS), BX_rf(NX,NRHS)
        BX = -999.0_wp
        BX(1:N,:) = B
        BX_rf = BX
        call dtbtrs('U', 'N', 'N', N, KD, NRHS, AB, KD+1, BX_rf, NX, info_rf)
        BX = -999.0_wp
        BX(1:N,:) = B
        call mfi_dtbtrs(AB, BX, info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(BX - BX_rf) < tol), &
                    "ldb > n results differ for mfi_dtbtrs")
    end block

    ! Empty problems
    block
        real(REAL64) :: AB0(0,0), AB_bad(0,2), B0(1,0)
        real(REAL64) :: B_N0(N,0)
        integer :: info0
        call mfi_dtbtrs(AB0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_dtbtrs")
        call mfi_dtbtrs(AB, B_N0, info=info0)
        call assert(info0 == 0, "nrhs=0 should succeed for mfi_dtbtrs")
        call mfi_dtbtrs(AB_bad, B, info=info0)
        call assert(info0 == -1001, "empty band with n>0 not rejected by mfi_dtbtrs")
    end block

    ! Singular matrix reports info > 0 like the reference
    block
        real(REAL64) :: AB_s(KD+1,N), B_s(N,NRHS)
        integer :: info_s, info_s_rf
        AB_s = 0.0_wp
        B_s = 1.0_wp
        call dtbtrs('U', 'N', 'N', N, KD, NRHS, AB_s, KD+1, B_s, N, info_s_rf)
        B_mfi = 1.0_wp
        call mfi_dtbtrs(AB_s, B_mfi, info=info_s)
        call assert(info_s == info_s_rf .and. info_s > 0, &
            "singular matrix not reported by mfi_dtbtrs")
    end block

    ! Short b and invalid selectors are rejected
    block
        real(REAL64) :: B_bad(1,NRHS)
        integer :: info_bad
        B_bad = 0.0_wp
        call mfi_dtbtrs(AB, B_bad, info=info_bad)
        call assert(info_bad == -1001, "short b not rejected by mfi_dtbtrs")
        call mfi_dtbtrs(AB, B_mfi, uplo='X', info=info_bad)
        call assert(info_bad == -1001, "invalid uplo not rejected by mfi_dtbtrs")
        call mfi_dtbtrs(AB, B_mfi, trans='X', info=info_bad)
        call assert(info_bad == -1001, "invalid trans not rejected by mfi_dtbtrs")
        call mfi_dtbtrs(AB, B_mfi, diag='X', info=info_bad)
        call assert(info_bad == -1001, "invalid diag not rejected by mfi_dtbtrs")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_ctbtrs_gpu
    use f77_lapack, only: ctbtrs
    use mfi_blas
    use mfi_lapack, only: mfi_tbtrs, mfi_ctbtrs

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, KD = 1, NRHS = 2
    real(REAL32), parameter :: tol = sqrt(epsilon(1.0_wp))
    complex(REAL32) :: AB(KD+1,N)
    complex(REAL32) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Upper triangular banded matrix (kd=1): diagonal 4, superdiagonal -1
    AB = 0.0_wp
    AB(1,2:N) = -1.0_wp   ! superdiagonal
    AB(2,:)   =  4.0_wp   ! diagonal
    B = reshape([1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp, &
                 -1.0_wp, 0.5_wp, 2.0_wp, 1.0_wp], [N,NRHS])

    ! Reference: f77 interface
    B_rf = B
    call ctbtrs('U', 'N', 'N', N, KD, NRHS, AB, KD+1, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 ctbtrs failed")

    ! MFI specific entry
    B_mfi = B
    call mfi_ctbtrs(AB, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < tol), &
                "different results for mfi_ctbtrs")

    ! Generic entry point
    B_mfi = B
    call mfi_tbtrs(AB, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < tol), &
                "different results for mfi_tbtrs")

    ! Lower triangle
    block
        complex(REAL32) :: AB_L(KD+1,N)
        AB_L = 0.0_wp
        AB_L(1,:)     = 4.0_wp   ! diagonal
        AB_L(2,1:N-1) = -0.5_wp  ! subdiagonal
        B_rf = B
        call ctbtrs('L', 'N', 'N', N, KD, NRHS, AB_L, KD+1, B_rf, N, info_rf)
        call assert(info_rf == 0, "f77 ctbtrs failed (uplo='L')")
        B_mfi = B
        call mfi_ctbtrs(AB_L, B_mfi, uplo='L', info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < tol), &
                    "uplo='L' results differ for mfi_ctbtrs")
    end block

    ! Transpose (and conjugate-transpose for complex / transpose for real)
    B_rf = B
    call ctbtrs('U', 'T', 'N', N, KD, NRHS, AB, KD+1, B_rf, N, info_rf)
    B_mfi = B
    call mfi_ctbtrs(AB, B_mfi, trans='T', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < tol), &
                "trans='T' results differ for mfi_ctbtrs")

    B_rf = B
    call ctbtrs('U', 'C', 'N', N, KD, NRHS, AB, KD+1, B_rf, N, info_rf)
    B_mfi = B
    call mfi_ctbtrs(AB, B_mfi, trans='C', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < tol), &
                "trans='C' results differ for mfi_ctbtrs")

    ! Unit diagonal
    B_rf = B
    call ctbtrs('U', 'N', 'U', N, KD, NRHS, AB, KD+1, B_rf, N, info_rf)
    B_mfi = B
    call mfi_ctbtrs(AB, B_mfi, diag='U', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < tol), &
                "diag='U' results differ for mfi_ctbtrs")

    ! ldb > n
    block
        integer, parameter :: NX = N + 1
        complex(REAL32) :: BX(NX,NRHS), BX_rf(NX,NRHS)
        BX = -999.0_wp
        BX(1:N,:) = B
        BX_rf = BX
        call ctbtrs('U', 'N', 'N', N, KD, NRHS, AB, KD+1, BX_rf, NX, info_rf)
        BX = -999.0_wp
        BX(1:N,:) = B
        call mfi_ctbtrs(AB, BX, info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(BX - BX_rf) < tol), &
                    "ldb > n results differ for mfi_ctbtrs")
    end block

    ! Empty problems
    block
        complex(REAL32) :: AB0(0,0), AB_bad(0,2), B0(1,0)
        complex(REAL32) :: B_N0(N,0)
        integer :: info0
        call mfi_ctbtrs(AB0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_ctbtrs")
        call mfi_ctbtrs(AB, B_N0, info=info0)
        call assert(info0 == 0, "nrhs=0 should succeed for mfi_ctbtrs")
        call mfi_ctbtrs(AB_bad, B, info=info0)
        call assert(info0 == -1001, "empty band with n>0 not rejected by mfi_ctbtrs")
    end block

    ! Singular matrix reports info > 0 like the reference
    block
        complex(REAL32) :: AB_s(KD+1,N), B_s(N,NRHS)
        integer :: info_s, info_s_rf
        AB_s = 0.0_wp
        B_s = 1.0_wp
        call ctbtrs('U', 'N', 'N', N, KD, NRHS, AB_s, KD+1, B_s, N, info_s_rf)
        B_mfi = 1.0_wp
        call mfi_ctbtrs(AB_s, B_mfi, info=info_s)
        call assert(info_s == info_s_rf .and. info_s > 0, &
            "singular matrix not reported by mfi_ctbtrs")
    end block

    ! Short b and invalid selectors are rejected
    block
        complex(REAL32) :: B_bad(1,NRHS)
        integer :: info_bad
        B_bad = 0.0_wp
        call mfi_ctbtrs(AB, B_bad, info=info_bad)
        call assert(info_bad == -1001, "short b not rejected by mfi_ctbtrs")
        call mfi_ctbtrs(AB, B_mfi, uplo='X', info=info_bad)
        call assert(info_bad == -1001, "invalid uplo not rejected by mfi_ctbtrs")
        call mfi_ctbtrs(AB, B_mfi, trans='X', info=info_bad)
        call assert(info_bad == -1001, "invalid trans not rejected by mfi_ctbtrs")
        call mfi_ctbtrs(AB, B_mfi, diag='X', info=info_bad)
        call assert(info_bad == -1001, "invalid diag not rejected by mfi_ctbtrs")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_ztbtrs_gpu
    use f77_lapack, only: ztbtrs
    use mfi_blas
    use mfi_lapack, only: mfi_tbtrs, mfi_ztbtrs

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, KD = 1, NRHS = 2
    real(REAL64), parameter :: tol = sqrt(epsilon(1.0_wp))
    complex(REAL64) :: AB(KD+1,N)
    complex(REAL64) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Upper triangular banded matrix (kd=1): diagonal 4, superdiagonal -1
    AB = 0.0_wp
    AB(1,2:N) = -1.0_wp   ! superdiagonal
    AB(2,:)   =  4.0_wp   ! diagonal
    B = reshape([1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp, &
                 -1.0_wp, 0.5_wp, 2.0_wp, 1.0_wp], [N,NRHS])

    ! Reference: f77 interface
    B_rf = B
    call ztbtrs('U', 'N', 'N', N, KD, NRHS, AB, KD+1, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 ztbtrs failed")

    ! MFI specific entry
    B_mfi = B
    call mfi_ztbtrs(AB, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < tol), &
                "different results for mfi_ztbtrs")

    ! Generic entry point
    B_mfi = B
    call mfi_tbtrs(AB, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < tol), &
                "different results for mfi_tbtrs")

    ! Lower triangle
    block
        complex(REAL64) :: AB_L(KD+1,N)
        AB_L = 0.0_wp
        AB_L(1,:)     = 4.0_wp   ! diagonal
        AB_L(2,1:N-1) = -0.5_wp  ! subdiagonal
        B_rf = B
        call ztbtrs('L', 'N', 'N', N, KD, NRHS, AB_L, KD+1, B_rf, N, info_rf)
        call assert(info_rf == 0, "f77 ztbtrs failed (uplo='L')")
        B_mfi = B
        call mfi_ztbtrs(AB_L, B_mfi, uplo='L', info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < tol), &
                    "uplo='L' results differ for mfi_ztbtrs")
    end block

    ! Transpose (and conjugate-transpose for complex / transpose for real)
    B_rf = B
    call ztbtrs('U', 'T', 'N', N, KD, NRHS, AB, KD+1, B_rf, N, info_rf)
    B_mfi = B
    call mfi_ztbtrs(AB, B_mfi, trans='T', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < tol), &
                "trans='T' results differ for mfi_ztbtrs")

    B_rf = B
    call ztbtrs('U', 'C', 'N', N, KD, NRHS, AB, KD+1, B_rf, N, info_rf)
    B_mfi = B
    call mfi_ztbtrs(AB, B_mfi, trans='C', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < tol), &
                "trans='C' results differ for mfi_ztbtrs")

    ! Unit diagonal
    B_rf = B
    call ztbtrs('U', 'N', 'U', N, KD, NRHS, AB, KD+1, B_rf, N, info_rf)
    B_mfi = B
    call mfi_ztbtrs(AB, B_mfi, diag='U', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < tol), &
                "diag='U' results differ for mfi_ztbtrs")

    ! ldb > n
    block
        integer, parameter :: NX = N + 1
        complex(REAL64) :: BX(NX,NRHS), BX_rf(NX,NRHS)
        BX = -999.0_wp
        BX(1:N,:) = B
        BX_rf = BX
        call ztbtrs('U', 'N', 'N', N, KD, NRHS, AB, KD+1, BX_rf, NX, info_rf)
        BX = -999.0_wp
        BX(1:N,:) = B
        call mfi_ztbtrs(AB, BX, info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(BX - BX_rf) < tol), &
                    "ldb > n results differ for mfi_ztbtrs")
    end block

    ! Empty problems
    block
        complex(REAL64) :: AB0(0,0), AB_bad(0,2), B0(1,0)
        complex(REAL64) :: B_N0(N,0)
        integer :: info0
        call mfi_ztbtrs(AB0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_ztbtrs")
        call mfi_ztbtrs(AB, B_N0, info=info0)
        call assert(info0 == 0, "nrhs=0 should succeed for mfi_ztbtrs")
        call mfi_ztbtrs(AB_bad, B, info=info0)
        call assert(info0 == -1001, "empty band with n>0 not rejected by mfi_ztbtrs")
    end block

    ! Singular matrix reports info > 0 like the reference
    block
        complex(REAL64) :: AB_s(KD+1,N), B_s(N,NRHS)
        integer :: info_s, info_s_rf
        AB_s = 0.0_wp
        B_s = 1.0_wp
        call ztbtrs('U', 'N', 'N', N, KD, NRHS, AB_s, KD+1, B_s, N, info_s_rf)
        B_mfi = 1.0_wp
        call mfi_ztbtrs(AB_s, B_mfi, info=info_s)
        call assert(info_s == info_s_rf .and. info_s > 0, &
            "singular matrix not reported by mfi_ztbtrs")
    end block

    ! Short b and invalid selectors are rejected
    block
        complex(REAL64) :: B_bad(1,NRHS)
        integer :: info_bad
        B_bad = 0.0_wp
        call mfi_ztbtrs(AB, B_bad, info=info_bad)
        call assert(info_bad == -1001, "short b not rejected by mfi_ztbtrs")
        call mfi_ztbtrs(AB, B_mfi, uplo='X', info=info_bad)
        call assert(info_bad == -1001, "invalid uplo not rejected by mfi_ztbtrs")
        call mfi_ztbtrs(AB, B_mfi, trans='X', info=info_bad)
        call assert(info_bad == -1001, "invalid trans not rejected by mfi_ztbtrs")
        call mfi_ztbtrs(AB, B_mfi, diag='X', info=info_bad)
        call assert(info_bad == -1001, "invalid diag not rejected by mfi_ztbtrs")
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


