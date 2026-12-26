  program test_lantb_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: slantb, dlantb, clantb, zlantb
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
 call test_slantb_gpu 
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
        "testing [31ms[0m mfi_lantb ([32mGPU[0m) against [31mslantb[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dlantb_gpu 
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
        "testing [32md[0m mfi_lantb ([32mGPU[0m) against [32mdlantb[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_clantb_gpu 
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
        "testing [34mc[0m mfi_lantb ([32mGPU[0m) against [34mclantb[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zlantb_gpu 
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
        "testing [33mz[0m mfi_lantb ([32mGPU[0m) against [33mzlantb[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_slantb_gpu
    use f77_lapack, only: slantb
    use mfi_blas
    use mfi_lapack, only: mfi_lantb

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, K = 1, LDAB = K + 1
    real(REAL32) :: r_rf, r_mfi, tol, work(N)
    real(REAL32) :: ABU(LDAB,N), ABL(LDAB,N)
    real(REAL32) :: ABP(LDAB+1,N), AB0(1,N), ABZ(1,0)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Upper triangular band (k=1): ABU(2,j)=A(j,j), ABU(1,j)=A(j-1,j)
    ABU = 0.0_wp
    ABU(2,1) = 4.0_wp; ABU(2,2) = 5.0_wp; ABU(2,3) = 6.0_wp; ABU(2,4) = 7.0_wp
    ABU(1,2) = 1.0_wp; ABU(1,3) = -2.0_wp; ABU(1,4) = 3.0_wp

    r_rf = slantb('1', 'U', 'N', N, K, ABU, LDAB, work)
    r_mfi = mfi_lantb(ABU, k=K)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_lantb")

    r_rf = slantb('I', 'U', 'N', N, K, ABU, LDAB, work)
    r_mfi = mfi_lantb(ABU, k=K, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different infinity-norm for mfi_lantb")

    r_rf = slantb('F', 'U', 'N', N, K, ABU, LDAB, work)
    r_mfi = mfi_lantb(ABU, norm='F')   ! default k = ldab-1
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different Frobenius-norm for mfi_lantb")

    r_rf = slantb('M', 'U', 'U', N, K, ABU, LDAB, work)
    r_mfi = mfi_lantb(ABU, k=K, diag='U', norm='M')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different unit-diag max-norm for mfi_lantb")

    ! Lower triangular band (k=1): ABL(1,j)=A(j,j), ABL(2,j)=A(j+1,j)
    ABL = 0.0_wp
    ABL(1,1) = 2.0_wp; ABL(1,2) = 3.0_wp; ABL(1,3) = 4.0_wp; ABL(1,4) = 5.0_wp
    ABL(2,1) = -1.0_wp; ABL(2,2) = 2.0_wp; ABL(2,3) = -3.0_wp
    r_rf = slantb('1', 'L', 'N', N, K, ABL, LDAB, work)
    r_mfi = mfi_lantb(ABL, k=K, uplo='L')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower 1-norm for mfi_lantb")

    r_rf = slantb('O', 'L', 'N', N, K, ABL, LDAB, work)
    r_mfi = mfi_lantb(ABL, k=K, uplo='L', norm='O')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower one-norm alias for mfi_lantb")

    r_rf = slantb('I', 'L', 'N', N, K, ABL, LDAB, work)
    r_mfi = mfi_lantb(ABL, k=K, uplo='L', norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower infinity-norm for mfi_lantb")

    ! Padded leading dimension: explicit k must be honored (default would be wrong).
    ABP = 0.0_wp
    ABP(2,:) = ABU(2,:)
    ABP(1,:) = ABU(1,:)
    r_rf = slantb('F', 'U', 'N', N, K, ABP, LDAB+1, work)
    r_mfi = mfi_lantb(ABP, k=K, norm='F')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different padded-ldab Frobenius-norm for mfi_lantb")

    ! k=0 (diagonal only).
    AB0 = 0.0_wp
    AB0(1,1) = 2.0_wp; AB0(1,2) = -3.0_wp; AB0(1,3) = 1.0_wp; AB0(1,4) = 4.0_wp
    r_rf = slantb('1', 'U', 'N', N, 0, AB0, 1, work)
    r_mfi = mfi_lantb(AB0, k=0)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different k=0 1-norm for mfi_lantb")

    ! n=0.
    r_mfi = mfi_lantb(ABZ, k=0)
    call assert(abs(r_mfi) <= tol, "n=0 should return 0 for mfi_lantb")

    call mfi_force_cpu()
end subroutine
subroutine test_dlantb_gpu
    use f77_lapack, only: dlantb
    use mfi_blas
    use mfi_lapack, only: mfi_lantb

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, K = 1, LDAB = K + 1
    real(REAL64) :: r_rf, r_mfi, tol, work(N)
    real(REAL64) :: ABU(LDAB,N), ABL(LDAB,N)
    real(REAL64) :: ABP(LDAB+1,N), AB0(1,N), ABZ(1,0)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Upper triangular band (k=1): ABU(2,j)=A(j,j), ABU(1,j)=A(j-1,j)
    ABU = 0.0_wp
    ABU(2,1) = 4.0_wp; ABU(2,2) = 5.0_wp; ABU(2,3) = 6.0_wp; ABU(2,4) = 7.0_wp
    ABU(1,2) = 1.0_wp; ABU(1,3) = -2.0_wp; ABU(1,4) = 3.0_wp

    r_rf = dlantb('1', 'U', 'N', N, K, ABU, LDAB, work)
    r_mfi = mfi_lantb(ABU, k=K)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_lantb")

    r_rf = dlantb('I', 'U', 'N', N, K, ABU, LDAB, work)
    r_mfi = mfi_lantb(ABU, k=K, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different infinity-norm for mfi_lantb")

    r_rf = dlantb('F', 'U', 'N', N, K, ABU, LDAB, work)
    r_mfi = mfi_lantb(ABU, norm='F')   ! default k = ldab-1
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different Frobenius-norm for mfi_lantb")

    r_rf = dlantb('M', 'U', 'U', N, K, ABU, LDAB, work)
    r_mfi = mfi_lantb(ABU, k=K, diag='U', norm='M')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different unit-diag max-norm for mfi_lantb")

    ! Lower triangular band (k=1): ABL(1,j)=A(j,j), ABL(2,j)=A(j+1,j)
    ABL = 0.0_wp
    ABL(1,1) = 2.0_wp; ABL(1,2) = 3.0_wp; ABL(1,3) = 4.0_wp; ABL(1,4) = 5.0_wp
    ABL(2,1) = -1.0_wp; ABL(2,2) = 2.0_wp; ABL(2,3) = -3.0_wp
    r_rf = dlantb('1', 'L', 'N', N, K, ABL, LDAB, work)
    r_mfi = mfi_lantb(ABL, k=K, uplo='L')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower 1-norm for mfi_lantb")

    r_rf = dlantb('O', 'L', 'N', N, K, ABL, LDAB, work)
    r_mfi = mfi_lantb(ABL, k=K, uplo='L', norm='O')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower one-norm alias for mfi_lantb")

    r_rf = dlantb('I', 'L', 'N', N, K, ABL, LDAB, work)
    r_mfi = mfi_lantb(ABL, k=K, uplo='L', norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower infinity-norm for mfi_lantb")

    ! Padded leading dimension: explicit k must be honored (default would be wrong).
    ABP = 0.0_wp
    ABP(2,:) = ABU(2,:)
    ABP(1,:) = ABU(1,:)
    r_rf = dlantb('F', 'U', 'N', N, K, ABP, LDAB+1, work)
    r_mfi = mfi_lantb(ABP, k=K, norm='F')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different padded-ldab Frobenius-norm for mfi_lantb")

    ! k=0 (diagonal only).
    AB0 = 0.0_wp
    AB0(1,1) = 2.0_wp; AB0(1,2) = -3.0_wp; AB0(1,3) = 1.0_wp; AB0(1,4) = 4.0_wp
    r_rf = dlantb('1', 'U', 'N', N, 0, AB0, 1, work)
    r_mfi = mfi_lantb(AB0, k=0)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different k=0 1-norm for mfi_lantb")

    ! n=0.
    r_mfi = mfi_lantb(ABZ, k=0)
    call assert(abs(r_mfi) <= tol, "n=0 should return 0 for mfi_lantb")

    call mfi_force_cpu()
end subroutine
subroutine test_clantb_gpu
    use f77_lapack, only: clantb
    use mfi_blas
    use mfi_lapack, only: mfi_lantb

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, K = 1, LDAB = K + 1
    real(REAL32) :: r_rf, r_mfi, tol, work(N)
    complex(REAL32) :: ABU(LDAB,N), ABL(LDAB,N)
    complex(REAL32) :: ABP(LDAB+1,N), AB0(1,N), ABZ(1,0)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Upper triangular band (k=1): ABU(2,j)=A(j,j), ABU(1,j)=A(j-1,j)
    ABU = 0.0_wp
    ABU(2,1) = 4.0_wp; ABU(2,2) = 5.0_wp; ABU(2,3) = 6.0_wp; ABU(2,4) = 7.0_wp
    ABU(1,2) = 1.0_wp; ABU(1,3) = -2.0_wp; ABU(1,4) = 3.0_wp
    ABU(1,3) = cmplx(-2.0_wp, 0.5_wp, wp)
    ABU(1,4) = cmplx(3.0_wp, -1.0_wp, wp)

    r_rf = clantb('1', 'U', 'N', N, K, ABU, LDAB, work)
    r_mfi = mfi_lantb(ABU, k=K)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_lantb")

    r_rf = clantb('I', 'U', 'N', N, K, ABU, LDAB, work)
    r_mfi = mfi_lantb(ABU, k=K, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different infinity-norm for mfi_lantb")

    r_rf = clantb('F', 'U', 'N', N, K, ABU, LDAB, work)
    r_mfi = mfi_lantb(ABU, norm='F')   ! default k = ldab-1
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different Frobenius-norm for mfi_lantb")

    r_rf = clantb('M', 'U', 'U', N, K, ABU, LDAB, work)
    r_mfi = mfi_lantb(ABU, k=K, diag='U', norm='M')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different unit-diag max-norm for mfi_lantb")

    ! Lower triangular band (k=1): ABL(1,j)=A(j,j), ABL(2,j)=A(j+1,j)
    ABL = 0.0_wp
    ABL(1,1) = 2.0_wp; ABL(1,2) = 3.0_wp; ABL(1,3) = 4.0_wp; ABL(1,4) = 5.0_wp
    ABL(2,1) = -1.0_wp; ABL(2,2) = 2.0_wp; ABL(2,3) = -3.0_wp
    ABL(2,2) = cmplx(2.0_wp, -0.75_wp, wp)
    r_rf = clantb('1', 'L', 'N', N, K, ABL, LDAB, work)
    r_mfi = mfi_lantb(ABL, k=K, uplo='L')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower 1-norm for mfi_lantb")

    r_rf = clantb('O', 'L', 'N', N, K, ABL, LDAB, work)
    r_mfi = mfi_lantb(ABL, k=K, uplo='L', norm='O')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower one-norm alias for mfi_lantb")

    r_rf = clantb('I', 'L', 'N', N, K, ABL, LDAB, work)
    r_mfi = mfi_lantb(ABL, k=K, uplo='L', norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower infinity-norm for mfi_lantb")

    ! Padded leading dimension: explicit k must be honored (default would be wrong).
    ABP = 0.0_wp
    ABP(2,:) = ABU(2,:)
    ABP(1,:) = ABU(1,:)
    r_rf = clantb('F', 'U', 'N', N, K, ABP, LDAB+1, work)
    r_mfi = mfi_lantb(ABP, k=K, norm='F')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different padded-ldab Frobenius-norm for mfi_lantb")

    ! k=0 (diagonal only).
    AB0 = 0.0_wp
    AB0(1,1) = 2.0_wp; AB0(1,2) = -3.0_wp; AB0(1,3) = 1.0_wp; AB0(1,4) = 4.0_wp
    AB0(1,2) = cmplx(-3.0_wp, 1.0_wp, wp)
    r_rf = clantb('1', 'U', 'N', N, 0, AB0, 1, work)
    r_mfi = mfi_lantb(AB0, k=0)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different k=0 1-norm for mfi_lantb")

    ! n=0.
    r_mfi = mfi_lantb(ABZ, k=0)
    call assert(abs(r_mfi) <= tol, "n=0 should return 0 for mfi_lantb")

    call mfi_force_cpu()
end subroutine
subroutine test_zlantb_gpu
    use f77_lapack, only: zlantb
    use mfi_blas
    use mfi_lapack, only: mfi_lantb

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, K = 1, LDAB = K + 1
    real(REAL64) :: r_rf, r_mfi, tol, work(N)
    complex(REAL64) :: ABU(LDAB,N), ABL(LDAB,N)
    complex(REAL64) :: ABP(LDAB+1,N), AB0(1,N), ABZ(1,0)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Upper triangular band (k=1): ABU(2,j)=A(j,j), ABU(1,j)=A(j-1,j)
    ABU = 0.0_wp
    ABU(2,1) = 4.0_wp; ABU(2,2) = 5.0_wp; ABU(2,3) = 6.0_wp; ABU(2,4) = 7.0_wp
    ABU(1,2) = 1.0_wp; ABU(1,3) = -2.0_wp; ABU(1,4) = 3.0_wp
    ABU(1,3) = cmplx(-2.0_wp, 0.5_wp, wp)
    ABU(1,4) = cmplx(3.0_wp, -1.0_wp, wp)

    r_rf = zlantb('1', 'U', 'N', N, K, ABU, LDAB, work)
    r_mfi = mfi_lantb(ABU, k=K)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_lantb")

    r_rf = zlantb('I', 'U', 'N', N, K, ABU, LDAB, work)
    r_mfi = mfi_lantb(ABU, k=K, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different infinity-norm for mfi_lantb")

    r_rf = zlantb('F', 'U', 'N', N, K, ABU, LDAB, work)
    r_mfi = mfi_lantb(ABU, norm='F')   ! default k = ldab-1
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different Frobenius-norm for mfi_lantb")

    r_rf = zlantb('M', 'U', 'U', N, K, ABU, LDAB, work)
    r_mfi = mfi_lantb(ABU, k=K, diag='U', norm='M')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different unit-diag max-norm for mfi_lantb")

    ! Lower triangular band (k=1): ABL(1,j)=A(j,j), ABL(2,j)=A(j+1,j)
    ABL = 0.0_wp
    ABL(1,1) = 2.0_wp; ABL(1,2) = 3.0_wp; ABL(1,3) = 4.0_wp; ABL(1,4) = 5.0_wp
    ABL(2,1) = -1.0_wp; ABL(2,2) = 2.0_wp; ABL(2,3) = -3.0_wp
    ABL(2,2) = cmplx(2.0_wp, -0.75_wp, wp)
    r_rf = zlantb('1', 'L', 'N', N, K, ABL, LDAB, work)
    r_mfi = mfi_lantb(ABL, k=K, uplo='L')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower 1-norm for mfi_lantb")

    r_rf = zlantb('O', 'L', 'N', N, K, ABL, LDAB, work)
    r_mfi = mfi_lantb(ABL, k=K, uplo='L', norm='O')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower one-norm alias for mfi_lantb")

    r_rf = zlantb('I', 'L', 'N', N, K, ABL, LDAB, work)
    r_mfi = mfi_lantb(ABL, k=K, uplo='L', norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower infinity-norm for mfi_lantb")

    ! Padded leading dimension: explicit k must be honored (default would be wrong).
    ABP = 0.0_wp
    ABP(2,:) = ABU(2,:)
    ABP(1,:) = ABU(1,:)
    r_rf = zlantb('F', 'U', 'N', N, K, ABP, LDAB+1, work)
    r_mfi = mfi_lantb(ABP, k=K, norm='F')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different padded-ldab Frobenius-norm for mfi_lantb")

    ! k=0 (diagonal only).
    AB0 = 0.0_wp
    AB0(1,1) = 2.0_wp; AB0(1,2) = -3.0_wp; AB0(1,3) = 1.0_wp; AB0(1,4) = 4.0_wp
    AB0(1,2) = cmplx(-3.0_wp, 1.0_wp, wp)
    r_rf = zlantb('1', 'U', 'N', N, 0, AB0, 1, work)
    r_mfi = mfi_lantb(AB0, k=0)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different k=0 1-norm for mfi_lantb")

    ! n=0.
    r_mfi = mfi_lantb(ABZ, k=0)
    call assert(abs(r_mfi) <= tol, "n=0 should return 0 for mfi_lantb")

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


