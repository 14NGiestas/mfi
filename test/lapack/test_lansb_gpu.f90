  program test_lansb_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: slansb, dlansb, clansb, zlansb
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
 call test_slansb_gpu 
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
        "testing [31ms[0m mfi_lansb ([32mGPU[0m) against [31mslansb[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dlansb_gpu 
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
        "testing [32md[0m mfi_lansb ([32mGPU[0m) against [32mdlansb[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_clansb_gpu 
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
        "testing [34mc[0m mfi_lansb ([32mGPU[0m) against [34mclansb[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zlansb_gpu 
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
        "testing [33mz[0m mfi_lansb ([32mGPU[0m) against [33mzlansb[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_slansb_gpu
    use f77_lapack, only: slansb
    use mfi_blas
    use mfi_lapack, only: mfi_lansb

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, K = 1, LDAB = K + 1
    real(REAL32) :: r_rf, r_mfi, tol, work(N)
    real(REAL32) :: ABU(LDAB,N), ABL(LDAB,N), ABP(LDAB+1,N), AB0(1,N), ABZ(1,0)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Upper symmetric band (k=1): ABU(2,j)=A(j,j), ABU(1,j)=A(j-1,j)
    ABU = 0.0_wp
    ABU(2,1) = 4.0_wp; ABU(2,2) = 5.0_wp; ABU(2,3) = 6.0_wp; ABU(2,4) = 7.0_wp
    ABU(1,2) = 1.0_wp; ABU(1,3) = -2.0_wp; ABU(1,4) = 3.0_wp

    r_rf = slansb('1', 'U', N, K, ABU, LDAB, work)
    r_mfi = mfi_lansb(ABU, k=K)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_lansb")

    r_rf = slansb('I', 'U', N, K, ABU, LDAB, work)
    r_mfi = mfi_lansb(ABU, k=K, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different infinity-norm for mfi_lansb")

    r_rf = slansb('F', 'U', N, K, ABU, LDAB, work)
    r_mfi = mfi_lansb(ABU, norm='F')   ! default k = ldab-1
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different Frobenius-norm for mfi_lansb")

    r_rf = slansb('M', 'U', N, K, ABU, LDAB, work)
    r_mfi = mfi_lansb(ABU, k=K, norm='M')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different max-norm for mfi_lansb")

    ! Lower symmetric band (k=1): ABL(1,j)=A(j,j), ABL(2,j)=A(j+1,j)
    ABL = 0.0_wp
    ABL(1,1) = 2.0_wp; ABL(1,2) = 3.0_wp; ABL(1,3) = 4.0_wp; ABL(1,4) = 5.0_wp
    ABL(2,1) = -1.0_wp; ABL(2,2) = 2.0_wp; ABL(2,3) = -3.0_wp
    r_rf = slansb('1', 'L', N, K, ABL, LDAB, work)
    r_mfi = mfi_lansb(ABL, k=K, uplo='L')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower 1-norm for mfi_lansb")

    r_rf = slansb('O', 'L', N, K, ABL, LDAB, work)
    r_mfi = mfi_lansb(ABL, k=K, uplo='L', norm='O')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower one-norm alias for mfi_lansb")

    r_rf = slansb('E', 'L', N, K, ABL, LDAB, work)
    r_mfi = mfi_lansb(ABL, k=K, uplo='L', norm='E')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower E-norm alias for mfi_lansb")

    ! Padded leading dimension: explicit k must be honored.
    ABP = 0.0_wp
    ABP(2,:) = ABU(2,:)
    ABP(1,:) = ABU(1,:)
    r_rf = slansb('F', 'U', N, K, ABP, LDAB+1, work)
    r_mfi = mfi_lansb(ABP, k=K, norm='F')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different padded-ldab Frobenius-norm for mfi_lansb")

    ! k=0 (diagonal only).
    AB0 = 0.0_wp
    AB0(1,1) = 2.0_wp; AB0(1,2) = -3.0_wp; AB0(1,3) = 1.0_wp; AB0(1,4) = 4.0_wp
    r_rf = slansb('1', 'U', N, 0, AB0, 1, work)
    r_mfi = mfi_lansb(AB0, k=0)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different k=0 1-norm for mfi_lansb")

    ! n=0.
    r_mfi = mfi_lansb(ABZ, k=0)
    call assert(abs(r_mfi) <= tol, "n=0 should return 0 for mfi_lansb")

    call mfi_force_cpu()
end subroutine
subroutine test_dlansb_gpu
    use f77_lapack, only: dlansb
    use mfi_blas
    use mfi_lapack, only: mfi_lansb

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, K = 1, LDAB = K + 1
    real(REAL64) :: r_rf, r_mfi, tol, work(N)
    real(REAL64) :: ABU(LDAB,N), ABL(LDAB,N), ABP(LDAB+1,N), AB0(1,N), ABZ(1,0)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Upper symmetric band (k=1): ABU(2,j)=A(j,j), ABU(1,j)=A(j-1,j)
    ABU = 0.0_wp
    ABU(2,1) = 4.0_wp; ABU(2,2) = 5.0_wp; ABU(2,3) = 6.0_wp; ABU(2,4) = 7.0_wp
    ABU(1,2) = 1.0_wp; ABU(1,3) = -2.0_wp; ABU(1,4) = 3.0_wp

    r_rf = dlansb('1', 'U', N, K, ABU, LDAB, work)
    r_mfi = mfi_lansb(ABU, k=K)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_lansb")

    r_rf = dlansb('I', 'U', N, K, ABU, LDAB, work)
    r_mfi = mfi_lansb(ABU, k=K, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different infinity-norm for mfi_lansb")

    r_rf = dlansb('F', 'U', N, K, ABU, LDAB, work)
    r_mfi = mfi_lansb(ABU, norm='F')   ! default k = ldab-1
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different Frobenius-norm for mfi_lansb")

    r_rf = dlansb('M', 'U', N, K, ABU, LDAB, work)
    r_mfi = mfi_lansb(ABU, k=K, norm='M')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different max-norm for mfi_lansb")

    ! Lower symmetric band (k=1): ABL(1,j)=A(j,j), ABL(2,j)=A(j+1,j)
    ABL = 0.0_wp
    ABL(1,1) = 2.0_wp; ABL(1,2) = 3.0_wp; ABL(1,3) = 4.0_wp; ABL(1,4) = 5.0_wp
    ABL(2,1) = -1.0_wp; ABL(2,2) = 2.0_wp; ABL(2,3) = -3.0_wp
    r_rf = dlansb('1', 'L', N, K, ABL, LDAB, work)
    r_mfi = mfi_lansb(ABL, k=K, uplo='L')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower 1-norm for mfi_lansb")

    r_rf = dlansb('O', 'L', N, K, ABL, LDAB, work)
    r_mfi = mfi_lansb(ABL, k=K, uplo='L', norm='O')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower one-norm alias for mfi_lansb")

    r_rf = dlansb('E', 'L', N, K, ABL, LDAB, work)
    r_mfi = mfi_lansb(ABL, k=K, uplo='L', norm='E')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower E-norm alias for mfi_lansb")

    ! Padded leading dimension: explicit k must be honored.
    ABP = 0.0_wp
    ABP(2,:) = ABU(2,:)
    ABP(1,:) = ABU(1,:)
    r_rf = dlansb('F', 'U', N, K, ABP, LDAB+1, work)
    r_mfi = mfi_lansb(ABP, k=K, norm='F')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different padded-ldab Frobenius-norm for mfi_lansb")

    ! k=0 (diagonal only).
    AB0 = 0.0_wp
    AB0(1,1) = 2.0_wp; AB0(1,2) = -3.0_wp; AB0(1,3) = 1.0_wp; AB0(1,4) = 4.0_wp
    r_rf = dlansb('1', 'U', N, 0, AB0, 1, work)
    r_mfi = mfi_lansb(AB0, k=0)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different k=0 1-norm for mfi_lansb")

    ! n=0.
    r_mfi = mfi_lansb(ABZ, k=0)
    call assert(abs(r_mfi) <= tol, "n=0 should return 0 for mfi_lansb")

    call mfi_force_cpu()
end subroutine
subroutine test_clansb_gpu
    use f77_lapack, only: clansb
    use mfi_blas
    use mfi_lapack, only: mfi_lansb

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, K = 1, LDAB = K + 1
    real(REAL32) :: r_rf, r_mfi, tol, work(N)
    complex(REAL32) :: ABU(LDAB,N), ABL(LDAB,N), ABP(LDAB+1,N), AB0(1,N), ABZ(1,0)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Upper symmetric band (k=1): ABU(2,j)=A(j,j), ABU(1,j)=A(j-1,j)
    ABU = 0.0_wp
    ABU(2,1) = 4.0_wp; ABU(2,2) = 5.0_wp; ABU(2,3) = 6.0_wp; ABU(2,4) = 7.0_wp
    ABU(1,2) = 1.0_wp; ABU(1,3) = -2.0_wp; ABU(1,4) = 3.0_wp
    ABU(1,3) = cmplx(-2.0_wp, 0.5_wp, wp)
    ABU(1,4) = cmplx(3.0_wp, -1.0_wp, wp)

    r_rf = clansb('1', 'U', N, K, ABU, LDAB, work)
    r_mfi = mfi_lansb(ABU, k=K)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_lansb")

    r_rf = clansb('I', 'U', N, K, ABU, LDAB, work)
    r_mfi = mfi_lansb(ABU, k=K, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different infinity-norm for mfi_lansb")

    r_rf = clansb('F', 'U', N, K, ABU, LDAB, work)
    r_mfi = mfi_lansb(ABU, norm='F')   ! default k = ldab-1
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different Frobenius-norm for mfi_lansb")

    r_rf = clansb('M', 'U', N, K, ABU, LDAB, work)
    r_mfi = mfi_lansb(ABU, k=K, norm='M')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different max-norm for mfi_lansb")

    ! Lower symmetric band (k=1): ABL(1,j)=A(j,j), ABL(2,j)=A(j+1,j)
    ABL = 0.0_wp
    ABL(1,1) = 2.0_wp; ABL(1,2) = 3.0_wp; ABL(1,3) = 4.0_wp; ABL(1,4) = 5.0_wp
    ABL(2,1) = -1.0_wp; ABL(2,2) = 2.0_wp; ABL(2,3) = -3.0_wp
    ABL(2,2) = cmplx(2.0_wp, -0.75_wp, wp)
    r_rf = clansb('1', 'L', N, K, ABL, LDAB, work)
    r_mfi = mfi_lansb(ABL, k=K, uplo='L')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower 1-norm for mfi_lansb")

    r_rf = clansb('O', 'L', N, K, ABL, LDAB, work)
    r_mfi = mfi_lansb(ABL, k=K, uplo='L', norm='O')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower one-norm alias for mfi_lansb")

    r_rf = clansb('E', 'L', N, K, ABL, LDAB, work)
    r_mfi = mfi_lansb(ABL, k=K, uplo='L', norm='E')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower E-norm alias for mfi_lansb")

    ! Padded leading dimension: explicit k must be honored.
    ABP = 0.0_wp
    ABP(2,:) = ABU(2,:)
    ABP(1,:) = ABU(1,:)
    r_rf = clansb('F', 'U', N, K, ABP, LDAB+1, work)
    r_mfi = mfi_lansb(ABP, k=K, norm='F')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different padded-ldab Frobenius-norm for mfi_lansb")

    ! k=0 (diagonal only).
    AB0 = 0.0_wp
    AB0(1,1) = 2.0_wp; AB0(1,2) = -3.0_wp; AB0(1,3) = 1.0_wp; AB0(1,4) = 4.0_wp
    AB0(1,2) = cmplx(-3.0_wp, 1.0_wp, wp)
    r_rf = clansb('1', 'U', N, 0, AB0, 1, work)
    r_mfi = mfi_lansb(AB0, k=0)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different k=0 1-norm for mfi_lansb")

    ! n=0.
    r_mfi = mfi_lansb(ABZ, k=0)
    call assert(abs(r_mfi) <= tol, "n=0 should return 0 for mfi_lansb")

    call mfi_force_cpu()
end subroutine
subroutine test_zlansb_gpu
    use f77_lapack, only: zlansb
    use mfi_blas
    use mfi_lapack, only: mfi_lansb

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, K = 1, LDAB = K + 1
    real(REAL64) :: r_rf, r_mfi, tol, work(N)
    complex(REAL64) :: ABU(LDAB,N), ABL(LDAB,N), ABP(LDAB+1,N), AB0(1,N), ABZ(1,0)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Upper symmetric band (k=1): ABU(2,j)=A(j,j), ABU(1,j)=A(j-1,j)
    ABU = 0.0_wp
    ABU(2,1) = 4.0_wp; ABU(2,2) = 5.0_wp; ABU(2,3) = 6.0_wp; ABU(2,4) = 7.0_wp
    ABU(1,2) = 1.0_wp; ABU(1,3) = -2.0_wp; ABU(1,4) = 3.0_wp
    ABU(1,3) = cmplx(-2.0_wp, 0.5_wp, wp)
    ABU(1,4) = cmplx(3.0_wp, -1.0_wp, wp)

    r_rf = zlansb('1', 'U', N, K, ABU, LDAB, work)
    r_mfi = mfi_lansb(ABU, k=K)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_lansb")

    r_rf = zlansb('I', 'U', N, K, ABU, LDAB, work)
    r_mfi = mfi_lansb(ABU, k=K, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different infinity-norm for mfi_lansb")

    r_rf = zlansb('F', 'U', N, K, ABU, LDAB, work)
    r_mfi = mfi_lansb(ABU, norm='F')   ! default k = ldab-1
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different Frobenius-norm for mfi_lansb")

    r_rf = zlansb('M', 'U', N, K, ABU, LDAB, work)
    r_mfi = mfi_lansb(ABU, k=K, norm='M')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different max-norm for mfi_lansb")

    ! Lower symmetric band (k=1): ABL(1,j)=A(j,j), ABL(2,j)=A(j+1,j)
    ABL = 0.0_wp
    ABL(1,1) = 2.0_wp; ABL(1,2) = 3.0_wp; ABL(1,3) = 4.0_wp; ABL(1,4) = 5.0_wp
    ABL(2,1) = -1.0_wp; ABL(2,2) = 2.0_wp; ABL(2,3) = -3.0_wp
    ABL(2,2) = cmplx(2.0_wp, -0.75_wp, wp)
    r_rf = zlansb('1', 'L', N, K, ABL, LDAB, work)
    r_mfi = mfi_lansb(ABL, k=K, uplo='L')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower 1-norm for mfi_lansb")

    r_rf = zlansb('O', 'L', N, K, ABL, LDAB, work)
    r_mfi = mfi_lansb(ABL, k=K, uplo='L', norm='O')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower one-norm alias for mfi_lansb")

    r_rf = zlansb('E', 'L', N, K, ABL, LDAB, work)
    r_mfi = mfi_lansb(ABL, k=K, uplo='L', norm='E')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different lower E-norm alias for mfi_lansb")

    ! Padded leading dimension: explicit k must be honored.
    ABP = 0.0_wp
    ABP(2,:) = ABU(2,:)
    ABP(1,:) = ABU(1,:)
    r_rf = zlansb('F', 'U', N, K, ABP, LDAB+1, work)
    r_mfi = mfi_lansb(ABP, k=K, norm='F')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different padded-ldab Frobenius-norm for mfi_lansb")

    ! k=0 (diagonal only).
    AB0 = 0.0_wp
    AB0(1,1) = 2.0_wp; AB0(1,2) = -3.0_wp; AB0(1,3) = 1.0_wp; AB0(1,4) = 4.0_wp
    AB0(1,2) = cmplx(-3.0_wp, 1.0_wp, wp)
    r_rf = zlansb('1', 'U', N, 0, AB0, 1, work)
    r_mfi = mfi_lansb(AB0, k=0)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different k=0 1-norm for mfi_lansb")

    ! n=0.
    r_mfi = mfi_lansb(ABZ, k=0)
    call assert(abs(r_mfi) <= tol, "n=0 should return 0 for mfi_lansb")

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


