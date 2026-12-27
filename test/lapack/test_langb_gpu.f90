  program test_langb_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: slangb, dlangb, clangb, zlangb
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
 call test_slangb_gpu 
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
        "testing [31ms[0m mfi_langb ([32mGPU[0m) against [31mslangb[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dlangb_gpu 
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
        "testing [32md[0m mfi_langb ([32mGPU[0m) against [32mdlangb[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_clangb_gpu 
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
        "testing [34mc[0m mfi_langb ([32mGPU[0m) against [34mclangb[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zlangb_gpu 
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
        "testing [33mz[0m mfi_langb ([32mGPU[0m) against [33mzlangb[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_slangb_gpu
    use f77_lapack, only: slangb
    use mfi_blas
    use mfi_lapack, only: mfi_langb

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, KL = 1, KU = 1, LDAB = KL + KU + 1
    real(REAL32) :: r_rf, r_mfi, tol, work(N)
    real(REAL32) :: AB(LDAB,N), ABP(LDAB+1,N), AB0(1,0)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! General band (kl=1,ku=1): row1=super, row2=diag, row3=sub
    AB = 0.0_wp
    AB(2,1) =  4.0_wp; AB(2,2) =  5.0_wp; AB(2,3) =  6.0_wp; AB(2,4) =  7.0_wp
    AB(1,2) = -1.0_wp; AB(1,3) =  2.0_wp; AB(1,4) = -0.5_wp
    AB(3,1) =  0.5_wp; AB(3,2) = -2.0_wp; AB(3,3) =  1.0_wp

    r_rf = slangb('1', N, KL, KU, AB, LDAB, work)
    r_mfi = mfi_langb(AB, KL, KU)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_langb")

    r_rf = slangb('I', N, KL, KU, AB, LDAB, work)
    r_mfi = mfi_langb(AB, KL, KU, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different infinity-norm for mfi_langb")

    r_rf = slangb('F', N, KL, KU, AB, LDAB, work)
    r_mfi = mfi_langb(AB, KL, KU, norm='F')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different Frobenius-norm for mfi_langb")

    r_rf = slangb('E', N, KL, KU, AB, LDAB, work)
    r_mfi = mfi_langb(AB, KL, KU, norm='E')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different E-norm alias for mfi_langb")

    r_rf = slangb('M', N, KL, KU, AB, LDAB, work)
    r_mfi = mfi_langb(AB, KL, KU, norm='M')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different max-norm for mfi_langb")

    r_rf = slangb('O', N, KL, KU, AB, LDAB, work)
    r_mfi = mfi_langb(AB, KL, KU, norm='O')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different one-norm alias for mfi_langb")

    ! Padded leading dimension with explicit kl/ku.
    ABP = 0.0_wp
    ABP(1:LDAB,:) = AB
    r_rf = slangb('1', N, KL, KU, ABP, LDAB+1, work)
    r_mfi = mfi_langb(ABP, KL, KU)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different padded-ldab 1-norm for mfi_langb")

    ! Asymmetric band (kl=2, ku=0), padded storage.
    ABP = 0.0_wp
    ABP(1,1) = 1.0_wp; ABP(1,2) = 2.0_wp; ABP(1,3) = 3.0_wp; ABP(1,4) = 4.0_wp
    ABP(2,1) = -1.0_wp; ABP(2,2) = -2.0_wp; ABP(2,3) = -3.0_wp
    ABP(3,1) = 0.5_wp; ABP(3,2) = 0.25_wp
    r_rf = slangb('I', N, 2, 0, ABP, LDAB+1, work)
    r_mfi = mfi_langb(ABP, 2, 0, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different kl=2,ku=0 infinity-norm for mfi_langb")

    ! Diagonal-only band (kl=0, ku=0, n>0).
    ABP = 0.0_wp
    ABP(1,1) = 2.0_wp; ABP(1,2) = -3.0_wp; ABP(1,3) = 1.0_wp; ABP(1,4) = 4.0_wp
    r_rf = slangb('1', N, 0, 0, ABP, LDAB+1, work)
    r_mfi = mfi_langb(ABP(1:1,:), 0, 0)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different diagonal-only 1-norm for mfi_langb")

    ! n=0.
    r_mfi = mfi_langb(AB0, 0, 0)
    call assert(abs(r_mfi) <= tol, "n=0 should return 0 for mfi_langb")

    call mfi_force_cpu()
end subroutine
subroutine test_dlangb_gpu
    use f77_lapack, only: dlangb
    use mfi_blas
    use mfi_lapack, only: mfi_langb

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, KL = 1, KU = 1, LDAB = KL + KU + 1
    real(REAL64) :: r_rf, r_mfi, tol, work(N)
    real(REAL64) :: AB(LDAB,N), ABP(LDAB+1,N), AB0(1,0)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! General band (kl=1,ku=1): row1=super, row2=diag, row3=sub
    AB = 0.0_wp
    AB(2,1) =  4.0_wp; AB(2,2) =  5.0_wp; AB(2,3) =  6.0_wp; AB(2,4) =  7.0_wp
    AB(1,2) = -1.0_wp; AB(1,3) =  2.0_wp; AB(1,4) = -0.5_wp
    AB(3,1) =  0.5_wp; AB(3,2) = -2.0_wp; AB(3,3) =  1.0_wp

    r_rf = dlangb('1', N, KL, KU, AB, LDAB, work)
    r_mfi = mfi_langb(AB, KL, KU)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_langb")

    r_rf = dlangb('I', N, KL, KU, AB, LDAB, work)
    r_mfi = mfi_langb(AB, KL, KU, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different infinity-norm for mfi_langb")

    r_rf = dlangb('F', N, KL, KU, AB, LDAB, work)
    r_mfi = mfi_langb(AB, KL, KU, norm='F')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different Frobenius-norm for mfi_langb")

    r_rf = dlangb('E', N, KL, KU, AB, LDAB, work)
    r_mfi = mfi_langb(AB, KL, KU, norm='E')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different E-norm alias for mfi_langb")

    r_rf = dlangb('M', N, KL, KU, AB, LDAB, work)
    r_mfi = mfi_langb(AB, KL, KU, norm='M')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different max-norm for mfi_langb")

    r_rf = dlangb('O', N, KL, KU, AB, LDAB, work)
    r_mfi = mfi_langb(AB, KL, KU, norm='O')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different one-norm alias for mfi_langb")

    ! Padded leading dimension with explicit kl/ku.
    ABP = 0.0_wp
    ABP(1:LDAB,:) = AB
    r_rf = dlangb('1', N, KL, KU, ABP, LDAB+1, work)
    r_mfi = mfi_langb(ABP, KL, KU)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different padded-ldab 1-norm for mfi_langb")

    ! Asymmetric band (kl=2, ku=0), padded storage.
    ABP = 0.0_wp
    ABP(1,1) = 1.0_wp; ABP(1,2) = 2.0_wp; ABP(1,3) = 3.0_wp; ABP(1,4) = 4.0_wp
    ABP(2,1) = -1.0_wp; ABP(2,2) = -2.0_wp; ABP(2,3) = -3.0_wp
    ABP(3,1) = 0.5_wp; ABP(3,2) = 0.25_wp
    r_rf = dlangb('I', N, 2, 0, ABP, LDAB+1, work)
    r_mfi = mfi_langb(ABP, 2, 0, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different kl=2,ku=0 infinity-norm for mfi_langb")

    ! Diagonal-only band (kl=0, ku=0, n>0).
    ABP = 0.0_wp
    ABP(1,1) = 2.0_wp; ABP(1,2) = -3.0_wp; ABP(1,3) = 1.0_wp; ABP(1,4) = 4.0_wp
    r_rf = dlangb('1', N, 0, 0, ABP, LDAB+1, work)
    r_mfi = mfi_langb(ABP(1:1,:), 0, 0)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different diagonal-only 1-norm for mfi_langb")

    ! n=0.
    r_mfi = mfi_langb(AB0, 0, 0)
    call assert(abs(r_mfi) <= tol, "n=0 should return 0 for mfi_langb")

    call mfi_force_cpu()
end subroutine
subroutine test_clangb_gpu
    use f77_lapack, only: clangb
    use mfi_blas
    use mfi_lapack, only: mfi_langb

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, KL = 1, KU = 1, LDAB = KL + KU + 1
    real(REAL32) :: r_rf, r_mfi, tol, work(N)
    complex(REAL32) :: AB(LDAB,N), ABP(LDAB+1,N), AB0(1,0)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! General band (kl=1,ku=1): row1=super, row2=diag, row3=sub
    AB = 0.0_wp
    AB(2,1) =  4.0_wp; AB(2,2) =  5.0_wp; AB(2,3) =  6.0_wp; AB(2,4) =  7.0_wp
    AB(1,2) = -1.0_wp; AB(1,3) =  2.0_wp; AB(1,4) = -0.5_wp
    AB(3,1) =  0.5_wp; AB(3,2) = -2.0_wp; AB(3,3) =  1.0_wp
    AB(1,3) = cmplx(2.0_wp,  0.5_wp, wp)
    AB(3,2) = cmplx(-2.0_wp, 1.0_wp, wp)

    r_rf = clangb('1', N, KL, KU, AB, LDAB, work)
    r_mfi = mfi_langb(AB, KL, KU)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_langb")

    r_rf = clangb('I', N, KL, KU, AB, LDAB, work)
    r_mfi = mfi_langb(AB, KL, KU, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different infinity-norm for mfi_langb")

    r_rf = clangb('F', N, KL, KU, AB, LDAB, work)
    r_mfi = mfi_langb(AB, KL, KU, norm='F')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different Frobenius-norm for mfi_langb")

    r_rf = clangb('E', N, KL, KU, AB, LDAB, work)
    r_mfi = mfi_langb(AB, KL, KU, norm='E')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different E-norm alias for mfi_langb")

    r_rf = clangb('M', N, KL, KU, AB, LDAB, work)
    r_mfi = mfi_langb(AB, KL, KU, norm='M')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different max-norm for mfi_langb")

    r_rf = clangb('O', N, KL, KU, AB, LDAB, work)
    r_mfi = mfi_langb(AB, KL, KU, norm='O')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different one-norm alias for mfi_langb")

    ! Padded leading dimension with explicit kl/ku.
    ABP = 0.0_wp
    ABP(1:LDAB,:) = AB
    r_rf = clangb('1', N, KL, KU, ABP, LDAB+1, work)
    r_mfi = mfi_langb(ABP, KL, KU)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different padded-ldab 1-norm for mfi_langb")

    ! Asymmetric band (kl=2, ku=0), padded storage.
    ABP = 0.0_wp
    ABP(1,1) = 1.0_wp; ABP(1,2) = 2.0_wp; ABP(1,3) = 3.0_wp; ABP(1,4) = 4.0_wp
    ABP(2,1) = -1.0_wp; ABP(2,2) = -2.0_wp; ABP(2,3) = -3.0_wp
    ABP(3,1) = 0.5_wp; ABP(3,2) = 0.25_wp
    ABP(2,2) = cmplx(-2.0_wp, 0.5_wp, wp)
    r_rf = clangb('I', N, 2, 0, ABP, LDAB+1, work)
    r_mfi = mfi_langb(ABP, 2, 0, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different kl=2,ku=0 infinity-norm for mfi_langb")

    ! Diagonal-only band (kl=0, ku=0, n>0).
    ABP = 0.0_wp
    ABP(1,1) = 2.0_wp; ABP(1,2) = -3.0_wp; ABP(1,3) = 1.0_wp; ABP(1,4) = 4.0_wp
    ABP(1,2) = cmplx(-3.0_wp, 1.0_wp, wp)
    r_rf = clangb('1', N, 0, 0, ABP, LDAB+1, work)
    r_mfi = mfi_langb(ABP(1:1,:), 0, 0)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different diagonal-only 1-norm for mfi_langb")

    ! n=0.
    r_mfi = mfi_langb(AB0, 0, 0)
    call assert(abs(r_mfi) <= tol, "n=0 should return 0 for mfi_langb")

    call mfi_force_cpu()
end subroutine
subroutine test_zlangb_gpu
    use f77_lapack, only: zlangb
    use mfi_blas
    use mfi_lapack, only: mfi_langb

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, KL = 1, KU = 1, LDAB = KL + KU + 1
    real(REAL64) :: r_rf, r_mfi, tol, work(N)
    complex(REAL64) :: AB(LDAB,N), ABP(LDAB+1,N), AB0(1,0)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! General band (kl=1,ku=1): row1=super, row2=diag, row3=sub
    AB = 0.0_wp
    AB(2,1) =  4.0_wp; AB(2,2) =  5.0_wp; AB(2,3) =  6.0_wp; AB(2,4) =  7.0_wp
    AB(1,2) = -1.0_wp; AB(1,3) =  2.0_wp; AB(1,4) = -0.5_wp
    AB(3,1) =  0.5_wp; AB(3,2) = -2.0_wp; AB(3,3) =  1.0_wp
    AB(1,3) = cmplx(2.0_wp,  0.5_wp, wp)
    AB(3,2) = cmplx(-2.0_wp, 1.0_wp, wp)

    r_rf = zlangb('1', N, KL, KU, AB, LDAB, work)
    r_mfi = mfi_langb(AB, KL, KU)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different 1-norm for mfi_langb")

    r_rf = zlangb('I', N, KL, KU, AB, LDAB, work)
    r_mfi = mfi_langb(AB, KL, KU, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different infinity-norm for mfi_langb")

    r_rf = zlangb('F', N, KL, KU, AB, LDAB, work)
    r_mfi = mfi_langb(AB, KL, KU, norm='F')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different Frobenius-norm for mfi_langb")

    r_rf = zlangb('E', N, KL, KU, AB, LDAB, work)
    r_mfi = mfi_langb(AB, KL, KU, norm='E')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different E-norm alias for mfi_langb")

    r_rf = zlangb('M', N, KL, KU, AB, LDAB, work)
    r_mfi = mfi_langb(AB, KL, KU, norm='M')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different max-norm for mfi_langb")

    r_rf = zlangb('O', N, KL, KU, AB, LDAB, work)
    r_mfi = mfi_langb(AB, KL, KU, norm='O')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different one-norm alias for mfi_langb")

    ! Padded leading dimension with explicit kl/ku.
    ABP = 0.0_wp
    ABP(1:LDAB,:) = AB
    r_rf = zlangb('1', N, KL, KU, ABP, LDAB+1, work)
    r_mfi = mfi_langb(ABP, KL, KU)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different padded-ldab 1-norm for mfi_langb")

    ! Asymmetric band (kl=2, ku=0), padded storage.
    ABP = 0.0_wp
    ABP(1,1) = 1.0_wp; ABP(1,2) = 2.0_wp; ABP(1,3) = 3.0_wp; ABP(1,4) = 4.0_wp
    ABP(2,1) = -1.0_wp; ABP(2,2) = -2.0_wp; ABP(2,3) = -3.0_wp
    ABP(3,1) = 0.5_wp; ABP(3,2) = 0.25_wp
    ABP(2,2) = cmplx(-2.0_wp, 0.5_wp, wp)
    r_rf = zlangb('I', N, 2, 0, ABP, LDAB+1, work)
    r_mfi = mfi_langb(ABP, 2, 0, norm='I')
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different kl=2,ku=0 infinity-norm for mfi_langb")

    ! Diagonal-only band (kl=0, ku=0, n>0).
    ABP = 0.0_wp
    ABP(1,1) = 2.0_wp; ABP(1,2) = -3.0_wp; ABP(1,3) = 1.0_wp; ABP(1,4) = 4.0_wp
    ABP(1,2) = cmplx(-3.0_wp, 1.0_wp, wp)
    r_rf = zlangb('1', N, 0, 0, ABP, LDAB+1, work)
    r_mfi = mfi_langb(ABP(1:1,:), 0, 0)
    call assert(abs(r_mfi - r_rf) <= tol*max(1.0_wp, abs(r_rf)), &
        "different diagonal-only 1-norm for mfi_langb")

    ! n=0.
    r_mfi = mfi_langb(AB0, 0, 0)
    call assert(abs(r_mfi) <= tol, "n=0 should return 0 for mfi_langb")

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


