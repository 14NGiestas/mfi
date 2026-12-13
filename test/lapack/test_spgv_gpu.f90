  program test_spgv_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sspgv, dspgv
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
 call test_sspgv_gpu 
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
        "testing [31ms[0m mfi_spgv ([32mGPU[0m) against [31msspgv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dspgv_gpu 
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
        "testing [32md[0m mfi_spgv ([32mGPU[0m) against [32mdspgv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sspgv_gpu
    use f77_lapack, only: sspgv
    use mfi_blas
    use mfi_lapack, only: mfi_spgv, mfi_sspgv

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3, NP = N*(N+1)/2
    real(REAL32) :: AP(NP), BP(NP), AP_rf(NP), BP_rf(NP), AP_mfi(NP), BP_mfi(NP)
    real(REAL32) :: Z_rf(N,N), Z_mfi(N,N)
    real(REAL32) :: W_rf(N), W_mfi(N)
    real(REAL32) :: work(3*N), Z_dummy(1,1)
    integer :: info_rf, info_mfi, itype

    call mfi_force_gpu()

    ! SPD matrices in packed upper storage: AP = 4I + offdiag, BP = 2I
    AP = 0.0_wp
    AP(1) = 4.0_wp; AP(2) = 1.0_wp; AP(3) = 4.0_wp
    AP(4) = 0.5_wp; AP(5) = 1.0_wp; AP(6) = 4.0_wp
    BP = 0.0_wp
    BP(1) = 2.0_wp; BP(3) = 2.0_wp; BP(6) = 2.0_wp

    do itype = 1, 3
        AP_rf = AP
        BP_rf = BP
        Z_rf = 0.0_wp
        call sspgv(itype, 'V', 'U', N, AP_rf, BP_rf, W_rf, Z_rf, N, work, info_rf)
        call assert(info_rf == 0, "f77 sspgv failed")
        AP_mfi = AP
        BP_mfi = BP
        Z_mfi = 0.0_wp
        call mfi_spgv(AP_mfi, BP_mfi, W_mfi, itype=itype, z=Z_mfi, info=info_mfi)
        call assert(info_mfi == info_rf .and. &
                    all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(W_rf)))) .and. &
                    all(abs(Z_mfi - Z_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(Z_rf)))), &
                    "different results for mfi_spgv (itype="//char(48+itype)//")")
    end do

    ! Eigenvalues only (z absent)
    AP_rf = AP
    BP_rf = BP
    call sspgv(1, 'N', 'U', N, AP_rf, BP_rf, W_rf, Z_dummy, 1, work, info_rf)
    AP_mfi = AP
    BP_mfi = BP
    call mfi_sspgv(AP_mfi, BP_mfi, W_mfi, info=info_mfi)
    call assert(info_rf == 0, "f77 sspgv failed (eigenvalues only)")
    call assert(info_mfi == info_rf .and. &
                all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(W_rf)))), &
                "eigenvalue-only results differ for mfi_sspgv")

    ! Lower packed storage gives the same eigenvalues
    block
        real(REAL32) :: APL(NP), BPL(NP)
        real(REAL32) :: WL(N), WL_rf(N)
        integer :: info_L, info_L_rf
        APL(1) = 4.0_wp; APL(2) = 1.0_wp; APL(3) = 0.5_wp; APL(4) = 4.0_wp; APL(5) = 1.0_wp; APL(6) = 4.0_wp
        BPL = 0.0_wp; BPL(1) = 2.0_wp; BPL(4) = 2.0_wp; BPL(6) = 2.0_wp
        call sspgv(1, 'N', 'L', N, APL, BPL, WL_rf, Z_dummy, 1, work, info_L_rf)
        call assert(info_L_rf == 0, "f77 sspgv failed (uplo='L')")
        APL(1) = 4.0_wp; APL(2) = 1.0_wp; APL(3) = 0.5_wp; APL(4) = 4.0_wp; APL(5) = 1.0_wp; APL(6) = 4.0_wp
        BPL = 0.0_wp; BPL(1) = 2.0_wp; BPL(4) = 2.0_wp; BPL(6) = 2.0_wp
        call mfi_sspgv(APL, BPL, WL, uplo='L', info=info_L)
        call assert(info_L == info_L_rf .and. &
                    all(abs(WL - WL_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(WL_rf)))), &
                    "uplo='L' results differ for mfi_sspgv")
    end block

    ! n=0 and n=1
    block
        real(REAL32) :: AP0(0), BP0(0), AP1(1), BP1(1)
        real(REAL32) :: W0(0), W1(1)
        integer :: info0
        call mfi_sspgv(AP0, BP0, W0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_sspgv")
        AP1 = 3.0_wp; BP1 = 2.0_wp
        call mfi_sspgv(AP1, BP1, W1, info=info0)
        call assert(info0 == 0 .and. abs(W1(1) - 1.5_wp) < sqrt(epsilon(1.0_wp)), &
            "n=1 results differ for mfi_sspgv")
    end block

    ! Invalid itype / short w are rejected
    call mfi_sspgv(AP, BP, W_mfi, itype=4, info=info_mfi)
    call assert(info_mfi == -1001, "invalid itype not rejected by mfi_sspgv")
    block
        real(REAL32) :: W_bad(1)
        real(REAL32) :: Z_bad(2,3)
        W_bad = 0.0_wp
        call mfi_sspgv(AP, BP, W_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short w not rejected by mfi_sspgv")
        Z_bad = 0.0_wp
        call mfi_sspgv(AP, BP, W_mfi, z=Z_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short z not rejected by mfi_sspgv")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dspgv_gpu
    use f77_lapack, only: dspgv
    use mfi_blas
    use mfi_lapack, only: mfi_spgv, mfi_dspgv

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3, NP = N*(N+1)/2
    real(REAL64) :: AP(NP), BP(NP), AP_rf(NP), BP_rf(NP), AP_mfi(NP), BP_mfi(NP)
    real(REAL64) :: Z_rf(N,N), Z_mfi(N,N)
    real(REAL64) :: W_rf(N), W_mfi(N)
    real(REAL64) :: work(3*N), Z_dummy(1,1)
    integer :: info_rf, info_mfi, itype

    call mfi_force_gpu()

    ! SPD matrices in packed upper storage: AP = 4I + offdiag, BP = 2I
    AP = 0.0_wp
    AP(1) = 4.0_wp; AP(2) = 1.0_wp; AP(3) = 4.0_wp
    AP(4) = 0.5_wp; AP(5) = 1.0_wp; AP(6) = 4.0_wp
    BP = 0.0_wp
    BP(1) = 2.0_wp; BP(3) = 2.0_wp; BP(6) = 2.0_wp

    do itype = 1, 3
        AP_rf = AP
        BP_rf = BP
        Z_rf = 0.0_wp
        call dspgv(itype, 'V', 'U', N, AP_rf, BP_rf, W_rf, Z_rf, N, work, info_rf)
        call assert(info_rf == 0, "f77 dspgv failed")
        AP_mfi = AP
        BP_mfi = BP
        Z_mfi = 0.0_wp
        call mfi_spgv(AP_mfi, BP_mfi, W_mfi, itype=itype, z=Z_mfi, info=info_mfi)
        call assert(info_mfi == info_rf .and. &
                    all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(W_rf)))) .and. &
                    all(abs(Z_mfi - Z_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(Z_rf)))), &
                    "different results for mfi_spgv (itype="//char(48+itype)//")")
    end do

    ! Eigenvalues only (z absent)
    AP_rf = AP
    BP_rf = BP
    call dspgv(1, 'N', 'U', N, AP_rf, BP_rf, W_rf, Z_dummy, 1, work, info_rf)
    AP_mfi = AP
    BP_mfi = BP
    call mfi_dspgv(AP_mfi, BP_mfi, W_mfi, info=info_mfi)
    call assert(info_rf == 0, "f77 dspgv failed (eigenvalues only)")
    call assert(info_mfi == info_rf .and. &
                all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(W_rf)))), &
                "eigenvalue-only results differ for mfi_dspgv")

    ! Lower packed storage gives the same eigenvalues
    block
        real(REAL64) :: APL(NP), BPL(NP)
        real(REAL64) :: WL(N), WL_rf(N)
        integer :: info_L, info_L_rf
        APL(1) = 4.0_wp; APL(2) = 1.0_wp; APL(3) = 0.5_wp; APL(4) = 4.0_wp; APL(5) = 1.0_wp; APL(6) = 4.0_wp
        BPL = 0.0_wp; BPL(1) = 2.0_wp; BPL(4) = 2.0_wp; BPL(6) = 2.0_wp
        call dspgv(1, 'N', 'L', N, APL, BPL, WL_rf, Z_dummy, 1, work, info_L_rf)
        call assert(info_L_rf == 0, "f77 dspgv failed (uplo='L')")
        APL(1) = 4.0_wp; APL(2) = 1.0_wp; APL(3) = 0.5_wp; APL(4) = 4.0_wp; APL(5) = 1.0_wp; APL(6) = 4.0_wp
        BPL = 0.0_wp; BPL(1) = 2.0_wp; BPL(4) = 2.0_wp; BPL(6) = 2.0_wp
        call mfi_dspgv(APL, BPL, WL, uplo='L', info=info_L)
        call assert(info_L == info_L_rf .and. &
                    all(abs(WL - WL_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(WL_rf)))), &
                    "uplo='L' results differ for mfi_dspgv")
    end block

    ! n=0 and n=1
    block
        real(REAL64) :: AP0(0), BP0(0), AP1(1), BP1(1)
        real(REAL64) :: W0(0), W1(1)
        integer :: info0
        call mfi_dspgv(AP0, BP0, W0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_dspgv")
        AP1 = 3.0_wp; BP1 = 2.0_wp
        call mfi_dspgv(AP1, BP1, W1, info=info0)
        call assert(info0 == 0 .and. abs(W1(1) - 1.5_wp) < sqrt(epsilon(1.0_wp)), &
            "n=1 results differ for mfi_dspgv")
    end block

    ! Invalid itype / short w are rejected
    call mfi_dspgv(AP, BP, W_mfi, itype=4, info=info_mfi)
    call assert(info_mfi == -1001, "invalid itype not rejected by mfi_dspgv")
    block
        real(REAL64) :: W_bad(1)
        real(REAL64) :: Z_bad(2,3)
        W_bad = 0.0_wp
        call mfi_dspgv(AP, BP, W_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short w not rejected by mfi_dspgv")
        Z_bad = 0.0_wp
        call mfi_dspgv(AP, BP, W_mfi, z=Z_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short z not rejected by mfi_dspgv")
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


