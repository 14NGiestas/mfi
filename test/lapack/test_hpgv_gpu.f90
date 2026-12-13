  program test_hpgv_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: chpgv, zhpgv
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
 call test_chpgv_gpu 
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
        "testing [34mc[0m mfi_hpgv ([32mGPU[0m) against [34mchpgv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zhpgv_gpu 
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
        "testing [33mz[0m mfi_hpgv ([32mGPU[0m) against [33mzhpgv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_chpgv_gpu
    use f77_lapack, only: chpgv
    use mfi_blas
    use mfi_lapack, only: mfi_hpgv, mfi_chpgv

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3, NP = N*(N+1)/2
    complex(REAL32) :: AP(NP), BP(NP), AP_rf(NP), BP_rf(NP), AP_mfi(NP), BP_mfi(NP)
    complex(REAL32) :: Z_rf(N,N), Z_mfi(N,N)
    real(REAL32) :: W_rf(N), W_mfi(N)
    complex(REAL32) :: work(3*N), Z_dummy(1,1)
    real(REAL32) :: rwork(3*N-2)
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
        call chpgv(itype, 'V', 'U', N, AP_rf, BP_rf, W_rf, Z_rf, N, work, rwork, info_rf)
        call assert(info_rf == 0, "f77 chpgv failed")
        AP_mfi = AP
        BP_mfi = BP
        Z_mfi = 0.0_wp
        call mfi_hpgv(AP_mfi, BP_mfi, W_mfi, itype=itype, z=Z_mfi, info=info_mfi)
        call assert(info_mfi == info_rf .and. &
                    all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(W_rf)))) .and. &
                    all(abs(Z_mfi - Z_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(Z_rf)))), &
                    "different results for mfi_hpgv (itype="//char(48+itype)//")")
    end do

    ! Eigenvalues only (z absent)
    AP_rf = AP
    BP_rf = BP
    call chpgv(1, 'N', 'U', N, AP_rf, BP_rf, W_rf, Z_dummy, 1, work, rwork, info_rf)
    AP_mfi = AP
    BP_mfi = BP
    call mfi_chpgv(AP_mfi, BP_mfi, W_mfi, info=info_mfi)
    call assert(info_rf == 0, "f77 chpgv failed (eigenvalues only)")
    call assert(info_mfi == info_rf .and. &
                all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(W_rf)))), &
                "eigenvalue-only results differ for mfi_chpgv")

    ! Lower packed storage gives the same eigenvalues
    block
        complex(REAL32) :: APL(NP), BPL(NP)
        real(REAL32) :: WL(N), WL_rf(N)
        integer :: info_L, info_L_rf
        APL(1) = 4.0_wp; APL(2) = 1.0_wp; APL(3) = 0.5_wp; APL(4) = 4.0_wp; APL(5) = 1.0_wp; APL(6) = 4.0_wp
        BPL = 0.0_wp; BPL(1) = 2.0_wp; BPL(4) = 2.0_wp; BPL(6) = 2.0_wp
        call chpgv(1, 'N', 'L', N, APL, BPL, WL_rf, Z_dummy, 1, work, rwork, info_L_rf)
        call assert(info_L_rf == 0, "f77 chpgv failed (uplo='L')")
        APL(1) = 4.0_wp; APL(2) = 1.0_wp; APL(3) = 0.5_wp; APL(4) = 4.0_wp; APL(5) = 1.0_wp; APL(6) = 4.0_wp
        BPL = 0.0_wp; BPL(1) = 2.0_wp; BPL(4) = 2.0_wp; BPL(6) = 2.0_wp
        call mfi_chpgv(APL, BPL, WL, uplo='L', info=info_L)
        call assert(info_L == info_L_rf .and. &
                    all(abs(WL - WL_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(WL_rf)))), &
                    "uplo='L' results differ for mfi_chpgv")
    end block

    ! n=0 and n=1
    block
        complex(REAL32) :: AP0(0), BP0(0), AP1(1), BP1(1)
        real(REAL32) :: W0(0), W1(1)
        integer :: info0
        call mfi_chpgv(AP0, BP0, W0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_chpgv")
        AP1 = 3.0_wp; BP1 = 2.0_wp
        call mfi_chpgv(AP1, BP1, W1, info=info0)
        call assert(info0 == 0 .and. abs(W1(1) - 1.5_wp) < sqrt(epsilon(1.0_wp)), &
            "n=1 results differ for mfi_chpgv")
    end block

    ! Invalid itype / short w are rejected
    call mfi_chpgv(AP, BP, W_mfi, itype=4, info=info_mfi)
    call assert(info_mfi == -1001, "invalid itype not rejected by mfi_chpgv")
    block
        real(REAL32) :: W_bad(1)
        complex(REAL32) :: Z_bad(2,3)
        W_bad = 0.0_wp
        call mfi_chpgv(AP, BP, W_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short w not rejected by mfi_chpgv")
        Z_bad = 0.0_wp
        call mfi_chpgv(AP, BP, W_mfi, z=Z_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short z not rejected by mfi_chpgv")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zhpgv_gpu
    use f77_lapack, only: zhpgv
    use mfi_blas
    use mfi_lapack, only: mfi_hpgv, mfi_zhpgv

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3, NP = N*(N+1)/2
    complex(REAL64) :: AP(NP), BP(NP), AP_rf(NP), BP_rf(NP), AP_mfi(NP), BP_mfi(NP)
    complex(REAL64) :: Z_rf(N,N), Z_mfi(N,N)
    real(REAL64) :: W_rf(N), W_mfi(N)
    complex(REAL64) :: work(3*N), Z_dummy(1,1)
    real(REAL64) :: rwork(3*N-2)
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
        call zhpgv(itype, 'V', 'U', N, AP_rf, BP_rf, W_rf, Z_rf, N, work, rwork, info_rf)
        call assert(info_rf == 0, "f77 zhpgv failed")
        AP_mfi = AP
        BP_mfi = BP
        Z_mfi = 0.0_wp
        call mfi_hpgv(AP_mfi, BP_mfi, W_mfi, itype=itype, z=Z_mfi, info=info_mfi)
        call assert(info_mfi == info_rf .and. &
                    all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(W_rf)))) .and. &
                    all(abs(Z_mfi - Z_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(Z_rf)))), &
                    "different results for mfi_hpgv (itype="//char(48+itype)//")")
    end do

    ! Eigenvalues only (z absent)
    AP_rf = AP
    BP_rf = BP
    call zhpgv(1, 'N', 'U', N, AP_rf, BP_rf, W_rf, Z_dummy, 1, work, rwork, info_rf)
    AP_mfi = AP
    BP_mfi = BP
    call mfi_zhpgv(AP_mfi, BP_mfi, W_mfi, info=info_mfi)
    call assert(info_rf == 0, "f77 zhpgv failed (eigenvalues only)")
    call assert(info_mfi == info_rf .and. &
                all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(W_rf)))), &
                "eigenvalue-only results differ for mfi_zhpgv")

    ! Lower packed storage gives the same eigenvalues
    block
        complex(REAL64) :: APL(NP), BPL(NP)
        real(REAL64) :: WL(N), WL_rf(N)
        integer :: info_L, info_L_rf
        APL(1) = 4.0_wp; APL(2) = 1.0_wp; APL(3) = 0.5_wp; APL(4) = 4.0_wp; APL(5) = 1.0_wp; APL(6) = 4.0_wp
        BPL = 0.0_wp; BPL(1) = 2.0_wp; BPL(4) = 2.0_wp; BPL(6) = 2.0_wp
        call zhpgv(1, 'N', 'L', N, APL, BPL, WL_rf, Z_dummy, 1, work, rwork, info_L_rf)
        call assert(info_L_rf == 0, "f77 zhpgv failed (uplo='L')")
        APL(1) = 4.0_wp; APL(2) = 1.0_wp; APL(3) = 0.5_wp; APL(4) = 4.0_wp; APL(5) = 1.0_wp; APL(6) = 4.0_wp
        BPL = 0.0_wp; BPL(1) = 2.0_wp; BPL(4) = 2.0_wp; BPL(6) = 2.0_wp
        call mfi_zhpgv(APL, BPL, WL, uplo='L', info=info_L)
        call assert(info_L == info_L_rf .and. &
                    all(abs(WL - WL_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(WL_rf)))), &
                    "uplo='L' results differ for mfi_zhpgv")
    end block

    ! n=0 and n=1
    block
        complex(REAL64) :: AP0(0), BP0(0), AP1(1), BP1(1)
        real(REAL64) :: W0(0), W1(1)
        integer :: info0
        call mfi_zhpgv(AP0, BP0, W0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_zhpgv")
        AP1 = 3.0_wp; BP1 = 2.0_wp
        call mfi_zhpgv(AP1, BP1, W1, info=info0)
        call assert(info0 == 0 .and. abs(W1(1) - 1.5_wp) < sqrt(epsilon(1.0_wp)), &
            "n=1 results differ for mfi_zhpgv")
    end block

    ! Invalid itype / short w are rejected
    call mfi_zhpgv(AP, BP, W_mfi, itype=4, info=info_mfi)
    call assert(info_mfi == -1001, "invalid itype not rejected by mfi_zhpgv")
    block
        real(REAL64) :: W_bad(1)
        complex(REAL64) :: Z_bad(2,3)
        W_bad = 0.0_wp
        call mfi_zhpgv(AP, BP, W_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short w not rejected by mfi_zhpgv")
        Z_bad = 0.0_wp
        call mfi_zhpgv(AP, BP, W_mfi, z=Z_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short z not rejected by mfi_zhpgv")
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


