  program test_hptrf_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: chptrf, zhptrf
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
 call test_chptrf_gpu 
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
        "testing [34mc[0m mfi_hptrf ([32mGPU[0m) against [34mchptrf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zhptrf_gpu 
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
        "testing [33mz[0m mfi_hptrf ([32mGPU[0m) against [33mzhptrf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_chptrf_gpu
    use f77_lapack, only: chptrf
    use mfi_blas
    use mfi_lapack, only: mfi_hptrf, mfi_chptrf

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3, NP = N*(N+1)/2
    complex(REAL32) :: AP(NP), AP_rf(NP), AP_mfi(NP)
    integer :: IPIV_rf(N), IPIV_mfi(N), i
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Packed upper triangle of a Hermitian indefinite matrix
    AP = 0.0_wp
    AP(1) = 2.0_wp; AP(2) = cmplx(1.0_wp, 0.5_wp, wp); AP(3) = 0.0_wp
    AP(4) = 0.0_wp; AP(5) = cmplx(1.0_wp, -0.5_wp, wp); AP(6) = 2.0_wp

    ! Test f77 interface
    AP_rf = AP
    call chptrf('U', N, AP_rf, IPIV_rf, info_rf)
    call assert(info_rf == 0, "f77 chptrf failed")
    call assert(any(IPIV_rf /= [(i, i=1,N)]), "reference did not pivot")

    ! Test mfi interface (ipiv present)
    AP_mfi = AP
    IPIV_mfi = 0
    call mfi_chptrf(AP_mfi, ipiv=IPIV_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(IPIV_mfi == IPIV_rf), "different results for mfi_chptrf")

    ! ipiv omitted
    AP_mfi = AP
    call mfi_hptrf(AP_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_hptrf without ipiv")

    ! Lower triangle
    block
        complex(REAL32) :: AP_L(NP), AP_L_rf(NP)
        integer :: IPIV_L(N), IPIV_L_mfi(N), info_L
        AP_L(1) = 2.0_wp; AP_L(2) = conjg(AP(2)); AP_L(3) = 0.0_wp
        AP_L(4) = 0.0_wp; AP_L(5) = conjg(AP(5)); AP_L(6) = 2.0_wp
        AP_L_rf = AP_L
        call chptrf('L', N, AP_L_rf, IPIV_L, info_L)
        call assert(info_L == 0, "f77 chptrf failed (uplo='L')")
        call mfi_chptrf(AP_L, ipiv=IPIV_L_mfi, uplo='L', info=info_mfi)
        call assert(info_mfi == info_L .and. &
                    all(abs(AP_L - AP_L_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(IPIV_L_mfi == IPIV_L), "uplo='L' results differ for mfi_chptrf")
    end block

    ! n derivation edges
    block
        complex(REAL32) :: AP0(0), AP1(1), AP1_rf(1), AP_extra(NP+1)
        integer :: IPIV1(1), IPIV1_rf(1), info0, info1_rf
        call mfi_chptrf(AP0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_chptrf")
        AP1 = 4.0_wp
        AP1_rf = AP1
        call chptrf('U', 1, AP1_rf, IPIV1_rf, info1_rf)
        call mfi_chptrf(AP1, ipiv=IPIV1, info=info0)
        call assert(info0 == info1_rf .and. abs(AP1(1) - AP1_rf(1)) < sqrt(epsilon(1.0_wp)) .and. &
                    all(IPIV1 == IPIV1_rf), "n=1 results differ for mfi_chptrf")
        AP_extra = -99.0_wp
        AP_extra(1:NP) = AP
        call mfi_chptrf(AP_extra, info=info0)
        call assert(info0 == 0 .and. all(abs(AP_extra(1:NP) - AP_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    abs(AP_extra(NP+1) - (-99.0_wp)) < sqrt(epsilon(1.0_wp)), &
                    "extra ap capacity mishandled by mfi_chptrf")
    end block

    ! Singular factor reports info > 0 (same as the reference)
    block
        complex(REAL32) :: AP_s(NP), AP_s_rf(NP)
        integer :: IP_s(N), IP_s_rf(N), info_s, info_s_rf
        AP_s = 0.0_wp
        AP_s_rf = AP_s
        call chptrf('U', N, AP_s_rf, IP_s_rf, info_s_rf)
        call mfi_chptrf(AP_s, ipiv=IP_s, info=info_s)
        call assert(info_s == info_s_rf .and. info_s > 0, &
            "singular factor not reported by mfi_chptrf")
    end block

    ! Short ipiv and invalid uplo must be rejected
    block
        integer :: IPIV_bad(1), info0
        IPIV_bad = 0
        AP_mfi = AP
        call mfi_chptrf(AP_mfi, ipiv=IPIV_bad, info=info0)
        call assert(info0 == -1001, "short ipiv not rejected by mfi_chptrf")
        call mfi_chptrf(AP_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_chptrf")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zhptrf_gpu
    use f77_lapack, only: zhptrf
    use mfi_blas
    use mfi_lapack, only: mfi_hptrf, mfi_zhptrf

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3, NP = N*(N+1)/2
    complex(REAL64) :: AP(NP), AP_rf(NP), AP_mfi(NP)
    integer :: IPIV_rf(N), IPIV_mfi(N), i
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Packed upper triangle of a Hermitian indefinite matrix
    AP = 0.0_wp
    AP(1) = 2.0_wp; AP(2) = cmplx(1.0_wp, 0.5_wp, wp); AP(3) = 0.0_wp
    AP(4) = 0.0_wp; AP(5) = cmplx(1.0_wp, -0.5_wp, wp); AP(6) = 2.0_wp

    ! Test f77 interface
    AP_rf = AP
    call zhptrf('U', N, AP_rf, IPIV_rf, info_rf)
    call assert(info_rf == 0, "f77 zhptrf failed")
    call assert(any(IPIV_rf /= [(i, i=1,N)]), "reference did not pivot")

    ! Test mfi interface (ipiv present)
    AP_mfi = AP
    IPIV_mfi = 0
    call mfi_zhptrf(AP_mfi, ipiv=IPIV_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(IPIV_mfi == IPIV_rf), "different results for mfi_zhptrf")

    ! ipiv omitted
    AP_mfi = AP
    call mfi_hptrf(AP_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(AP_mfi - AP_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_hptrf without ipiv")

    ! Lower triangle
    block
        complex(REAL64) :: AP_L(NP), AP_L_rf(NP)
        integer :: IPIV_L(N), IPIV_L_mfi(N), info_L
        AP_L(1) = 2.0_wp; AP_L(2) = conjg(AP(2)); AP_L(3) = 0.0_wp
        AP_L(4) = 0.0_wp; AP_L(5) = conjg(AP(5)); AP_L(6) = 2.0_wp
        AP_L_rf = AP_L
        call zhptrf('L', N, AP_L_rf, IPIV_L, info_L)
        call assert(info_L == 0, "f77 zhptrf failed (uplo='L')")
        call mfi_zhptrf(AP_L, ipiv=IPIV_L_mfi, uplo='L', info=info_mfi)
        call assert(info_mfi == info_L .and. &
                    all(abs(AP_L - AP_L_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(IPIV_L_mfi == IPIV_L), "uplo='L' results differ for mfi_zhptrf")
    end block

    ! n derivation edges
    block
        complex(REAL64) :: AP0(0), AP1(1), AP1_rf(1), AP_extra(NP+1)
        integer :: IPIV1(1), IPIV1_rf(1), info0, info1_rf
        call mfi_zhptrf(AP0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_zhptrf")
        AP1 = 4.0_wp
        AP1_rf = AP1
        call zhptrf('U', 1, AP1_rf, IPIV1_rf, info1_rf)
        call mfi_zhptrf(AP1, ipiv=IPIV1, info=info0)
        call assert(info0 == info1_rf .and. abs(AP1(1) - AP1_rf(1)) < sqrt(epsilon(1.0_wp)) .and. &
                    all(IPIV1 == IPIV1_rf), "n=1 results differ for mfi_zhptrf")
        AP_extra = -99.0_wp
        AP_extra(1:NP) = AP
        call mfi_zhptrf(AP_extra, info=info0)
        call assert(info0 == 0 .and. all(abs(AP_extra(1:NP) - AP_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    abs(AP_extra(NP+1) - (-99.0_wp)) < sqrt(epsilon(1.0_wp)), &
                    "extra ap capacity mishandled by mfi_zhptrf")
    end block

    ! Singular factor reports info > 0 (same as the reference)
    block
        complex(REAL64) :: AP_s(NP), AP_s_rf(NP)
        integer :: IP_s(N), IP_s_rf(N), info_s, info_s_rf
        AP_s = 0.0_wp
        AP_s_rf = AP_s
        call zhptrf('U', N, AP_s_rf, IP_s_rf, info_s_rf)
        call mfi_zhptrf(AP_s, ipiv=IP_s, info=info_s)
        call assert(info_s == info_s_rf .and. info_s > 0, &
            "singular factor not reported by mfi_zhptrf")
    end block

    ! Short ipiv and invalid uplo must be rejected
    block
        integer :: IPIV_bad(1), info0
        IPIV_bad = 0
        AP_mfi = AP
        call mfi_zhptrf(AP_mfi, ipiv=IPIV_bad, info=info0)
        call assert(info0 == -1001, "short ipiv not rejected by mfi_zhptrf")
        call mfi_zhptrf(AP_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_zhptrf")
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


