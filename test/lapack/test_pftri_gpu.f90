  program test_pftri_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: spftri, dpftri, cpftri, zpftri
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
 call test_spftri_gpu 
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
        "testing [31ms[0m mfi_pftri ([32mGPU[0m) against [31mspftri[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dpftri_gpu 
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
        "testing [32md[0m mfi_pftri ([32mGPU[0m) against [32mdpftri[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cpftri_gpu 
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
        "testing [34mc[0m mfi_pftri ([32mGPU[0m) against [34mcpftri[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zpftri_gpu 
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
        "testing [33mz[0m mfi_pftri ([32mGPU[0m) against [33mzpftri[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_spftri_gpu
    use f77_lapack, only: spftri, spftrf, strttf, strttp, &
                          stfttp, spptrf, spptri
    use mfi_blas
    use mfi_lapack, only: mfi_pftri

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3, NP = N*(N+1)/2
    real(REAL32) :: A(N,N)
    real(REAL32) :: AP(NP), ARF(NP), ARF_rf(NP), ARF_mfi(NP)
    real(REAL32) :: AP_inv(NP), ARF_big(NP+1), ARF_one(1), ARF_one_rf(1)
    real(REAL32) :: tol
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    A(1,1) = 4.0_wp
    A(2,2) = 3.0_wp
    A(3,3) = 2.0_wp
    A(1,2) = 1.0_wp
    A(2,1) = 1.0_wp
    A(1,3) = 0.5_wp
    A(3,1) = 0.5_wp
    A(2,3) = 0.25_wp
    A(3,2) = 0.25_wp

    ! RFP Cholesky factor of A: full -> RFP -> factor
    call strttf('N', 'U', N, A, N, ARF, info)
    call assert(info == 0, "trttf failed")
    call spftrf('N', 'U', N, ARF, info)
    call assert(info == 0, "pftrf failed")

    ! Reference
    ARF_rf = ARF
    call spftri('N', 'U', N, ARF_rf, info_rf)
    call assert(info_rf == 0, "f77 spftri failed")

    ! mfi
    ARF_mfi = ARF
    call mfi_pftri(ARF_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ARF_mfi - ARF_rf) <= tol * max(1.0_wp, maxval(abs(ARF_rf)))), &
        "different results for mfi_pftri")

    ! A^-1: compare with the packed inverse from ?pptri
    call strttp('U', N, A, N, AP, info)
    call assert(info == 0, "trttp failed")
    call spptrf('U', N, AP, info)
    call assert(info == 0, "pptrf failed")
    call spptri('U', N, AP, info)
    call assert(info == 0, "pptri failed")
    call stfttp('N', 'U', N, ARF_mfi, AP_inv, info)
    call assert(info == 0, "tfttp failed")
    call assert(all(abs(AP_inv - AP) <= 10*tol * max(1.0_wp, maxval(abs(AP)))), &
        "mfi_pftri: inverse differs from ?pptri")

    ! Transposed RFP storage
    call strttf('T', 'U', N, A, N, ARF, info)
    call assert(info == 0, "trttf failed (transr = T)")
    call spftrf('T', 'U', N, ARF, info)
    call assert(info == 0, "pftrf failed (transr = T)")
    ARF_rf = ARF
    call spftri('T', 'U', N, ARF_rf, info_rf)
    ARF_mfi = ARF
    call mfi_pftri(ARF_mfi, transr='T', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ARF_mfi - ARF_rf) <= tol * max(1.0_wp, maxval(abs(ARF_rf)))), &
        "different results for mfi_pftri (transr = T)")

    ! Lower triangle
    call strttf('N', 'L', N, A, N, ARF, info)
    call assert(info == 0, "trttf failed (lower)")
    call spftrf('N', 'L', N, ARF, info)
    call assert(info == 0, "pftrf failed (lower)")
    ARF_rf = ARF
    call spftri('N', 'L', N, ARF_rf, info_rf)
    ARF_mfi = ARF
    call mfi_pftri(ARF_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ARF_mfi - ARF_rf) <= tol * max(1.0_wp, maxval(abs(ARF_rf)))), &
        "different results for mfi_pftri (lower)")

    ! Extra capacity: n is still derived from the packed order
    ARF_big(1:NP) = ARF
    call mfi_pftri(ARF_big, uplo='L', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(ARF_big(1:NP) - ARF_rf) <= tol * max(1.0_wp, maxval(abs(ARF_rf)))), &
        "extra capacity mishandled by mfi_pftri")

    ! n = 1
    ARF_one(1) = 4.0_wp
    ARF_one_rf(1) = 4.0_wp
    call spftri('N', 'U', 1, ARF_one_rf, info_rf)
    call mfi_pftri(ARF_one, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        abs(ARF_one(1) - ARF_one_rf(1)) <= tol * 4.0_wp, "n = 1 mishandled by mfi_pftri")

    ! n = 0
    call mfi_pftri(ARF_mfi(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_pftri")

    ! Wrong-type selector: 'T' is only valid for real types, 'C' for complex
    call mfi_pftri(ARF_mfi, transr='C', info=info_mfi)
    call assert(info_mfi == -1001, "wrong-type transr not rejected by mfi_pftri")

    ! Error paths
    ARF_mfi = ARF
    call mfi_pftri(ARF_mfi, transr='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid transr not rejected by mfi_pftri")
    call mfi_pftri(ARF_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_pftri")

    call mfi_force_cpu()
end subroutine
subroutine test_dpftri_gpu
    use f77_lapack, only: dpftri, dpftrf, dtrttf, dtrttp, &
                          dtfttp, dpptrf, dpptri
    use mfi_blas
    use mfi_lapack, only: mfi_pftri

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3, NP = N*(N+1)/2
    real(REAL64) :: A(N,N)
    real(REAL64) :: AP(NP), ARF(NP), ARF_rf(NP), ARF_mfi(NP)
    real(REAL64) :: AP_inv(NP), ARF_big(NP+1), ARF_one(1), ARF_one_rf(1)
    real(REAL64) :: tol
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    A(1,1) = 4.0_wp
    A(2,2) = 3.0_wp
    A(3,3) = 2.0_wp
    A(1,2) = 1.0_wp
    A(2,1) = 1.0_wp
    A(1,3) = 0.5_wp
    A(3,1) = 0.5_wp
    A(2,3) = 0.25_wp
    A(3,2) = 0.25_wp

    ! RFP Cholesky factor of A: full -> RFP -> factor
    call dtrttf('N', 'U', N, A, N, ARF, info)
    call assert(info == 0, "trttf failed")
    call dpftrf('N', 'U', N, ARF, info)
    call assert(info == 0, "pftrf failed")

    ! Reference
    ARF_rf = ARF
    call dpftri('N', 'U', N, ARF_rf, info_rf)
    call assert(info_rf == 0, "f77 dpftri failed")

    ! mfi
    ARF_mfi = ARF
    call mfi_pftri(ARF_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ARF_mfi - ARF_rf) <= tol * max(1.0_wp, maxval(abs(ARF_rf)))), &
        "different results for mfi_pftri")

    ! A^-1: compare with the packed inverse from ?pptri
    call dtrttp('U', N, A, N, AP, info)
    call assert(info == 0, "trttp failed")
    call dpptrf('U', N, AP, info)
    call assert(info == 0, "pptrf failed")
    call dpptri('U', N, AP, info)
    call assert(info == 0, "pptri failed")
    call dtfttp('N', 'U', N, ARF_mfi, AP_inv, info)
    call assert(info == 0, "tfttp failed")
    call assert(all(abs(AP_inv - AP) <= 10*tol * max(1.0_wp, maxval(abs(AP)))), &
        "mfi_pftri: inverse differs from ?pptri")

    ! Transposed RFP storage
    call dtrttf('T', 'U', N, A, N, ARF, info)
    call assert(info == 0, "trttf failed (transr = T)")
    call dpftrf('T', 'U', N, ARF, info)
    call assert(info == 0, "pftrf failed (transr = T)")
    ARF_rf = ARF
    call dpftri('T', 'U', N, ARF_rf, info_rf)
    ARF_mfi = ARF
    call mfi_pftri(ARF_mfi, transr='T', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ARF_mfi - ARF_rf) <= tol * max(1.0_wp, maxval(abs(ARF_rf)))), &
        "different results for mfi_pftri (transr = T)")

    ! Lower triangle
    call dtrttf('N', 'L', N, A, N, ARF, info)
    call assert(info == 0, "trttf failed (lower)")
    call dpftrf('N', 'L', N, ARF, info)
    call assert(info == 0, "pftrf failed (lower)")
    ARF_rf = ARF
    call dpftri('N', 'L', N, ARF_rf, info_rf)
    ARF_mfi = ARF
    call mfi_pftri(ARF_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ARF_mfi - ARF_rf) <= tol * max(1.0_wp, maxval(abs(ARF_rf)))), &
        "different results for mfi_pftri (lower)")

    ! Extra capacity: n is still derived from the packed order
    ARF_big(1:NP) = ARF
    call mfi_pftri(ARF_big, uplo='L', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(ARF_big(1:NP) - ARF_rf) <= tol * max(1.0_wp, maxval(abs(ARF_rf)))), &
        "extra capacity mishandled by mfi_pftri")

    ! n = 1
    ARF_one(1) = 4.0_wp
    ARF_one_rf(1) = 4.0_wp
    call dpftri('N', 'U', 1, ARF_one_rf, info_rf)
    call mfi_pftri(ARF_one, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        abs(ARF_one(1) - ARF_one_rf(1)) <= tol * 4.0_wp, "n = 1 mishandled by mfi_pftri")

    ! n = 0
    call mfi_pftri(ARF_mfi(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_pftri")

    ! Wrong-type selector: 'T' is only valid for real types, 'C' for complex
    call mfi_pftri(ARF_mfi, transr='C', info=info_mfi)
    call assert(info_mfi == -1001, "wrong-type transr not rejected by mfi_pftri")

    ! Error paths
    ARF_mfi = ARF
    call mfi_pftri(ARF_mfi, transr='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid transr not rejected by mfi_pftri")
    call mfi_pftri(ARF_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_pftri")

    call mfi_force_cpu()
end subroutine
subroutine test_cpftri_gpu
    use f77_lapack, only: cpftri, cpftrf, ctrttf, ctrttp, &
                          ctfttp, cpptrf, cpptri
    use mfi_blas
    use mfi_lapack, only: mfi_pftri

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3, NP = N*(N+1)/2
    complex(REAL32) :: A(N,N)
    complex(REAL32) :: AP(NP), ARF(NP), ARF_rf(NP), ARF_mfi(NP)
    complex(REAL32) :: AP_inv(NP), ARF_big(NP+1), ARF_one(1), ARF_one_rf(1)
    real(REAL32) :: tol
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    A(1,1) = 4.0_wp
    A(2,2) = 3.0_wp
    A(3,3) = 2.0_wp
    A(1,2) = 1.0_wp
    A(2,1) = 1.0_wp
    A(1,3) = 0.5_wp
    A(3,1) = 0.5_wp
    A(2,3) = 0.25_wp
    A(3,2) = 0.25_wp
    A(1,2) = cmplx(1.0_wp, 0.5_wp, wp)
    A(2,1) = cmplx(1.0_wp, -0.5_wp, wp)

    ! RFP Cholesky factor of A: full -> RFP -> factor
    call ctrttf('N', 'U', N, A, N, ARF, info)
    call assert(info == 0, "trttf failed")
    call cpftrf('N', 'U', N, ARF, info)
    call assert(info == 0, "pftrf failed")

    ! Reference
    ARF_rf = ARF
    call cpftri('N', 'U', N, ARF_rf, info_rf)
    call assert(info_rf == 0, "f77 cpftri failed")

    ! mfi
    ARF_mfi = ARF
    call mfi_pftri(ARF_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ARF_mfi - ARF_rf) <= tol * max(1.0_wp, maxval(abs(ARF_rf)))), &
        "different results for mfi_pftri")

    ! A^-1: compare with the packed inverse from ?pptri
    call ctrttp('U', N, A, N, AP, info)
    call assert(info == 0, "trttp failed")
    call cpptrf('U', N, AP, info)
    call assert(info == 0, "pptrf failed")
    call cpptri('U', N, AP, info)
    call assert(info == 0, "pptri failed")
    call ctfttp('N', 'U', N, ARF_mfi, AP_inv, info)
    call assert(info == 0, "tfttp failed")
    call assert(all(abs(AP_inv - AP) <= 10*tol * max(1.0_wp, maxval(abs(AP)))), &
        "mfi_pftri: inverse differs from ?pptri")

    ! Transposed RFP storage
    call ctrttf('C', 'U', N, A, N, ARF, info)
    call assert(info == 0, "trttf failed (transr = C)")
    call cpftrf('C', 'U', N, ARF, info)
    call assert(info == 0, "pftrf failed (transr = C)")
    ARF_rf = ARF
    call cpftri('C', 'U', N, ARF_rf, info_rf)
    ARF_mfi = ARF
    call mfi_pftri(ARF_mfi, transr='C', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ARF_mfi - ARF_rf) <= tol * max(1.0_wp, maxval(abs(ARF_rf)))), &
        "different results for mfi_pftri (transr = C)")

    ! Lower triangle
    call ctrttf('N', 'L', N, A, N, ARF, info)
    call assert(info == 0, "trttf failed (lower)")
    call cpftrf('N', 'L', N, ARF, info)
    call assert(info == 0, "pftrf failed (lower)")
    ARF_rf = ARF
    call cpftri('N', 'L', N, ARF_rf, info_rf)
    ARF_mfi = ARF
    call mfi_pftri(ARF_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ARF_mfi - ARF_rf) <= tol * max(1.0_wp, maxval(abs(ARF_rf)))), &
        "different results for mfi_pftri (lower)")

    ! Extra capacity: n is still derived from the packed order
    ARF_big(1:NP) = ARF
    call mfi_pftri(ARF_big, uplo='L', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(ARF_big(1:NP) - ARF_rf) <= tol * max(1.0_wp, maxval(abs(ARF_rf)))), &
        "extra capacity mishandled by mfi_pftri")

    ! n = 1
    ARF_one(1) = 4.0_wp
    ARF_one_rf(1) = 4.0_wp
    call cpftri('N', 'U', 1, ARF_one_rf, info_rf)
    call mfi_pftri(ARF_one, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        abs(ARF_one(1) - ARF_one_rf(1)) <= tol * 4.0_wp, "n = 1 mishandled by mfi_pftri")

    ! n = 0
    call mfi_pftri(ARF_mfi(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_pftri")

    ! Wrong-type selector: 'T' is only valid for real types, 'C' for complex
    call mfi_pftri(ARF_mfi, transr='T', info=info_mfi)
    call assert(info_mfi == -1001, "wrong-type transr not rejected by mfi_pftri")

    ! Error paths
    ARF_mfi = ARF
    call mfi_pftri(ARF_mfi, transr='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid transr not rejected by mfi_pftri")
    call mfi_pftri(ARF_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_pftri")

    call mfi_force_cpu()
end subroutine
subroutine test_zpftri_gpu
    use f77_lapack, only: zpftri, zpftrf, ztrttf, ztrttp, &
                          ztfttp, zpptrf, zpptri
    use mfi_blas
    use mfi_lapack, only: mfi_pftri

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3, NP = N*(N+1)/2
    complex(REAL64) :: A(N,N)
    complex(REAL64) :: AP(NP), ARF(NP), ARF_rf(NP), ARF_mfi(NP)
    complex(REAL64) :: AP_inv(NP), ARF_big(NP+1), ARF_one(1), ARF_one_rf(1)
    real(REAL64) :: tol
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    A(1,1) = 4.0_wp
    A(2,2) = 3.0_wp
    A(3,3) = 2.0_wp
    A(1,2) = 1.0_wp
    A(2,1) = 1.0_wp
    A(1,3) = 0.5_wp
    A(3,1) = 0.5_wp
    A(2,3) = 0.25_wp
    A(3,2) = 0.25_wp
    A(1,2) = cmplx(1.0_wp, 0.5_wp, wp)
    A(2,1) = cmplx(1.0_wp, -0.5_wp, wp)

    ! RFP Cholesky factor of A: full -> RFP -> factor
    call ztrttf('N', 'U', N, A, N, ARF, info)
    call assert(info == 0, "trttf failed")
    call zpftrf('N', 'U', N, ARF, info)
    call assert(info == 0, "pftrf failed")

    ! Reference
    ARF_rf = ARF
    call zpftri('N', 'U', N, ARF_rf, info_rf)
    call assert(info_rf == 0, "f77 zpftri failed")

    ! mfi
    ARF_mfi = ARF
    call mfi_pftri(ARF_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ARF_mfi - ARF_rf) <= tol * max(1.0_wp, maxval(abs(ARF_rf)))), &
        "different results for mfi_pftri")

    ! A^-1: compare with the packed inverse from ?pptri
    call ztrttp('U', N, A, N, AP, info)
    call assert(info == 0, "trttp failed")
    call zpptrf('U', N, AP, info)
    call assert(info == 0, "pptrf failed")
    call zpptri('U', N, AP, info)
    call assert(info == 0, "pptri failed")
    call ztfttp('N', 'U', N, ARF_mfi, AP_inv, info)
    call assert(info == 0, "tfttp failed")
    call assert(all(abs(AP_inv - AP) <= 10*tol * max(1.0_wp, maxval(abs(AP)))), &
        "mfi_pftri: inverse differs from ?pptri")

    ! Transposed RFP storage
    call ztrttf('C', 'U', N, A, N, ARF, info)
    call assert(info == 0, "trttf failed (transr = C)")
    call zpftrf('C', 'U', N, ARF, info)
    call assert(info == 0, "pftrf failed (transr = C)")
    ARF_rf = ARF
    call zpftri('C', 'U', N, ARF_rf, info_rf)
    ARF_mfi = ARF
    call mfi_pftri(ARF_mfi, transr='C', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ARF_mfi - ARF_rf) <= tol * max(1.0_wp, maxval(abs(ARF_rf)))), &
        "different results for mfi_pftri (transr = C)")

    ! Lower triangle
    call ztrttf('N', 'L', N, A, N, ARF, info)
    call assert(info == 0, "trttf failed (lower)")
    call zpftrf('N', 'L', N, ARF, info)
    call assert(info == 0, "pftrf failed (lower)")
    ARF_rf = ARF
    call zpftri('N', 'L', N, ARF_rf, info_rf)
    ARF_mfi = ARF
    call mfi_pftri(ARF_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ARF_mfi - ARF_rf) <= tol * max(1.0_wp, maxval(abs(ARF_rf)))), &
        "different results for mfi_pftri (lower)")

    ! Extra capacity: n is still derived from the packed order
    ARF_big(1:NP) = ARF
    call mfi_pftri(ARF_big, uplo='L', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(ARF_big(1:NP) - ARF_rf) <= tol * max(1.0_wp, maxval(abs(ARF_rf)))), &
        "extra capacity mishandled by mfi_pftri")

    ! n = 1
    ARF_one(1) = 4.0_wp
    ARF_one_rf(1) = 4.0_wp
    call zpftri('N', 'U', 1, ARF_one_rf, info_rf)
    call mfi_pftri(ARF_one, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        abs(ARF_one(1) - ARF_one_rf(1)) <= tol * 4.0_wp, "n = 1 mishandled by mfi_pftri")

    ! n = 0
    call mfi_pftri(ARF_mfi(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_pftri")

    ! Wrong-type selector: 'T' is only valid for real types, 'C' for complex
    call mfi_pftri(ARF_mfi, transr='T', info=info_mfi)
    call assert(info_mfi == -1001, "wrong-type transr not rejected by mfi_pftri")

    ! Error paths
    ARF_mfi = ARF
    call mfi_pftri(ARF_mfi, transr='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid transr not rejected by mfi_pftri")
    call mfi_pftri(ARF_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_pftri")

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


