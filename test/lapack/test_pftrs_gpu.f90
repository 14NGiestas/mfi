  program test_pftrs_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: spftrs, dpftrs, cpftrs, zpftrs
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
 call test_spftrs_gpu 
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
        "testing [31ms[0m mfi_pftrs ([32mGPU[0m) against [31mspftrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dpftrs_gpu 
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
        "testing [32md[0m mfi_pftrs ([32mGPU[0m) against [32mdpftrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cpftrs_gpu 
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
        "testing [34mc[0m mfi_pftrs ([32mGPU[0m) against [34mcpftrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zpftrs_gpu 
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
        "testing [33mz[0m mfi_pftrs ([32mGPU[0m) against [33mzpftrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_spftrs_gpu
    use f77_lapack, only: spftrs, sppsv
    use mfi_blas
    use mfi_lapack, only: mfi_pftrs, mfi_spftrs

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NP = N*(N+1)/2, NRHS = 2
    real(REAL32) :: AP(NP), AP_f(NP), A_save(NP), B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: info, info_rf, info_mfi

    interface
        subroutine stpttf(transr, uplo, n, ap, arf, info)
            import :: REAL32
            character, intent(in) :: transr, uplo
            integer, intent(in) :: n
            real(REAL32), intent(in) :: ap(*)
            real(REAL32), intent(out) :: arf(*)
            integer, intent(out) :: info
        end subroutine
    end interface

    call mfi_force_gpu()

    ! Packed SPD matrix (diagonal 4, Hermitian off-diagonals -1-/+0.5i) and its Cholesky factor
    AP = 0.0_wp
    AP(1) = 4.0_wp; AP(2) = -cmplx(1.0_wp, 0.5_wp, wp); AP(3) = 4.0_wp
    AP(4) = 0.0_wp; AP(5) = -cmplx(1.0_wp, -0.5_wp, wp); AP(6) = 4.0_wp
    AP(7) = 0.0_wp; AP(8) = 0.0_wp; AP(9) = -cmplx(1.0_wp, 0.5_wp, wp); AP(10) = 4.0_wp
    B = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                 cmplx(3.0_wp, 0.5_wp, wp), cmplx(4.0_wp, 0.0_wp, wp), &
                 cmplx(-1.0_wp, 0.0_wp, wp), cmplx(0.5_wp, 1.0_wp, wp), &
                 cmplx(2.0_wp, -0.5_wp, wp), cmplx(1.0_wp, 0.0_wp, wp)], [N,NRHS])

    ! Factorize the packed matrix (AP_f holds the packed Cholesky factor)
    AP_f = AP
    B_rf = B
    call sppsv('U', N, NRHS, AP_f, B_rf, N, info)
    call assert(info == 0, "f77 sppsv failed")

    ! Convert the packed factor to RFP (the input ?pftrs expects) and solve
    call stpttf('N', 'U', N, AP_f, AP, info)
    call assert(info == 0, "f77 stpttf failed")

    B_rf = B
    call spftrs('N', 'U', N, NRHS, AP, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 spftrs failed")
    A_save = AP
    B_mfi = B
    call mfi_spftrs(AP, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(AP == A_save), "different results for mfi_spftrs")

    ! Transposed (real) / conjugate-transposed (complex) RFP storage
    block
        real(REAL32) :: AR(NP)
        integer :: info_T, info_T_rf
        call stpttf("T", 'U', N, AP_f, AR, info_T_rf)
        call assert(info_T_rf == 0, "f77 stpttf failed (transposed)")
        B_rf = B
        call spftrs("T", 'U', N, NRHS, AR, B_rf, N, info_T_rf)
        call assert(info_T_rf == 0, "f77 spftrs failed (transposed)")
        B_mfi = B
        call mfi_spftrs(AR, B_mfi, transr="T", info=info_T)
        call assert(info_T == info_T_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                    "transposed results differ for mfi_spftrs")
    end block

    ! Generic entry, lower triangle (refactor and convert)
    block
        real(REAL32) :: APL(NP), B_L(N,NRHS), B_L_rf(N,NRHS)
        integer :: info_L
        APL = 0.0_wp
        APL(1) = 4.0_wp; APL(2) = -cmplx(1.0_wp, -0.5_wp, wp); APL(3) = 0.0_wp; APL(4) = 0.0_wp
        APL(5) = 4.0_wp; APL(6) = -cmplx(1.0_wp, -0.5_wp, wp); APL(7) = 0.0_wp
        APL(8) = 4.0_wp; APL(9) = -cmplx(1.0_wp, -0.5_wp, wp); APL(10) = 4.0_wp
        B_L_rf = B
        call sppsv('L', N, NRHS, APL, B_L_rf, N, info)
        call assert(info == 0, "f77 sppsv failed (uplo='L')")
        call stpttf('N', 'L', N, APL, AP, info)
        call assert(info == 0, "f77 stpttf failed (uplo='L')")
        B_L_rf = B
        call spftrs('N', 'L', N, NRHS, AP, B_L_rf, N, info_L)
        call assert(info_L == 0, "f77 spftrs failed (uplo='L')")
        B_L = B
        call mfi_pftrs(AP, B_L, uplo='L', info=info_mfi)
        call assert(info_mfi == info_L .and. all(abs(B_L - B_L_rf) < sqrt(epsilon(1.0_wp))), &
                    "uplo='L' results differ for mfi_pftrs")
    end block

    ! n=0
    block
        real(REAL32) :: A0(0), B0(0,NRHS)
        integer :: info0
        call mfi_spftrs(A0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_spftrs")
    end block

    ! Invalid transr/uplo and short b are rejected
    block
        real(REAL32) :: B_bad(1,NRHS)
        integer :: info0
        B_bad = 0.0_wp
        call mfi_spftrs(AP, B_mfi, transr='X', info=info0)
        call assert(info0 == -1001, "invalid transr not rejected by mfi_spftrs")
        call mfi_spftrs(AP, B_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_spftrs")
        call mfi_spftrs(AP, B_bad, info=info0)
        call assert(info0 == -1001, "short b not rejected by mfi_spftrs")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dpftrs_gpu
    use f77_lapack, only: dpftrs, dppsv
    use mfi_blas
    use mfi_lapack, only: mfi_pftrs, mfi_dpftrs

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NP = N*(N+1)/2, NRHS = 2
    real(REAL64) :: AP(NP), AP_f(NP), A_save(NP), B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: info, info_rf, info_mfi

    interface
        subroutine dtpttf(transr, uplo, n, ap, arf, info)
            import :: REAL64
            character, intent(in) :: transr, uplo
            integer, intent(in) :: n
            real(REAL64), intent(in) :: ap(*)
            real(REAL64), intent(out) :: arf(*)
            integer, intent(out) :: info
        end subroutine
    end interface

    call mfi_force_gpu()

    ! Packed SPD matrix (diagonal 4, Hermitian off-diagonals -1-/+0.5i) and its Cholesky factor
    AP = 0.0_wp
    AP(1) = 4.0_wp; AP(2) = -cmplx(1.0_wp, 0.5_wp, wp); AP(3) = 4.0_wp
    AP(4) = 0.0_wp; AP(5) = -cmplx(1.0_wp, -0.5_wp, wp); AP(6) = 4.0_wp
    AP(7) = 0.0_wp; AP(8) = 0.0_wp; AP(9) = -cmplx(1.0_wp, 0.5_wp, wp); AP(10) = 4.0_wp
    B = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                 cmplx(3.0_wp, 0.5_wp, wp), cmplx(4.0_wp, 0.0_wp, wp), &
                 cmplx(-1.0_wp, 0.0_wp, wp), cmplx(0.5_wp, 1.0_wp, wp), &
                 cmplx(2.0_wp, -0.5_wp, wp), cmplx(1.0_wp, 0.0_wp, wp)], [N,NRHS])

    ! Factorize the packed matrix (AP_f holds the packed Cholesky factor)
    AP_f = AP
    B_rf = B
    call dppsv('U', N, NRHS, AP_f, B_rf, N, info)
    call assert(info == 0, "f77 dppsv failed")

    ! Convert the packed factor to RFP (the input ?pftrs expects) and solve
    call dtpttf('N', 'U', N, AP_f, AP, info)
    call assert(info == 0, "f77 dtpttf failed")

    B_rf = B
    call dpftrs('N', 'U', N, NRHS, AP, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 dpftrs failed")
    A_save = AP
    B_mfi = B
    call mfi_dpftrs(AP, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(AP == A_save), "different results for mfi_dpftrs")

    ! Transposed (real) / conjugate-transposed (complex) RFP storage
    block
        real(REAL64) :: AR(NP)
        integer :: info_T, info_T_rf
        call dtpttf("T", 'U', N, AP_f, AR, info_T_rf)
        call assert(info_T_rf == 0, "f77 dtpttf failed (transposed)")
        B_rf = B
        call dpftrs("T", 'U', N, NRHS, AR, B_rf, N, info_T_rf)
        call assert(info_T_rf == 0, "f77 dpftrs failed (transposed)")
        B_mfi = B
        call mfi_dpftrs(AR, B_mfi, transr="T", info=info_T)
        call assert(info_T == info_T_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                    "transposed results differ for mfi_dpftrs")
    end block

    ! Generic entry, lower triangle (refactor and convert)
    block
        real(REAL64) :: APL(NP), B_L(N,NRHS), B_L_rf(N,NRHS)
        integer :: info_L
        APL = 0.0_wp
        APL(1) = 4.0_wp; APL(2) = -cmplx(1.0_wp, -0.5_wp, wp); APL(3) = 0.0_wp; APL(4) = 0.0_wp
        APL(5) = 4.0_wp; APL(6) = -cmplx(1.0_wp, -0.5_wp, wp); APL(7) = 0.0_wp
        APL(8) = 4.0_wp; APL(9) = -cmplx(1.0_wp, -0.5_wp, wp); APL(10) = 4.0_wp
        B_L_rf = B
        call dppsv('L', N, NRHS, APL, B_L_rf, N, info)
        call assert(info == 0, "f77 dppsv failed (uplo='L')")
        call dtpttf('N', 'L', N, APL, AP, info)
        call assert(info == 0, "f77 dtpttf failed (uplo='L')")
        B_L_rf = B
        call dpftrs('N', 'L', N, NRHS, AP, B_L_rf, N, info_L)
        call assert(info_L == 0, "f77 dpftrs failed (uplo='L')")
        B_L = B
        call mfi_pftrs(AP, B_L, uplo='L', info=info_mfi)
        call assert(info_mfi == info_L .and. all(abs(B_L - B_L_rf) < sqrt(epsilon(1.0_wp))), &
                    "uplo='L' results differ for mfi_pftrs")
    end block

    ! n=0
    block
        real(REAL64) :: A0(0), B0(0,NRHS)
        integer :: info0
        call mfi_dpftrs(A0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_dpftrs")
    end block

    ! Invalid transr/uplo and short b are rejected
    block
        real(REAL64) :: B_bad(1,NRHS)
        integer :: info0
        B_bad = 0.0_wp
        call mfi_dpftrs(AP, B_mfi, transr='X', info=info0)
        call assert(info0 == -1001, "invalid transr not rejected by mfi_dpftrs")
        call mfi_dpftrs(AP, B_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_dpftrs")
        call mfi_dpftrs(AP, B_bad, info=info0)
        call assert(info0 == -1001, "short b not rejected by mfi_dpftrs")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_cpftrs_gpu
    use f77_lapack, only: cpftrs, cppsv
    use mfi_blas
    use mfi_lapack, only: mfi_pftrs, mfi_cpftrs

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NP = N*(N+1)/2, NRHS = 2
    complex(REAL32) :: AP(NP), AP_f(NP), A_save(NP), B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: info, info_rf, info_mfi

    interface
        subroutine ctpttf(transr, uplo, n, ap, arf, info)
            import :: REAL32
            character, intent(in) :: transr, uplo
            integer, intent(in) :: n
            complex(REAL32), intent(in) :: ap(*)
            complex(REAL32), intent(out) :: arf(*)
            integer, intent(out) :: info
        end subroutine
    end interface

    call mfi_force_gpu()

    ! Packed SPD matrix (diagonal 4, Hermitian off-diagonals -1-/+0.5i) and its Cholesky factor
    AP = 0.0_wp
    AP(1) = 4.0_wp; AP(2) = -cmplx(1.0_wp, 0.5_wp, wp); AP(3) = 4.0_wp
    AP(4) = 0.0_wp; AP(5) = -cmplx(1.0_wp, -0.5_wp, wp); AP(6) = 4.0_wp
    AP(7) = 0.0_wp; AP(8) = 0.0_wp; AP(9) = -cmplx(1.0_wp, 0.5_wp, wp); AP(10) = 4.0_wp
    B = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                 cmplx(3.0_wp, 0.5_wp, wp), cmplx(4.0_wp, 0.0_wp, wp), &
                 cmplx(-1.0_wp, 0.0_wp, wp), cmplx(0.5_wp, 1.0_wp, wp), &
                 cmplx(2.0_wp, -0.5_wp, wp), cmplx(1.0_wp, 0.0_wp, wp)], [N,NRHS])

    ! Factorize the packed matrix (AP_f holds the packed Cholesky factor)
    AP_f = AP
    B_rf = B
    call cppsv('U', N, NRHS, AP_f, B_rf, N, info)
    call assert(info == 0, "f77 cppsv failed")

    ! Convert the packed factor to RFP (the input ?pftrs expects) and solve
    call ctpttf('N', 'U', N, AP_f, AP, info)
    call assert(info == 0, "f77 ctpttf failed")

    B_rf = B
    call cpftrs('N', 'U', N, NRHS, AP, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 cpftrs failed")
    A_save = AP
    B_mfi = B
    call mfi_cpftrs(AP, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(AP == A_save), "different results for mfi_cpftrs")

    ! Transposed (real) / conjugate-transposed (complex) RFP storage
    block
        complex(REAL32) :: AR(NP)
        integer :: info_T, info_T_rf
        call ctpttf("C", 'U', N, AP_f, AR, info_T_rf)
        call assert(info_T_rf == 0, "f77 ctpttf failed (transposed)")
        B_rf = B
        call cpftrs("C", 'U', N, NRHS, AR, B_rf, N, info_T_rf)
        call assert(info_T_rf == 0, "f77 cpftrs failed (transposed)")
        B_mfi = B
        call mfi_cpftrs(AR, B_mfi, transr="C", info=info_T)
        call assert(info_T == info_T_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                    "transposed results differ for mfi_cpftrs")
    end block

    ! Generic entry, lower triangle (refactor and convert)
    block
        complex(REAL32) :: APL(NP), B_L(N,NRHS), B_L_rf(N,NRHS)
        integer :: info_L
        APL = 0.0_wp
        APL(1) = 4.0_wp; APL(2) = -cmplx(1.0_wp, -0.5_wp, wp); APL(3) = 0.0_wp; APL(4) = 0.0_wp
        APL(5) = 4.0_wp; APL(6) = -cmplx(1.0_wp, -0.5_wp, wp); APL(7) = 0.0_wp
        APL(8) = 4.0_wp; APL(9) = -cmplx(1.0_wp, -0.5_wp, wp); APL(10) = 4.0_wp
        B_L_rf = B
        call cppsv('L', N, NRHS, APL, B_L_rf, N, info)
        call assert(info == 0, "f77 cppsv failed (uplo='L')")
        call ctpttf('N', 'L', N, APL, AP, info)
        call assert(info == 0, "f77 ctpttf failed (uplo='L')")
        B_L_rf = B
        call cpftrs('N', 'L', N, NRHS, AP, B_L_rf, N, info_L)
        call assert(info_L == 0, "f77 cpftrs failed (uplo='L')")
        B_L = B
        call mfi_pftrs(AP, B_L, uplo='L', info=info_mfi)
        call assert(info_mfi == info_L .and. all(abs(B_L - B_L_rf) < sqrt(epsilon(1.0_wp))), &
                    "uplo='L' results differ for mfi_pftrs")
    end block

    ! n=0
    block
        complex(REAL32) :: A0(0), B0(0,NRHS)
        integer :: info0
        call mfi_cpftrs(A0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_cpftrs")
    end block

    ! Invalid transr/uplo and short b are rejected
    block
        complex(REAL32) :: B_bad(1,NRHS)
        integer :: info0
        B_bad = 0.0_wp
        call mfi_cpftrs(AP, B_mfi, transr='X', info=info0)
        call assert(info0 == -1001, "invalid transr not rejected by mfi_cpftrs")
        call mfi_cpftrs(AP, B_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_cpftrs")
        call mfi_cpftrs(AP, B_bad, info=info0)
        call assert(info0 == -1001, "short b not rejected by mfi_cpftrs")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zpftrs_gpu
    use f77_lapack, only: zpftrs, zppsv
    use mfi_blas
    use mfi_lapack, only: mfi_pftrs, mfi_zpftrs

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NP = N*(N+1)/2, NRHS = 2
    complex(REAL64) :: AP(NP), AP_f(NP), A_save(NP), B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: info, info_rf, info_mfi

    interface
        subroutine ztpttf(transr, uplo, n, ap, arf, info)
            import :: REAL64
            character, intent(in) :: transr, uplo
            integer, intent(in) :: n
            complex(REAL64), intent(in) :: ap(*)
            complex(REAL64), intent(out) :: arf(*)
            integer, intent(out) :: info
        end subroutine
    end interface

    call mfi_force_gpu()

    ! Packed SPD matrix (diagonal 4, Hermitian off-diagonals -1-/+0.5i) and its Cholesky factor
    AP = 0.0_wp
    AP(1) = 4.0_wp; AP(2) = -cmplx(1.0_wp, 0.5_wp, wp); AP(3) = 4.0_wp
    AP(4) = 0.0_wp; AP(5) = -cmplx(1.0_wp, -0.5_wp, wp); AP(6) = 4.0_wp
    AP(7) = 0.0_wp; AP(8) = 0.0_wp; AP(9) = -cmplx(1.0_wp, 0.5_wp, wp); AP(10) = 4.0_wp
    B = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                 cmplx(3.0_wp, 0.5_wp, wp), cmplx(4.0_wp, 0.0_wp, wp), &
                 cmplx(-1.0_wp, 0.0_wp, wp), cmplx(0.5_wp, 1.0_wp, wp), &
                 cmplx(2.0_wp, -0.5_wp, wp), cmplx(1.0_wp, 0.0_wp, wp)], [N,NRHS])

    ! Factorize the packed matrix (AP_f holds the packed Cholesky factor)
    AP_f = AP
    B_rf = B
    call zppsv('U', N, NRHS, AP_f, B_rf, N, info)
    call assert(info == 0, "f77 zppsv failed")

    ! Convert the packed factor to RFP (the input ?pftrs expects) and solve
    call ztpttf('N', 'U', N, AP_f, AP, info)
    call assert(info == 0, "f77 ztpttf failed")

    B_rf = B
    call zpftrs('N', 'U', N, NRHS, AP, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 zpftrs failed")
    A_save = AP
    B_mfi = B
    call mfi_zpftrs(AP, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(AP == A_save), "different results for mfi_zpftrs")

    ! Transposed (real) / conjugate-transposed (complex) RFP storage
    block
        complex(REAL64) :: AR(NP)
        integer :: info_T, info_T_rf
        call ztpttf("C", 'U', N, AP_f, AR, info_T_rf)
        call assert(info_T_rf == 0, "f77 ztpttf failed (transposed)")
        B_rf = B
        call zpftrs("C", 'U', N, NRHS, AR, B_rf, N, info_T_rf)
        call assert(info_T_rf == 0, "f77 zpftrs failed (transposed)")
        B_mfi = B
        call mfi_zpftrs(AR, B_mfi, transr="C", info=info_T)
        call assert(info_T == info_T_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                    "transposed results differ for mfi_zpftrs")
    end block

    ! Generic entry, lower triangle (refactor and convert)
    block
        complex(REAL64) :: APL(NP), B_L(N,NRHS), B_L_rf(N,NRHS)
        integer :: info_L
        APL = 0.0_wp
        APL(1) = 4.0_wp; APL(2) = -cmplx(1.0_wp, -0.5_wp, wp); APL(3) = 0.0_wp; APL(4) = 0.0_wp
        APL(5) = 4.0_wp; APL(6) = -cmplx(1.0_wp, -0.5_wp, wp); APL(7) = 0.0_wp
        APL(8) = 4.0_wp; APL(9) = -cmplx(1.0_wp, -0.5_wp, wp); APL(10) = 4.0_wp
        B_L_rf = B
        call zppsv('L', N, NRHS, APL, B_L_rf, N, info)
        call assert(info == 0, "f77 zppsv failed (uplo='L')")
        call ztpttf('N', 'L', N, APL, AP, info)
        call assert(info == 0, "f77 ztpttf failed (uplo='L')")
        B_L_rf = B
        call zpftrs('N', 'L', N, NRHS, AP, B_L_rf, N, info_L)
        call assert(info_L == 0, "f77 zpftrs failed (uplo='L')")
        B_L = B
        call mfi_pftrs(AP, B_L, uplo='L', info=info_mfi)
        call assert(info_mfi == info_L .and. all(abs(B_L - B_L_rf) < sqrt(epsilon(1.0_wp))), &
                    "uplo='L' results differ for mfi_pftrs")
    end block

    ! n=0
    block
        complex(REAL64) :: A0(0), B0(0,NRHS)
        integer :: info0
        call mfi_zpftrs(A0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_zpftrs")
    end block

    ! Invalid transr/uplo and short b are rejected
    block
        complex(REAL64) :: B_bad(1,NRHS)
        integer :: info0
        B_bad = 0.0_wp
        call mfi_zpftrs(AP, B_mfi, transr='X', info=info0)
        call assert(info0 == -1001, "invalid transr not rejected by mfi_zpftrs")
        call mfi_zpftrs(AP, B_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_zpftrs")
        call mfi_zpftrs(AP, B_bad, info=info0)
        call assert(info0 == -1001, "short b not rejected by mfi_zpftrs")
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


