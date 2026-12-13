  program test_larfg_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: slarfg, dlarfg, clarfg, zlarfg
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
 call test_slarfg_gpu 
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
        "testing [31ms[0m mfi_larfg ([32mGPU[0m) against [31mslarfg[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dlarfg_gpu 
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
        "testing [32md[0m mfi_larfg ([32mGPU[0m) against [32mdlarfg[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_clarfg_gpu 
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
        "testing [34mc[0m mfi_larfg ([32mGPU[0m) against [34mclarfg[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zlarfg_gpu 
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
        "testing [33mz[0m mfi_larfg ([32mGPU[0m) against [33mzlarfg[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_slarfg_gpu
    use f77_lapack, only: slarfg
    use mfi_blas
    use mfi_lapack, only: mfi_larfg, mfi_slarfg

    integer, parameter :: wp = REAL32
    integer, parameter :: NX = 2
    real(REAL32) :: ALPHA, ALPHA_rf, ALPHA_mfi
    real(REAL32) :: X(NX), X_rf(NX), X_mfi(NX)
    real(REAL32) :: TAU_rf, TAU_mfi

    call mfi_force_gpu()

    ALPHA = 3.0_wp
    X = [1.0_wp, 2.0_wp]

    ALPHA_rf = ALPHA
    X_rf = X
    call slarfg(NX+1, ALPHA_rf, X_rf, 1, TAU_rf)
    ALPHA_mfi = ALPHA
    X_mfi = X
    call mfi_slarfg(ALPHA_mfi, X_mfi, TAU_mfi)
    call assert(abs(ALPHA_mfi - ALPHA_rf) < sqrt(epsilon(1.0_wp)) .and. &
                all(abs(X_mfi - X_rf) < sqrt(epsilon(1.0_wp))) .and. &
                abs(TAU_mfi - TAU_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_slarfg")

    ! Generic entry point
    ALPHA_mfi = ALPHA
    X_mfi = X
    call mfi_larfg(ALPHA_mfi, X_mfi, TAU_mfi)
    call assert(abs(ALPHA_mfi - ALPHA_rf) < sqrt(epsilon(1.0_wp)) .and. &
                all(abs(X_mfi - X_rf) < sqrt(epsilon(1.0_wp))) .and. &
                abs(TAU_mfi - TAU_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_larfg")

    ! Degenerate cases: n=1 (empty x) and all-zero input give tau = 0
    block
        real(REAL32) :: E0(0), TAU0
        ALPHA_mfi = 3.0_wp
        call mfi_slarfg(ALPHA_mfi, E0, TAU0)
        call assert(TAU0 == 0.0_wp .and. abs(ALPHA_mfi - 3.0_wp) < sqrt(epsilon(1.0_wp)), &
            "n=1 should give tau=0 for mfi_slarfg")
        ALPHA_mfi = 0.0_wp
        X_mfi = 0.0_wp
        call mfi_slarfg(ALPHA_mfi, X_mfi, TAU0)
        call assert(TAU0 == 0.0_wp .and. ALPHA_mfi == 0.0_wp .and. all(X_mfi == 0.0_wp), &
            "all-zero input should give tau=0 for mfi_slarfg")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dlarfg_gpu
    use f77_lapack, only: dlarfg
    use mfi_blas
    use mfi_lapack, only: mfi_larfg, mfi_dlarfg

    integer, parameter :: wp = REAL64
    integer, parameter :: NX = 2
    real(REAL64) :: ALPHA, ALPHA_rf, ALPHA_mfi
    real(REAL64) :: X(NX), X_rf(NX), X_mfi(NX)
    real(REAL64) :: TAU_rf, TAU_mfi

    call mfi_force_gpu()

    ALPHA = 3.0_wp
    X = [1.0_wp, 2.0_wp]

    ALPHA_rf = ALPHA
    X_rf = X
    call dlarfg(NX+1, ALPHA_rf, X_rf, 1, TAU_rf)
    ALPHA_mfi = ALPHA
    X_mfi = X
    call mfi_dlarfg(ALPHA_mfi, X_mfi, TAU_mfi)
    call assert(abs(ALPHA_mfi - ALPHA_rf) < sqrt(epsilon(1.0_wp)) .and. &
                all(abs(X_mfi - X_rf) < sqrt(epsilon(1.0_wp))) .and. &
                abs(TAU_mfi - TAU_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_dlarfg")

    ! Generic entry point
    ALPHA_mfi = ALPHA
    X_mfi = X
    call mfi_larfg(ALPHA_mfi, X_mfi, TAU_mfi)
    call assert(abs(ALPHA_mfi - ALPHA_rf) < sqrt(epsilon(1.0_wp)) .and. &
                all(abs(X_mfi - X_rf) < sqrt(epsilon(1.0_wp))) .and. &
                abs(TAU_mfi - TAU_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_larfg")

    ! Degenerate cases: n=1 (empty x) and all-zero input give tau = 0
    block
        real(REAL64) :: E0(0), TAU0
        ALPHA_mfi = 3.0_wp
        call mfi_dlarfg(ALPHA_mfi, E0, TAU0)
        call assert(TAU0 == 0.0_wp .and. abs(ALPHA_mfi - 3.0_wp) < sqrt(epsilon(1.0_wp)), &
            "n=1 should give tau=0 for mfi_dlarfg")
        ALPHA_mfi = 0.0_wp
        X_mfi = 0.0_wp
        call mfi_dlarfg(ALPHA_mfi, X_mfi, TAU0)
        call assert(TAU0 == 0.0_wp .and. ALPHA_mfi == 0.0_wp .and. all(X_mfi == 0.0_wp), &
            "all-zero input should give tau=0 for mfi_dlarfg")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_clarfg_gpu
    use f77_lapack, only: clarfg
    use mfi_blas
    use mfi_lapack, only: mfi_larfg, mfi_clarfg

    integer, parameter :: wp = REAL32
    integer, parameter :: NX = 2
    complex(REAL32) :: ALPHA, ALPHA_rf, ALPHA_mfi
    complex(REAL32) :: X(NX), X_rf(NX), X_mfi(NX)
    complex(REAL32) :: TAU_rf, TAU_mfi

    call mfi_force_gpu()

    ALPHA = cmplx(3.0_wp, 1.0_wp, wp)
    X = [cmplx(1.0_wp, -0.5_wp, wp), cmplx(2.0_wp, 0.0_wp, wp)]

    ALPHA_rf = ALPHA
    X_rf = X
    call clarfg(NX+1, ALPHA_rf, X_rf, 1, TAU_rf)
    ALPHA_mfi = ALPHA
    X_mfi = X
    call mfi_clarfg(ALPHA_mfi, X_mfi, TAU_mfi)
    call assert(abs(ALPHA_mfi - ALPHA_rf) < sqrt(epsilon(1.0_wp)) .and. &
                all(abs(X_mfi - X_rf) < sqrt(epsilon(1.0_wp))) .and. &
                abs(TAU_mfi - TAU_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_clarfg")

    ! Generic entry point
    ALPHA_mfi = ALPHA
    X_mfi = X
    call mfi_larfg(ALPHA_mfi, X_mfi, TAU_mfi)
    call assert(abs(ALPHA_mfi - ALPHA_rf) < sqrt(epsilon(1.0_wp)) .and. &
                all(abs(X_mfi - X_rf) < sqrt(epsilon(1.0_wp))) .and. &
                abs(TAU_mfi - TAU_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_larfg")

    ! Degenerate cases: n=1 (empty x) and all-zero input give tau = 0
    block
        complex(REAL32) :: E0(0), TAU0
        ALPHA_mfi = 3.0_wp
        call mfi_clarfg(ALPHA_mfi, E0, TAU0)
        call assert(TAU0 == 0.0_wp .and. abs(ALPHA_mfi - 3.0_wp) < sqrt(epsilon(1.0_wp)), &
            "n=1 should give tau=0 for mfi_clarfg")
        ALPHA_mfi = 0.0_wp
        X_mfi = 0.0_wp
        call mfi_clarfg(ALPHA_mfi, X_mfi, TAU0)
        call assert(TAU0 == 0.0_wp .and. ALPHA_mfi == 0.0_wp .and. all(X_mfi == 0.0_wp), &
            "all-zero input should give tau=0 for mfi_clarfg")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zlarfg_gpu
    use f77_lapack, only: zlarfg
    use mfi_blas
    use mfi_lapack, only: mfi_larfg, mfi_zlarfg

    integer, parameter :: wp = REAL64
    integer, parameter :: NX = 2
    complex(REAL64) :: ALPHA, ALPHA_rf, ALPHA_mfi
    complex(REAL64) :: X(NX), X_rf(NX), X_mfi(NX)
    complex(REAL64) :: TAU_rf, TAU_mfi

    call mfi_force_gpu()

    ALPHA = cmplx(3.0_wp, 1.0_wp, wp)
    X = [cmplx(1.0_wp, -0.5_wp, wp), cmplx(2.0_wp, 0.0_wp, wp)]

    ALPHA_rf = ALPHA
    X_rf = X
    call zlarfg(NX+1, ALPHA_rf, X_rf, 1, TAU_rf)
    ALPHA_mfi = ALPHA
    X_mfi = X
    call mfi_zlarfg(ALPHA_mfi, X_mfi, TAU_mfi)
    call assert(abs(ALPHA_mfi - ALPHA_rf) < sqrt(epsilon(1.0_wp)) .and. &
                all(abs(X_mfi - X_rf) < sqrt(epsilon(1.0_wp))) .and. &
                abs(TAU_mfi - TAU_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_zlarfg")

    ! Generic entry point
    ALPHA_mfi = ALPHA
    X_mfi = X
    call mfi_larfg(ALPHA_mfi, X_mfi, TAU_mfi)
    call assert(abs(ALPHA_mfi - ALPHA_rf) < sqrt(epsilon(1.0_wp)) .and. &
                all(abs(X_mfi - X_rf) < sqrt(epsilon(1.0_wp))) .and. &
                abs(TAU_mfi - TAU_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_larfg")

    ! Degenerate cases: n=1 (empty x) and all-zero input give tau = 0
    block
        complex(REAL64) :: E0(0), TAU0
        ALPHA_mfi = 3.0_wp
        call mfi_zlarfg(ALPHA_mfi, E0, TAU0)
        call assert(TAU0 == 0.0_wp .and. abs(ALPHA_mfi - 3.0_wp) < sqrt(epsilon(1.0_wp)), &
            "n=1 should give tau=0 for mfi_zlarfg")
        ALPHA_mfi = 0.0_wp
        X_mfi = 0.0_wp
        call mfi_zlarfg(ALPHA_mfi, X_mfi, TAU0)
        call assert(TAU0 == 0.0_wp .and. ALPHA_mfi == 0.0_wp .and. all(X_mfi == 0.0_wp), &
            "all-zero input should give tau=0 for mfi_zlarfg")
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


