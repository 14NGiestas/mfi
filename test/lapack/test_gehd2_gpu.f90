  program test_gehd2_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sgehd2, dgehd2, cgehd2, zgehd2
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
 call test_sgehd2_gpu 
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
        "testing [31ms[0m mfi_gehd2 ([32mGPU[0m) against [31msgehd2[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dgehd2_gpu 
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
        "testing [32md[0m mfi_gehd2 ([32mGPU[0m) against [32mdgehd2[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cgehd2_gpu 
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
        "testing [34mc[0m mfi_gehd2 ([32mGPU[0m) against [34mcgehd2[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zgehd2_gpu 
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
        "testing [33mz[0m mfi_gehd2 ([32mGPU[0m) against [33mzgehd2[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sgehd2_gpu
    use f77_lapack, only: sgehd2
    use mfi_blas
    use mfi_lapack, only: mfi_gehd2, mfi_sgehd2

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    real(REAL32) :: A(N,N), A_in(N,N), A_rf(N,N)
    real(REAL32) :: TAU_rf(N-1), TAU_mfi(N-1)
    real(REAL32) :: work(N)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! General matrix
    A = reshape([1.0_wp, 3.0_wp, 2.0_wp, &
                 4.0_wp, 2.0_wp, 1.0_wp, &
                 2.0_wp, 5.0_wp, 3.0_wp], [N,N])

    ! Test f77 interface
    A_in = A
    TAU_rf = 0.0_wp
    call sgehd2(N, 1, N, A_in, N, TAU_rf, work, info_rf)
    A_rf = A_in
    call assert(info_rf == 0, "f77 sgehd2 failed")

    ! Test mfi interface (tau present)
    A_in = A
    TAU_mfi = 0.0_wp
    call mfi_sgehd2(A_in, tau=TAU_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(TAU_mfi - TAU_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_sgehd2")

    ! Generic entry, tau omitted
    A_in = A
    call mfi_gehd2(A_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_gehd2 without tau")

    ! Partial range, compared with the reference
    block
        real(REAL32) :: A_p(N,N), A_p_rf(N,N)
        real(REAL32) :: TAU_p_rf(N-1), TAU_p_mfi(N-1)
        integer :: info_p
        A_p_rf = A
        TAU_p_rf = -99.0_wp
        call sgehd2(N, 2, N, A_p_rf, N, TAU_p_rf, work, info_p)
        call assert(info_p == 0, "f77 sgehd2 failed (ilo=2)")
        A_p = A
        TAU_p_mfi = -99.0_wp
        call mfi_sgehd2(A_p, ilo=2, tau=TAU_p_mfi, info=info_p)
        call assert(info_p == 0 .and. &
                    all(abs(A_p - A_p_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(TAU_p_mfi - TAU_p_rf) < sqrt(epsilon(1.0_wp))), &
                    "partial-range results differ for mfi_sgehd2")
    end block

    ! Invalid range and short A
    A_in = A
    call mfi_gehd2(A_in, ilo=3, ihi=1, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(A_in == A), "invalid range not rejected by mfi_gehd2")
    block
        real(REAL32) :: A_bad(N-1,N)
        A_bad = 1.0_wp
        call mfi_sgehd2(A_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short a not rejected by mfi_sgehd2")
    end block

    ! n=0
    block
        real(REAL32) :: A0(0,0), TAU0(0)
        integer :: info0
        call mfi_sgehd2(A0, tau=TAU0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_sgehd2")
    end block

    ! Short tau must be rejected
    block
        real(REAL32) :: TAU_short(0)
        integer :: info0
        A_in = A
        call mfi_sgehd2(A_in, tau=TAU_short, info=info0)
        call assert(info0 == -1001, "short tau not rejected by mfi_sgehd2")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dgehd2_gpu
    use f77_lapack, only: dgehd2
    use mfi_blas
    use mfi_lapack, only: mfi_gehd2, mfi_dgehd2

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    real(REAL64) :: A(N,N), A_in(N,N), A_rf(N,N)
    real(REAL64) :: TAU_rf(N-1), TAU_mfi(N-1)
    real(REAL64) :: work(N)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! General matrix
    A = reshape([1.0_wp, 3.0_wp, 2.0_wp, &
                 4.0_wp, 2.0_wp, 1.0_wp, &
                 2.0_wp, 5.0_wp, 3.0_wp], [N,N])

    ! Test f77 interface
    A_in = A
    TAU_rf = 0.0_wp
    call dgehd2(N, 1, N, A_in, N, TAU_rf, work, info_rf)
    A_rf = A_in
    call assert(info_rf == 0, "f77 dgehd2 failed")

    ! Test mfi interface (tau present)
    A_in = A
    TAU_mfi = 0.0_wp
    call mfi_dgehd2(A_in, tau=TAU_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(TAU_mfi - TAU_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dgehd2")

    ! Generic entry, tau omitted
    A_in = A
    call mfi_gehd2(A_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_gehd2 without tau")

    ! Partial range, compared with the reference
    block
        real(REAL64) :: A_p(N,N), A_p_rf(N,N)
        real(REAL64) :: TAU_p_rf(N-1), TAU_p_mfi(N-1)
        integer :: info_p
        A_p_rf = A
        TAU_p_rf = -99.0_wp
        call dgehd2(N, 2, N, A_p_rf, N, TAU_p_rf, work, info_p)
        call assert(info_p == 0, "f77 dgehd2 failed (ilo=2)")
        A_p = A
        TAU_p_mfi = -99.0_wp
        call mfi_dgehd2(A_p, ilo=2, tau=TAU_p_mfi, info=info_p)
        call assert(info_p == 0 .and. &
                    all(abs(A_p - A_p_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(TAU_p_mfi - TAU_p_rf) < sqrt(epsilon(1.0_wp))), &
                    "partial-range results differ for mfi_dgehd2")
    end block

    ! Invalid range and short A
    A_in = A
    call mfi_gehd2(A_in, ilo=3, ihi=1, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(A_in == A), "invalid range not rejected by mfi_gehd2")
    block
        real(REAL64) :: A_bad(N-1,N)
        A_bad = 1.0_wp
        call mfi_dgehd2(A_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short a not rejected by mfi_dgehd2")
    end block

    ! n=0
    block
        real(REAL64) :: A0(0,0), TAU0(0)
        integer :: info0
        call mfi_dgehd2(A0, tau=TAU0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_dgehd2")
    end block

    ! Short tau must be rejected
    block
        real(REAL64) :: TAU_short(0)
        integer :: info0
        A_in = A
        call mfi_dgehd2(A_in, tau=TAU_short, info=info0)
        call assert(info0 == -1001, "short tau not rejected by mfi_dgehd2")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_cgehd2_gpu
    use f77_lapack, only: cgehd2
    use mfi_blas
    use mfi_lapack, only: mfi_gehd2, mfi_cgehd2

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    complex(REAL32) :: A(N,N), A_in(N,N), A_rf(N,N)
    complex(REAL32) :: TAU_rf(N-1), TAU_mfi(N-1)
    complex(REAL32) :: work(N)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! General matrix
    A = reshape([1.0_wp, 3.0_wp, 2.0_wp, &
                 4.0_wp, 2.0_wp, 1.0_wp, &
                 2.0_wp, 5.0_wp, 3.0_wp], [N,N])

    ! Test f77 interface
    A_in = A
    TAU_rf = 0.0_wp
    call cgehd2(N, 1, N, A_in, N, TAU_rf, work, info_rf)
    A_rf = A_in
    call assert(info_rf == 0, "f77 cgehd2 failed")

    ! Test mfi interface (tau present)
    A_in = A
    TAU_mfi = 0.0_wp
    call mfi_cgehd2(A_in, tau=TAU_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(TAU_mfi - TAU_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_cgehd2")

    ! Generic entry, tau omitted
    A_in = A
    call mfi_gehd2(A_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_gehd2 without tau")

    ! Partial range, compared with the reference
    block
        complex(REAL32) :: A_p(N,N), A_p_rf(N,N)
        complex(REAL32) :: TAU_p_rf(N-1), TAU_p_mfi(N-1)
        integer :: info_p
        A_p_rf = A
        TAU_p_rf = -99.0_wp
        call cgehd2(N, 2, N, A_p_rf, N, TAU_p_rf, work, info_p)
        call assert(info_p == 0, "f77 cgehd2 failed (ilo=2)")
        A_p = A
        TAU_p_mfi = -99.0_wp
        call mfi_cgehd2(A_p, ilo=2, tau=TAU_p_mfi, info=info_p)
        call assert(info_p == 0 .and. &
                    all(abs(A_p - A_p_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(TAU_p_mfi - TAU_p_rf) < sqrt(epsilon(1.0_wp))), &
                    "partial-range results differ for mfi_cgehd2")
    end block

    ! Invalid range and short A
    A_in = A
    call mfi_gehd2(A_in, ilo=3, ihi=1, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(A_in == A), "invalid range not rejected by mfi_gehd2")
    block
        complex(REAL32) :: A_bad(N-1,N)
        A_bad = 1.0_wp
        call mfi_cgehd2(A_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short a not rejected by mfi_cgehd2")
    end block

    ! n=0
    block
        complex(REAL32) :: A0(0,0), TAU0(0)
        integer :: info0
        call mfi_cgehd2(A0, tau=TAU0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_cgehd2")
    end block

    ! Short tau must be rejected
    block
        complex(REAL32) :: TAU_short(0)
        integer :: info0
        A_in = A
        call mfi_cgehd2(A_in, tau=TAU_short, info=info0)
        call assert(info0 == -1001, "short tau not rejected by mfi_cgehd2")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zgehd2_gpu
    use f77_lapack, only: zgehd2
    use mfi_blas
    use mfi_lapack, only: mfi_gehd2, mfi_zgehd2

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    complex(REAL64) :: A(N,N), A_in(N,N), A_rf(N,N)
    complex(REAL64) :: TAU_rf(N-1), TAU_mfi(N-1)
    complex(REAL64) :: work(N)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! General matrix
    A = reshape([1.0_wp, 3.0_wp, 2.0_wp, &
                 4.0_wp, 2.0_wp, 1.0_wp, &
                 2.0_wp, 5.0_wp, 3.0_wp], [N,N])

    ! Test f77 interface
    A_in = A
    TAU_rf = 0.0_wp
    call zgehd2(N, 1, N, A_in, N, TAU_rf, work, info_rf)
    A_rf = A_in
    call assert(info_rf == 0, "f77 zgehd2 failed")

    ! Test mfi interface (tau present)
    A_in = A
    TAU_mfi = 0.0_wp
    call mfi_zgehd2(A_in, tau=TAU_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(TAU_mfi - TAU_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_zgehd2")

    ! Generic entry, tau omitted
    A_in = A
    call mfi_gehd2(A_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_gehd2 without tau")

    ! Partial range, compared with the reference
    block
        complex(REAL64) :: A_p(N,N), A_p_rf(N,N)
        complex(REAL64) :: TAU_p_rf(N-1), TAU_p_mfi(N-1)
        integer :: info_p
        A_p_rf = A
        TAU_p_rf = -99.0_wp
        call zgehd2(N, 2, N, A_p_rf, N, TAU_p_rf, work, info_p)
        call assert(info_p == 0, "f77 zgehd2 failed (ilo=2)")
        A_p = A
        TAU_p_mfi = -99.0_wp
        call mfi_zgehd2(A_p, ilo=2, tau=TAU_p_mfi, info=info_p)
        call assert(info_p == 0 .and. &
                    all(abs(A_p - A_p_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(TAU_p_mfi - TAU_p_rf) < sqrt(epsilon(1.0_wp))), &
                    "partial-range results differ for mfi_zgehd2")
    end block

    ! Invalid range and short A
    A_in = A
    call mfi_gehd2(A_in, ilo=3, ihi=1, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(A_in == A), "invalid range not rejected by mfi_gehd2")
    block
        complex(REAL64) :: A_bad(N-1,N)
        A_bad = 1.0_wp
        call mfi_zgehd2(A_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short a not rejected by mfi_zgehd2")
    end block

    ! n=0
    block
        complex(REAL64) :: A0(0,0), TAU0(0)
        integer :: info0
        call mfi_zgehd2(A0, tau=TAU0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_zgehd2")
    end block

    ! Short tau must be rejected
    block
        complex(REAL64) :: TAU_short(0)
        integer :: info0
        A_in = A
        call mfi_zgehd2(A_in, tau=TAU_short, info=info0)
        call assert(info0 == -1001, "short tau not rejected by mfi_zgehd2")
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


