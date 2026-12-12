  program test_geequb_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sgeequb, dgeequb, cgeequb, zgeequb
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
 call test_sgeequb_gpu 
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
        "testing [31ms[0m mfi_geequb ([32mGPU[0m) against [31msgeequb[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dgeequb_gpu 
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
        "testing [32md[0m mfi_geequb ([32mGPU[0m) against [32mdgeequb[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cgeequb_gpu 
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
        "testing [34mc[0m mfi_geequb ([32mGPU[0m) against [34mcgeequb[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zgeequb_gpu 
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
        "testing [33mz[0m mfi_geequb ([32mGPU[0m) against [33mzgeequb[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sgeequb_gpu
    use f77_lapack, only: sgeequb
    use mfi_blas
    use mfi_lapack, only: mfi_geequb, mfi_sgeequb

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 3, N = 3
    real(REAL32) :: A(M,N)
    real(REAL32) :: R(M), R_rf(M), R_mfi(M), C(N), C_rf(N), C_mfi(N)
    real(REAL32) :: rowcnd_rf, colcnd_rf, amax_rf, rowcnd_mfi, colcnd_mfi, amax_mfi
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    A = reshape([1.0_wp, 4.0_wp, 7.0_wp, &
                 2.0_wp, 5.0_wp, 8.0_wp, &
                 3.0_wp, 6.0_wp, 10.0_wp], [M,N])

    ! Test f77 interface
    call sgeequb(M, N, A, M, R_rf, C_rf, rowcnd_rf, colcnd_rf, amax_rf, info_rf)
    call assert(info_rf == 0, "f77 sgeequb failed")

    ! Test mfi interface
    call mfi_sgeequb(A, R_mfi, C_mfi, rowcnd_mfi, colcnd_mfi, amax_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(R_mfi - R_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(C_mfi - C_rf) < sqrt(epsilon(1.0_wp))) .and. &
                abs(rowcnd_mfi - rowcnd_rf) < sqrt(epsilon(1.0_wp)) .and. &
                abs(colcnd_mfi - colcnd_rf) < sqrt(epsilon(1.0_wp)) .and. &
                abs(amax_mfi - amax_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_sgeequb")

    ! Generic entry, optional outputs omitted
    R_mfi = -1.0_wp
    C_mfi = -1.0_wp
    call mfi_geequb(A, R_mfi, C_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(R_mfi - R_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_geequb without optional outputs")

    ! A zero row reports info > 0 (same as the reference)
    block
        real(REAL32) :: A_s(M,N)
        integer :: info_s, info_s_rf
        real(REAL32) :: R_s(M), C_s(N), rc, cc, am
        A_s = A
        A_s(2,:) = 0.0_wp
        call sgeequb(M, N, A_s, M, R_s, C_s, rc, cc, am, info_s_rf)
        call mfi_sgeequb(A_s, R_s, C_s, info=info_s)
        call assert(info_s == info_s_rf .and. info_s > 0, &
            "zero row not reported by mfi_sgeequb")
    end block

    ! Zero column reports info = m+j (same as the reference)
    block
        real(REAL32) :: A_c(M,N)
        real(REAL32) :: R_c(M), C_c(N), rc, cc, am
        integer :: info_c, info_c_rf
        A_c = A
        A_c(:,2) = 0.0_wp
        call sgeequb(M, N, A_c, M, R_c, C_c, rc, cc, am, info_c_rf)
        call mfi_sgeequb(A_c, R_c, C_c, info=info_c)
        call assert(info_c == info_c_rf .and. info_c > M, &
            "zero column not reported by mfi_sgeequb")
    end block

    ! Non-square matrix
    block
        real(REAL32) :: A4(4,3)
        real(REAL32) :: R4(4), R4_rf(4), C4(3), C4_rf(3), rc4, cc4, am4, rc4_rf, cc4_rf, am4_rf
        integer :: info4, info4_rf
        A4 = reshape([1.0_wp, 4.0_wp, 7.0_wp, 2.0_wp, &
                      2.0_wp, 5.0_wp, 8.0_wp, 3.0_wp, &
                      3.0_wp, 6.0_wp, 10.0_wp, 1.0_wp], [4,3])
        call sgeequb(4, 3, A4, 4, R4_rf, C4_rf, rc4_rf, cc4_rf, am4_rf, info4_rf)
        call mfi_sgeequb(A4, R4, C4, rc4, cc4, am4, info=info4)
        call assert(info4 == info4_rf .and. all(abs(R4 - R4_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(C4 - C4_rf) < sqrt(epsilon(1.0_wp))), &
                    "non-square results differ for mfi_sgeequb")
    end block

    ! Empty matrix
    block
        real(REAL32) :: A0(0,0)
        real(REAL32) :: R0(0), C0(0), rc0, cc0, am0
        integer :: info0
        call mfi_sgeequb(A0, R0, C0, rc0, cc0, am0, info=info0)
        call assert(info0 == 0 .and. rc0 == 1.0_wp .and. cc0 == 1.0_wp .and. am0 == 0.0_wp, &
            "m=n=0 should succeed for mfi_sgeequb")
    end block

    ! Short r/c must be rejected
    block
        real(REAL32) :: R_bad(1), C_bad(1)
        integer :: info0
        call mfi_sgeequb(A, R_bad, C_mfi, info=info0)
        call assert(info0 == -1001, "short r not rejected by mfi_sgeequb")
        call mfi_sgeequb(A, R_mfi, C_bad, info=info0)
        call assert(info0 == -1001, "short c not rejected by mfi_sgeequb")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dgeequb_gpu
    use f77_lapack, only: dgeequb
    use mfi_blas
    use mfi_lapack, only: mfi_geequb, mfi_dgeequb

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 3, N = 3
    real(REAL64) :: A(M,N)
    real(REAL64) :: R(M), R_rf(M), R_mfi(M), C(N), C_rf(N), C_mfi(N)
    real(REAL64) :: rowcnd_rf, colcnd_rf, amax_rf, rowcnd_mfi, colcnd_mfi, amax_mfi
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    A = reshape([1.0_wp, 4.0_wp, 7.0_wp, &
                 2.0_wp, 5.0_wp, 8.0_wp, &
                 3.0_wp, 6.0_wp, 10.0_wp], [M,N])

    ! Test f77 interface
    call dgeequb(M, N, A, M, R_rf, C_rf, rowcnd_rf, colcnd_rf, amax_rf, info_rf)
    call assert(info_rf == 0, "f77 dgeequb failed")

    ! Test mfi interface
    call mfi_dgeequb(A, R_mfi, C_mfi, rowcnd_mfi, colcnd_mfi, amax_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(R_mfi - R_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(C_mfi - C_rf) < sqrt(epsilon(1.0_wp))) .and. &
                abs(rowcnd_mfi - rowcnd_rf) < sqrt(epsilon(1.0_wp)) .and. &
                abs(colcnd_mfi - colcnd_rf) < sqrt(epsilon(1.0_wp)) .and. &
                abs(amax_mfi - amax_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_dgeequb")

    ! Generic entry, optional outputs omitted
    R_mfi = -1.0_wp
    C_mfi = -1.0_wp
    call mfi_geequb(A, R_mfi, C_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(R_mfi - R_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_geequb without optional outputs")

    ! A zero row reports info > 0 (same as the reference)
    block
        real(REAL64) :: A_s(M,N)
        integer :: info_s, info_s_rf
        real(REAL64) :: R_s(M), C_s(N), rc, cc, am
        A_s = A
        A_s(2,:) = 0.0_wp
        call dgeequb(M, N, A_s, M, R_s, C_s, rc, cc, am, info_s_rf)
        call mfi_dgeequb(A_s, R_s, C_s, info=info_s)
        call assert(info_s == info_s_rf .and. info_s > 0, &
            "zero row not reported by mfi_dgeequb")
    end block

    ! Zero column reports info = m+j (same as the reference)
    block
        real(REAL64) :: A_c(M,N)
        real(REAL64) :: R_c(M), C_c(N), rc, cc, am
        integer :: info_c, info_c_rf
        A_c = A
        A_c(:,2) = 0.0_wp
        call dgeequb(M, N, A_c, M, R_c, C_c, rc, cc, am, info_c_rf)
        call mfi_dgeequb(A_c, R_c, C_c, info=info_c)
        call assert(info_c == info_c_rf .and. info_c > M, &
            "zero column not reported by mfi_dgeequb")
    end block

    ! Non-square matrix
    block
        real(REAL64) :: A4(4,3)
        real(REAL64) :: R4(4), R4_rf(4), C4(3), C4_rf(3), rc4, cc4, am4, rc4_rf, cc4_rf, am4_rf
        integer :: info4, info4_rf
        A4 = reshape([1.0_wp, 4.0_wp, 7.0_wp, 2.0_wp, &
                      2.0_wp, 5.0_wp, 8.0_wp, 3.0_wp, &
                      3.0_wp, 6.0_wp, 10.0_wp, 1.0_wp], [4,3])
        call dgeequb(4, 3, A4, 4, R4_rf, C4_rf, rc4_rf, cc4_rf, am4_rf, info4_rf)
        call mfi_dgeequb(A4, R4, C4, rc4, cc4, am4, info=info4)
        call assert(info4 == info4_rf .and. all(abs(R4 - R4_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(C4 - C4_rf) < sqrt(epsilon(1.0_wp))), &
                    "non-square results differ for mfi_dgeequb")
    end block

    ! Empty matrix
    block
        real(REAL64) :: A0(0,0)
        real(REAL64) :: R0(0), C0(0), rc0, cc0, am0
        integer :: info0
        call mfi_dgeequb(A0, R0, C0, rc0, cc0, am0, info=info0)
        call assert(info0 == 0 .and. rc0 == 1.0_wp .and. cc0 == 1.0_wp .and. am0 == 0.0_wp, &
            "m=n=0 should succeed for mfi_dgeequb")
    end block

    ! Short r/c must be rejected
    block
        real(REAL64) :: R_bad(1), C_bad(1)
        integer :: info0
        call mfi_dgeequb(A, R_bad, C_mfi, info=info0)
        call assert(info0 == -1001, "short r not rejected by mfi_dgeequb")
        call mfi_dgeequb(A, R_mfi, C_bad, info=info0)
        call assert(info0 == -1001, "short c not rejected by mfi_dgeequb")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_cgeequb_gpu
    use f77_lapack, only: cgeequb
    use mfi_blas
    use mfi_lapack, only: mfi_geequb, mfi_cgeequb

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 3, N = 3
    complex(REAL32) :: A(M,N)
    real(REAL32) :: R(M), R_rf(M), R_mfi(M), C(N), C_rf(N), C_mfi(N)
    real(REAL32) :: rowcnd_rf, colcnd_rf, amax_rf, rowcnd_mfi, colcnd_mfi, amax_mfi
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    A = reshape([1.0_wp, 4.0_wp, 7.0_wp, &
                 2.0_wp, 5.0_wp, 8.0_wp, &
                 3.0_wp, 6.0_wp, 10.0_wp], [M,N])

    ! Test f77 interface
    call cgeequb(M, N, A, M, R_rf, C_rf, rowcnd_rf, colcnd_rf, amax_rf, info_rf)
    call assert(info_rf == 0, "f77 cgeequb failed")

    ! Test mfi interface
    call mfi_cgeequb(A, R_mfi, C_mfi, rowcnd_mfi, colcnd_mfi, amax_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(R_mfi - R_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(C_mfi - C_rf) < sqrt(epsilon(1.0_wp))) .and. &
                abs(rowcnd_mfi - rowcnd_rf) < sqrt(epsilon(1.0_wp)) .and. &
                abs(colcnd_mfi - colcnd_rf) < sqrt(epsilon(1.0_wp)) .and. &
                abs(amax_mfi - amax_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_cgeequb")

    ! Generic entry, optional outputs omitted
    R_mfi = -1.0_wp
    C_mfi = -1.0_wp
    call mfi_geequb(A, R_mfi, C_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(R_mfi - R_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_geequb without optional outputs")

    ! A zero row reports info > 0 (same as the reference)
    block
        complex(REAL32) :: A_s(M,N)
        integer :: info_s, info_s_rf
        real(REAL32) :: R_s(M), C_s(N), rc, cc, am
        A_s = A
        A_s(2,:) = 0.0_wp
        call cgeequb(M, N, A_s, M, R_s, C_s, rc, cc, am, info_s_rf)
        call mfi_cgeequb(A_s, R_s, C_s, info=info_s)
        call assert(info_s == info_s_rf .and. info_s > 0, &
            "zero row not reported by mfi_cgeequb")
    end block

    ! Zero column reports info = m+j (same as the reference)
    block
        complex(REAL32) :: A_c(M,N)
        real(REAL32) :: R_c(M), C_c(N), rc, cc, am
        integer :: info_c, info_c_rf
        A_c = A
        A_c(:,2) = 0.0_wp
        call cgeequb(M, N, A_c, M, R_c, C_c, rc, cc, am, info_c_rf)
        call mfi_cgeequb(A_c, R_c, C_c, info=info_c)
        call assert(info_c == info_c_rf .and. info_c > M, &
            "zero column not reported by mfi_cgeequb")
    end block

    ! Non-square matrix
    block
        complex(REAL32) :: A4(4,3)
        real(REAL32) :: R4(4), R4_rf(4), C4(3), C4_rf(3), rc4, cc4, am4, rc4_rf, cc4_rf, am4_rf
        integer :: info4, info4_rf
        A4 = reshape([1.0_wp, 4.0_wp, 7.0_wp, 2.0_wp, &
                      2.0_wp, 5.0_wp, 8.0_wp, 3.0_wp, &
                      3.0_wp, 6.0_wp, 10.0_wp, 1.0_wp], [4,3])
        call cgeequb(4, 3, A4, 4, R4_rf, C4_rf, rc4_rf, cc4_rf, am4_rf, info4_rf)
        call mfi_cgeequb(A4, R4, C4, rc4, cc4, am4, info=info4)
        call assert(info4 == info4_rf .and. all(abs(R4 - R4_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(C4 - C4_rf) < sqrt(epsilon(1.0_wp))), &
                    "non-square results differ for mfi_cgeequb")
    end block

    ! Empty matrix
    block
        complex(REAL32) :: A0(0,0)
        real(REAL32) :: R0(0), C0(0), rc0, cc0, am0
        integer :: info0
        call mfi_cgeequb(A0, R0, C0, rc0, cc0, am0, info=info0)
        call assert(info0 == 0 .and. rc0 == 1.0_wp .and. cc0 == 1.0_wp .and. am0 == 0.0_wp, &
            "m=n=0 should succeed for mfi_cgeequb")
    end block

    ! Short r/c must be rejected
    block
        real(REAL32) :: R_bad(1), C_bad(1)
        integer :: info0
        call mfi_cgeequb(A, R_bad, C_mfi, info=info0)
        call assert(info0 == -1001, "short r not rejected by mfi_cgeequb")
        call mfi_cgeequb(A, R_mfi, C_bad, info=info0)
        call assert(info0 == -1001, "short c not rejected by mfi_cgeequb")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zgeequb_gpu
    use f77_lapack, only: zgeequb
    use mfi_blas
    use mfi_lapack, only: mfi_geequb, mfi_zgeequb

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 3, N = 3
    complex(REAL64) :: A(M,N)
    real(REAL64) :: R(M), R_rf(M), R_mfi(M), C(N), C_rf(N), C_mfi(N)
    real(REAL64) :: rowcnd_rf, colcnd_rf, amax_rf, rowcnd_mfi, colcnd_mfi, amax_mfi
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    A = reshape([1.0_wp, 4.0_wp, 7.0_wp, &
                 2.0_wp, 5.0_wp, 8.0_wp, &
                 3.0_wp, 6.0_wp, 10.0_wp], [M,N])

    ! Test f77 interface
    call zgeequb(M, N, A, M, R_rf, C_rf, rowcnd_rf, colcnd_rf, amax_rf, info_rf)
    call assert(info_rf == 0, "f77 zgeequb failed")

    ! Test mfi interface
    call mfi_zgeequb(A, R_mfi, C_mfi, rowcnd_mfi, colcnd_mfi, amax_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(R_mfi - R_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(C_mfi - C_rf) < sqrt(epsilon(1.0_wp))) .and. &
                abs(rowcnd_mfi - rowcnd_rf) < sqrt(epsilon(1.0_wp)) .and. &
                abs(colcnd_mfi - colcnd_rf) < sqrt(epsilon(1.0_wp)) .and. &
                abs(amax_mfi - amax_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_zgeequb")

    ! Generic entry, optional outputs omitted
    R_mfi = -1.0_wp
    C_mfi = -1.0_wp
    call mfi_geequb(A, R_mfi, C_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(R_mfi - R_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_geequb without optional outputs")

    ! A zero row reports info > 0 (same as the reference)
    block
        complex(REAL64) :: A_s(M,N)
        integer :: info_s, info_s_rf
        real(REAL64) :: R_s(M), C_s(N), rc, cc, am
        A_s = A
        A_s(2,:) = 0.0_wp
        call zgeequb(M, N, A_s, M, R_s, C_s, rc, cc, am, info_s_rf)
        call mfi_zgeequb(A_s, R_s, C_s, info=info_s)
        call assert(info_s == info_s_rf .and. info_s > 0, &
            "zero row not reported by mfi_zgeequb")
    end block

    ! Zero column reports info = m+j (same as the reference)
    block
        complex(REAL64) :: A_c(M,N)
        real(REAL64) :: R_c(M), C_c(N), rc, cc, am
        integer :: info_c, info_c_rf
        A_c = A
        A_c(:,2) = 0.0_wp
        call zgeequb(M, N, A_c, M, R_c, C_c, rc, cc, am, info_c_rf)
        call mfi_zgeequb(A_c, R_c, C_c, info=info_c)
        call assert(info_c == info_c_rf .and. info_c > M, &
            "zero column not reported by mfi_zgeequb")
    end block

    ! Non-square matrix
    block
        complex(REAL64) :: A4(4,3)
        real(REAL64) :: R4(4), R4_rf(4), C4(3), C4_rf(3), rc4, cc4, am4, rc4_rf, cc4_rf, am4_rf
        integer :: info4, info4_rf
        A4 = reshape([1.0_wp, 4.0_wp, 7.0_wp, 2.0_wp, &
                      2.0_wp, 5.0_wp, 8.0_wp, 3.0_wp, &
                      3.0_wp, 6.0_wp, 10.0_wp, 1.0_wp], [4,3])
        call zgeequb(4, 3, A4, 4, R4_rf, C4_rf, rc4_rf, cc4_rf, am4_rf, info4_rf)
        call mfi_zgeequb(A4, R4, C4, rc4, cc4, am4, info=info4)
        call assert(info4 == info4_rf .and. all(abs(R4 - R4_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(C4 - C4_rf) < sqrt(epsilon(1.0_wp))), &
                    "non-square results differ for mfi_zgeequb")
    end block

    ! Empty matrix
    block
        complex(REAL64) :: A0(0,0)
        real(REAL64) :: R0(0), C0(0), rc0, cc0, am0
        integer :: info0
        call mfi_zgeequb(A0, R0, C0, rc0, cc0, am0, info=info0)
        call assert(info0 == 0 .and. rc0 == 1.0_wp .and. cc0 == 1.0_wp .and. am0 == 0.0_wp, &
            "m=n=0 should succeed for mfi_zgeequb")
    end block

    ! Short r/c must be rejected
    block
        real(REAL64) :: R_bad(1), C_bad(1)
        integer :: info0
        call mfi_zgeequb(A, R_bad, C_mfi, info=info0)
        call assert(info0 == -1001, "short r not rejected by mfi_zgeequb")
        call mfi_zgeequb(A, R_mfi, C_bad, info=info0)
        call assert(info0 == -1001, "short c not rejected by mfi_zgeequb")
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


