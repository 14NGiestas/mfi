  program test_gbequb_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sgbequb, dgbequb, cgbequb, zgbequb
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
 call test_sgbequb_gpu 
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
        "testing [31ms[0m mfi_gbequb ([32mGPU[0m) against [31msgbequb[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dgbequb_gpu 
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
        "testing [32md[0m mfi_gbequb ([32mGPU[0m) against [32mdgbequb[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cgbequb_gpu 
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
        "testing [34mc[0m mfi_gbequb ([32mGPU[0m) against [34mcgbequb[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zgbequb_gpu 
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
        "testing [33mz[0m mfi_gbequb ([32mGPU[0m) against [33mzgbequb[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sgbequb_gpu
    use f77_lapack, only: sgbequb
    use mfi_blas
    use mfi_lapack, only: mfi_gbequb, mfi_sgbequb

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 5, N = 5, KL = 1, KU = 1, LDAB = KL+KU+1
    real(REAL32) :: AB(LDAB,N)
    real(REAL32) :: R_rf(M), R_mfi(M), C_rf(N), C_mfi(N)
    real(REAL32) :: rc_rf, cc_rf, am_rf, rc_mfi, cc_mfi, am_mfi
    integer :: info_rf, info_mfi, j

    call mfi_force_gpu()

    ! Band storage of a tridiagonal matrix with a magnitude spread
    AB = 0.0_wp
    do j = 1, N
        AB(KU+1, j) = real(j + 1, wp)
        if (j < N) AB(KU, j+1) = real(j, wp)
        if (j < N) AB(KU+2, j) = 0.5_wp
    end do

    ! Test f77 interface
    call sgbequb(M, N, KL, KU, AB, LDAB, R_rf, C_rf, rc_rf, cc_rf, am_rf, info_rf)
    call assert(info_rf == 0, "f77 sgbequb failed")

    ! Test mfi interface
    call mfi_sgbequb(AB, R_mfi, C_mfi, rowcnd=rc_mfi, colcnd=cc_mfi, amax=am_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(R_mfi - R_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(C_mfi - C_rf) < sqrt(epsilon(1.0_wp))) .and. &
                abs(rc_mfi - rc_rf) < sqrt(epsilon(1.0_wp)) .and. &
                abs(cc_mfi - cc_rf) < sqrt(epsilon(1.0_wp)) .and. &
                abs(am_mfi - am_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_sgbequb")

    ! Generic entry, diagnostics omitted
    R_mfi = -1.0_wp
    C_mfi = -1.0_wp
    call mfi_gbequb(AB, R_mfi, C_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(R_mfi - R_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(C_mfi - C_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_gbequb without diagnostics")

    ! A zero column and a zero row report info > 0 like the reference
    block
        real(REAL32) :: AB0(LDAB,N)
        integer :: info_s, info_s_rf
        real(wp) :: r0(M), c0(N), rc0, cc0, am0
        AB0 = AB
        AB0(:,3) = 0.0_wp
        call sgbequb(M, N, KL, KU, AB0, LDAB, r0, c0, rc0, cc0, am0, info_s_rf)
        call mfi_sgbequb(AB0, r0, c0, info=info_s)
        call assert(info_s == info_s_rf .and. info_s > M, &
            "zero column not reported by mfi_sgbequb")
        AB0 = AB
        AB0(KU+1, 2) = 0.0_wp
        AB0(KU, 3) = 0.0_wp
        AB0(KU+2, 1) = 0.0_wp
        call sgbequb(M, N, KL, KU, AB0, LDAB, r0, c0, rc0, cc0, am0, info_s_rf)
        call mfi_sgbequb(AB0, r0, c0, info=info_s)
        call assert(info_s == info_s_rf .and. info_s > 0 .and. info_s <= M, &
            "zero row not reported by mfi_sgbequb")
    end block

    ! Non-symmetric band (kl != ku)
    block
        integer, parameter :: KL2 = 2, KU2 = 1, LD2 = KL2+KU2+1
        real(REAL32) :: AB2(LD2,N)
        real(REAL32) :: R2(M), R2_rf(M), C2(N), C2_rf(N), rc2, cc2, am2, rc2_rf, cc2_rf, am2_rf
        integer :: info2, info2_rf
        AB2 = 0.0_wp
        do j = 1, N
            AB2(KU2+1, j) = real(j + 1, wp)
            if (j < N) AB2(KU2, j+1) = 0.5_wp
            if (j < N) AB2(KU2+2, j) = 0.25_wp
            if (j < N-1) AB2(KU2+3, j) = 0.125_wp
        end do
        call sgbequb(M, N, KL2, KU2, AB2, LD2, R2_rf, C2_rf, rc2_rf, cc2_rf, am2_rf, info2_rf)
        call mfi_sgbequb(AB2, R2, C2, kl=KL2, ku=KU2, rowcnd=rc2, colcnd=cc2, amax=am2, info=info2)
        call assert(info2 == info2_rf .and. &
                    all(abs(R2 - R2_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(C2 - C2_rf) < sqrt(epsilon(1.0_wp))), &
                    "kl=2, ku=1 results differ for mfi_sgbequb")
    end block

    ! n = 0
    block
        real(REAL32) :: AB_zero(1,0)
        real(REAL32) :: R1(1), C0(0)
        integer :: info0
        R1 = 0.0_wp
        call mfi_sgbequb(AB_zero, R1, C0, info=info0)
        call assert(info0 == 0 .and. abs(R1(1) - 1.0_wp) < epsilon(1.0_wp), &
            "n=0 should succeed for mfi_sgbequb")
        block
            real(REAL32) :: AB00(0,0)
            real(REAL32) :: R00(0)
            call mfi_sgbequb(AB00, R00, C0, info=info0)
            call assert(info0 == 0, "ab(0,0) should succeed for mfi_sgbequb")
        end block
        call mfi_sgbequb(AB, R1, C0, m=6, info=info0)
        call assert(info0 == -1001, "m > size(r) not rejected by mfi_sgbequb")
    end block

    ! Short r/c and invalid band parameters are rejected
    block
        real(REAL32) :: C_bad(1)
        integer :: info0
        C_bad = 0.0_wp
        call mfi_sgbequb(AB, R_mfi, C_bad, info=info0)
        call assert(info0 == -1001, "short c not rejected by mfi_sgbequb")
        call mfi_sgbequb(AB, R_mfi, C_mfi, kl=2, ku=1, info=info0)
        call assert(info0 == -1001, "oversized kl not rejected by mfi_sgbequb")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dgbequb_gpu
    use f77_lapack, only: dgbequb
    use mfi_blas
    use mfi_lapack, only: mfi_gbequb, mfi_dgbequb

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 5, N = 5, KL = 1, KU = 1, LDAB = KL+KU+1
    real(REAL64) :: AB(LDAB,N)
    real(REAL64) :: R_rf(M), R_mfi(M), C_rf(N), C_mfi(N)
    real(REAL64) :: rc_rf, cc_rf, am_rf, rc_mfi, cc_mfi, am_mfi
    integer :: info_rf, info_mfi, j

    call mfi_force_gpu()

    ! Band storage of a tridiagonal matrix with a magnitude spread
    AB = 0.0_wp
    do j = 1, N
        AB(KU+1, j) = real(j + 1, wp)
        if (j < N) AB(KU, j+1) = real(j, wp)
        if (j < N) AB(KU+2, j) = 0.5_wp
    end do

    ! Test f77 interface
    call dgbequb(M, N, KL, KU, AB, LDAB, R_rf, C_rf, rc_rf, cc_rf, am_rf, info_rf)
    call assert(info_rf == 0, "f77 dgbequb failed")

    ! Test mfi interface
    call mfi_dgbequb(AB, R_mfi, C_mfi, rowcnd=rc_mfi, colcnd=cc_mfi, amax=am_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(R_mfi - R_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(C_mfi - C_rf) < sqrt(epsilon(1.0_wp))) .and. &
                abs(rc_mfi - rc_rf) < sqrt(epsilon(1.0_wp)) .and. &
                abs(cc_mfi - cc_rf) < sqrt(epsilon(1.0_wp)) .and. &
                abs(am_mfi - am_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_dgbequb")

    ! Generic entry, diagnostics omitted
    R_mfi = -1.0_wp
    C_mfi = -1.0_wp
    call mfi_gbequb(AB, R_mfi, C_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(R_mfi - R_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(C_mfi - C_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_gbequb without diagnostics")

    ! A zero column and a zero row report info > 0 like the reference
    block
        real(REAL64) :: AB0(LDAB,N)
        integer :: info_s, info_s_rf
        real(wp) :: r0(M), c0(N), rc0, cc0, am0
        AB0 = AB
        AB0(:,3) = 0.0_wp
        call dgbequb(M, N, KL, KU, AB0, LDAB, r0, c0, rc0, cc0, am0, info_s_rf)
        call mfi_dgbequb(AB0, r0, c0, info=info_s)
        call assert(info_s == info_s_rf .and. info_s > M, &
            "zero column not reported by mfi_dgbequb")
        AB0 = AB
        AB0(KU+1, 2) = 0.0_wp
        AB0(KU, 3) = 0.0_wp
        AB0(KU+2, 1) = 0.0_wp
        call dgbequb(M, N, KL, KU, AB0, LDAB, r0, c0, rc0, cc0, am0, info_s_rf)
        call mfi_dgbequb(AB0, r0, c0, info=info_s)
        call assert(info_s == info_s_rf .and. info_s > 0 .and. info_s <= M, &
            "zero row not reported by mfi_dgbequb")
    end block

    ! Non-symmetric band (kl != ku)
    block
        integer, parameter :: KL2 = 2, KU2 = 1, LD2 = KL2+KU2+1
        real(REAL64) :: AB2(LD2,N)
        real(REAL64) :: R2(M), R2_rf(M), C2(N), C2_rf(N), rc2, cc2, am2, rc2_rf, cc2_rf, am2_rf
        integer :: info2, info2_rf
        AB2 = 0.0_wp
        do j = 1, N
            AB2(KU2+1, j) = real(j + 1, wp)
            if (j < N) AB2(KU2, j+1) = 0.5_wp
            if (j < N) AB2(KU2+2, j) = 0.25_wp
            if (j < N-1) AB2(KU2+3, j) = 0.125_wp
        end do
        call dgbequb(M, N, KL2, KU2, AB2, LD2, R2_rf, C2_rf, rc2_rf, cc2_rf, am2_rf, info2_rf)
        call mfi_dgbequb(AB2, R2, C2, kl=KL2, ku=KU2, rowcnd=rc2, colcnd=cc2, amax=am2, info=info2)
        call assert(info2 == info2_rf .and. &
                    all(abs(R2 - R2_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(C2 - C2_rf) < sqrt(epsilon(1.0_wp))), &
                    "kl=2, ku=1 results differ for mfi_dgbequb")
    end block

    ! n = 0
    block
        real(REAL64) :: AB_zero(1,0)
        real(REAL64) :: R1(1), C0(0)
        integer :: info0
        R1 = 0.0_wp
        call mfi_dgbequb(AB_zero, R1, C0, info=info0)
        call assert(info0 == 0 .and. abs(R1(1) - 1.0_wp) < epsilon(1.0_wp), &
            "n=0 should succeed for mfi_dgbequb")
        block
            real(REAL64) :: AB00(0,0)
            real(REAL64) :: R00(0)
            call mfi_dgbequb(AB00, R00, C0, info=info0)
            call assert(info0 == 0, "ab(0,0) should succeed for mfi_dgbequb")
        end block
        call mfi_dgbequb(AB, R1, C0, m=6, info=info0)
        call assert(info0 == -1001, "m > size(r) not rejected by mfi_dgbequb")
    end block

    ! Short r/c and invalid band parameters are rejected
    block
        real(REAL64) :: C_bad(1)
        integer :: info0
        C_bad = 0.0_wp
        call mfi_dgbequb(AB, R_mfi, C_bad, info=info0)
        call assert(info0 == -1001, "short c not rejected by mfi_dgbequb")
        call mfi_dgbequb(AB, R_mfi, C_mfi, kl=2, ku=1, info=info0)
        call assert(info0 == -1001, "oversized kl not rejected by mfi_dgbequb")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_cgbequb_gpu
    use f77_lapack, only: cgbequb
    use mfi_blas
    use mfi_lapack, only: mfi_gbequb, mfi_cgbequb

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 5, N = 5, KL = 1, KU = 1, LDAB = KL+KU+1
    complex(REAL32) :: AB(LDAB,N)
    real(REAL32) :: R_rf(M), R_mfi(M), C_rf(N), C_mfi(N)
    real(REAL32) :: rc_rf, cc_rf, am_rf, rc_mfi, cc_mfi, am_mfi
    integer :: info_rf, info_mfi, j

    call mfi_force_gpu()

    ! Band storage of a tridiagonal matrix with a magnitude spread
    AB = 0.0_wp
    do j = 1, N
        AB(KU+1, j) = real(j + 1, wp)
        if (j < N) AB(KU, j+1) = real(j, wp)
        if (j < N) AB(KU+2, j) = 0.5_wp
    end do

    ! Test f77 interface
    call cgbequb(M, N, KL, KU, AB, LDAB, R_rf, C_rf, rc_rf, cc_rf, am_rf, info_rf)
    call assert(info_rf == 0, "f77 cgbequb failed")

    ! Test mfi interface
    call mfi_cgbequb(AB, R_mfi, C_mfi, rowcnd=rc_mfi, colcnd=cc_mfi, amax=am_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(R_mfi - R_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(C_mfi - C_rf) < sqrt(epsilon(1.0_wp))) .and. &
                abs(rc_mfi - rc_rf) < sqrt(epsilon(1.0_wp)) .and. &
                abs(cc_mfi - cc_rf) < sqrt(epsilon(1.0_wp)) .and. &
                abs(am_mfi - am_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_cgbequb")

    ! Generic entry, diagnostics omitted
    R_mfi = -1.0_wp
    C_mfi = -1.0_wp
    call mfi_gbequb(AB, R_mfi, C_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(R_mfi - R_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(C_mfi - C_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_gbequb without diagnostics")

    ! A zero column and a zero row report info > 0 like the reference
    block
        complex(REAL32) :: AB0(LDAB,N)
        integer :: info_s, info_s_rf
        real(wp) :: r0(M), c0(N), rc0, cc0, am0
        AB0 = AB
        AB0(:,3) = 0.0_wp
        call cgbequb(M, N, KL, KU, AB0, LDAB, r0, c0, rc0, cc0, am0, info_s_rf)
        call mfi_cgbequb(AB0, r0, c0, info=info_s)
        call assert(info_s == info_s_rf .and. info_s > M, &
            "zero column not reported by mfi_cgbequb")
        AB0 = AB
        AB0(KU+1, 2) = 0.0_wp
        AB0(KU, 3) = 0.0_wp
        AB0(KU+2, 1) = 0.0_wp
        call cgbequb(M, N, KL, KU, AB0, LDAB, r0, c0, rc0, cc0, am0, info_s_rf)
        call mfi_cgbequb(AB0, r0, c0, info=info_s)
        call assert(info_s == info_s_rf .and. info_s > 0 .and. info_s <= M, &
            "zero row not reported by mfi_cgbequb")
    end block

    ! Non-symmetric band (kl != ku)
    block
        integer, parameter :: KL2 = 2, KU2 = 1, LD2 = KL2+KU2+1
        complex(REAL32) :: AB2(LD2,N)
        real(REAL32) :: R2(M), R2_rf(M), C2(N), C2_rf(N), rc2, cc2, am2, rc2_rf, cc2_rf, am2_rf
        integer :: info2, info2_rf
        AB2 = 0.0_wp
        do j = 1, N
            AB2(KU2+1, j) = real(j + 1, wp)
            if (j < N) AB2(KU2, j+1) = 0.5_wp
            if (j < N) AB2(KU2+2, j) = 0.25_wp
            if (j < N-1) AB2(KU2+3, j) = 0.125_wp
        end do
        call cgbequb(M, N, KL2, KU2, AB2, LD2, R2_rf, C2_rf, rc2_rf, cc2_rf, am2_rf, info2_rf)
        call mfi_cgbequb(AB2, R2, C2, kl=KL2, ku=KU2, rowcnd=rc2, colcnd=cc2, amax=am2, info=info2)
        call assert(info2 == info2_rf .and. &
                    all(abs(R2 - R2_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(C2 - C2_rf) < sqrt(epsilon(1.0_wp))), &
                    "kl=2, ku=1 results differ for mfi_cgbequb")
    end block

    ! n = 0
    block
        complex(REAL32) :: AB_zero(1,0)
        real(REAL32) :: R1(1), C0(0)
        integer :: info0
        R1 = 0.0_wp
        call mfi_cgbequb(AB_zero, R1, C0, info=info0)
        call assert(info0 == 0 .and. abs(R1(1) - 1.0_wp) < epsilon(1.0_wp), &
            "n=0 should succeed for mfi_cgbequb")
        block
            complex(REAL32) :: AB00(0,0)
            real(REAL32) :: R00(0)
            call mfi_cgbequb(AB00, R00, C0, info=info0)
            call assert(info0 == 0, "ab(0,0) should succeed for mfi_cgbequb")
        end block
        call mfi_cgbequb(AB, R1, C0, m=6, info=info0)
        call assert(info0 == -1001, "m > size(r) not rejected by mfi_cgbequb")
    end block

    ! Short r/c and invalid band parameters are rejected
    block
        real(REAL32) :: C_bad(1)
        integer :: info0
        C_bad = 0.0_wp
        call mfi_cgbequb(AB, R_mfi, C_bad, info=info0)
        call assert(info0 == -1001, "short c not rejected by mfi_cgbequb")
        call mfi_cgbequb(AB, R_mfi, C_mfi, kl=2, ku=1, info=info0)
        call assert(info0 == -1001, "oversized kl not rejected by mfi_cgbequb")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zgbequb_gpu
    use f77_lapack, only: zgbequb
    use mfi_blas
    use mfi_lapack, only: mfi_gbequb, mfi_zgbequb

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 5, N = 5, KL = 1, KU = 1, LDAB = KL+KU+1
    complex(REAL64) :: AB(LDAB,N)
    real(REAL64) :: R_rf(M), R_mfi(M), C_rf(N), C_mfi(N)
    real(REAL64) :: rc_rf, cc_rf, am_rf, rc_mfi, cc_mfi, am_mfi
    integer :: info_rf, info_mfi, j

    call mfi_force_gpu()

    ! Band storage of a tridiagonal matrix with a magnitude spread
    AB = 0.0_wp
    do j = 1, N
        AB(KU+1, j) = real(j + 1, wp)
        if (j < N) AB(KU, j+1) = real(j, wp)
        if (j < N) AB(KU+2, j) = 0.5_wp
    end do

    ! Test f77 interface
    call zgbequb(M, N, KL, KU, AB, LDAB, R_rf, C_rf, rc_rf, cc_rf, am_rf, info_rf)
    call assert(info_rf == 0, "f77 zgbequb failed")

    ! Test mfi interface
    call mfi_zgbequb(AB, R_mfi, C_mfi, rowcnd=rc_mfi, colcnd=cc_mfi, amax=am_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(R_mfi - R_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(C_mfi - C_rf) < sqrt(epsilon(1.0_wp))) .and. &
                abs(rc_mfi - rc_rf) < sqrt(epsilon(1.0_wp)) .and. &
                abs(cc_mfi - cc_rf) < sqrt(epsilon(1.0_wp)) .and. &
                abs(am_mfi - am_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_zgbequb")

    ! Generic entry, diagnostics omitted
    R_mfi = -1.0_wp
    C_mfi = -1.0_wp
    call mfi_gbequb(AB, R_mfi, C_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(R_mfi - R_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(C_mfi - C_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_gbequb without diagnostics")

    ! A zero column and a zero row report info > 0 like the reference
    block
        complex(REAL64) :: AB0(LDAB,N)
        integer :: info_s, info_s_rf
        real(wp) :: r0(M), c0(N), rc0, cc0, am0
        AB0 = AB
        AB0(:,3) = 0.0_wp
        call zgbequb(M, N, KL, KU, AB0, LDAB, r0, c0, rc0, cc0, am0, info_s_rf)
        call mfi_zgbequb(AB0, r0, c0, info=info_s)
        call assert(info_s == info_s_rf .and. info_s > M, &
            "zero column not reported by mfi_zgbequb")
        AB0 = AB
        AB0(KU+1, 2) = 0.0_wp
        AB0(KU, 3) = 0.0_wp
        AB0(KU+2, 1) = 0.0_wp
        call zgbequb(M, N, KL, KU, AB0, LDAB, r0, c0, rc0, cc0, am0, info_s_rf)
        call mfi_zgbequb(AB0, r0, c0, info=info_s)
        call assert(info_s == info_s_rf .and. info_s > 0 .and. info_s <= M, &
            "zero row not reported by mfi_zgbequb")
    end block

    ! Non-symmetric band (kl != ku)
    block
        integer, parameter :: KL2 = 2, KU2 = 1, LD2 = KL2+KU2+1
        complex(REAL64) :: AB2(LD2,N)
        real(REAL64) :: R2(M), R2_rf(M), C2(N), C2_rf(N), rc2, cc2, am2, rc2_rf, cc2_rf, am2_rf
        integer :: info2, info2_rf
        AB2 = 0.0_wp
        do j = 1, N
            AB2(KU2+1, j) = real(j + 1, wp)
            if (j < N) AB2(KU2, j+1) = 0.5_wp
            if (j < N) AB2(KU2+2, j) = 0.25_wp
            if (j < N-1) AB2(KU2+3, j) = 0.125_wp
        end do
        call zgbequb(M, N, KL2, KU2, AB2, LD2, R2_rf, C2_rf, rc2_rf, cc2_rf, am2_rf, info2_rf)
        call mfi_zgbequb(AB2, R2, C2, kl=KL2, ku=KU2, rowcnd=rc2, colcnd=cc2, amax=am2, info=info2)
        call assert(info2 == info2_rf .and. &
                    all(abs(R2 - R2_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(C2 - C2_rf) < sqrt(epsilon(1.0_wp))), &
                    "kl=2, ku=1 results differ for mfi_zgbequb")
    end block

    ! n = 0
    block
        complex(REAL64) :: AB_zero(1,0)
        real(REAL64) :: R1(1), C0(0)
        integer :: info0
        R1 = 0.0_wp
        call mfi_zgbequb(AB_zero, R1, C0, info=info0)
        call assert(info0 == 0 .and. abs(R1(1) - 1.0_wp) < epsilon(1.0_wp), &
            "n=0 should succeed for mfi_zgbequb")
        block
            complex(REAL64) :: AB00(0,0)
            real(REAL64) :: R00(0)
            call mfi_zgbequb(AB00, R00, C0, info=info0)
            call assert(info0 == 0, "ab(0,0) should succeed for mfi_zgbequb")
        end block
        call mfi_zgbequb(AB, R1, C0, m=6, info=info0)
        call assert(info0 == -1001, "m > size(r) not rejected by mfi_zgbequb")
    end block

    ! Short r/c and invalid band parameters are rejected
    block
        real(REAL64) :: C_bad(1)
        integer :: info0
        C_bad = 0.0_wp
        call mfi_zgbequb(AB, R_mfi, C_bad, info=info0)
        call assert(info0 == -1001, "short c not rejected by mfi_zgbequb")
        call mfi_zgbequb(AB, R_mfi, C_mfi, kl=2, ku=1, info=info0)
        call assert(info0 == -1001, "oversized kl not rejected by mfi_zgbequb")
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


