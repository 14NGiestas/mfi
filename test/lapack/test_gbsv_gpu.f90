  program test_gbsv_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sgbsv, dgbsv, cgbsv, zgbsv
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
 call test_sgbsv_gpu 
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
        "testing [31ms[0m mfi_gbsv ([32mGPU[0m) against [31msgbsv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dgbsv_gpu 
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
        "testing [32md[0m mfi_gbsv ([32mGPU[0m) against [32mdgbsv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cgbsv_gpu 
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
        "testing [34mc[0m mfi_gbsv ([32mGPU[0m) against [34mcgbsv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zgbsv_gpu 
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
        "testing [33mz[0m mfi_gbsv ([32mGPU[0m) against [33mzgbsv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sgbsv_gpu
    use f77_lapack, only: sgbsv, f77_gbsv
    use mfi_blas
    use mfi_lapack, only: mfi_gbsv, mfi_sgbsv

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 5, KL = 1, KU = 1, LDAB = 2*KL+KU+1, NRHS = 2
    real(REAL32) :: AB(LDAB,N), AB_rf(LDAB,N), AB_mfi(LDAB,N)
    real(REAL32) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: IPIV_rf(N), IPIV_mfi(N), i
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Tridiagonal band matrix that forces row interchanges
    AB = 0.0_wp
    AB(KL+KU+1,:) = 4.0_wp
    AB(KL+KU,2:N) = cmplx(-2.0_wp, 1.0_wp, wp)
    AB(KL+KU+2,1:N-1) = -10.0_wp
    B = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                 cmplx(3.0_wp, 0.5_wp, wp), cmplx(4.0_wp, 0.0_wp, wp), cmplx(5.0_wp, 1.0_wp, wp), &
                 cmplx(-1.0_wp, 0.0_wp, wp), cmplx(0.5_wp, 1.0_wp, wp), &
                 cmplx(2.0_wp, -0.5_wp, wp), cmplx(1.0_wp, 0.0_wp, wp), cmplx(0.0_wp, 2.0_wp, wp)], [N,NRHS])

    ! Test f77 interface
    AB_rf = AB
    B_rf = B
    call sgbsv(N, KL, KU, NRHS, AB_rf, LDAB, IPIV_rf, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 sgbsv failed")
    call assert(any(IPIV_rf /= [(i, i=1,N)]), "reference did not pivot")

    ! Test mfi interface (explicit band parameters)
    AB_mfi = AB
    B_mfi = B
    IPIV_mfi = 0
    call mfi_sgbsv(AB_mfi, IPIV_mfi, B_mfi, kl=KL, ku=KU, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(AB_mfi - AB_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(IPIV_mfi == IPIV_rf), "different results for mfi_sgbsv")

    ! ipiv omitted (internal allocation; b must be a keyword argument)
    AB_mfi = AB
    B_mfi = B
    call mfi_sgbsv(AB_mfi, b=B_mfi, kl=KL, ku=KU, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_sgbsv without ipiv")

    ! Defaults
    AB_mfi = AB
    B_mfi = B
    IPIV_mfi = 0
    call mfi_sgbsv(AB_mfi, IPIV_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(IPIV_mfi == IPIV_rf), "default arguments differ for mfi_sgbsv")

    ! Generic entry point
    AB_mfi = AB
    B_mfi = B
    IPIV_mfi = 0
    call mfi_gbsv(AB_mfi, IPIV_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(IPIV_mfi == IPIV_rf), "generic results differ for mfi_gbsv")

    ! kl=2, ku=1 (kl and ku cannot be swapped)
    block
        integer, parameter :: KL2 = 2, KU2 = 1, LD2 = 2*KL2+KU2+1
        real(REAL32) :: A3(LD2,N), A3_rf(LD2,N), B3(N,NRHS), B3_rf(N,NRHS)
        integer :: IP3(N), IP3_rf(N), info3
        A3 = 0.0_wp
        A3(KL2+KU2+1,:) = 4.0_wp
        A3(KL2+KU2,2:N) = -1.0_wp
        A3(KL2+KU2+2,1:N-1) = -2.0_wp
        A3(KL2+KU2+3,1:N-2) = -3.0_wp
        A3_rf = A3
        B3_rf = B
        call sgbsv(N, KL2, KU2, NRHS, A3_rf, LD2, IP3_rf, B3_rf, N, info_rf)
        call assert(info_rf == 0, "f77 sgbsv failed (kl=2)")
        B3 = B
        call mfi_sgbsv(A3, IP3, B3, kl=KL2, ku=KU2, info=info3)
        call assert(info3 == info_rf .and. all(abs(B3 - B3_rf) < sqrt(epsilon(1.0_wp))) .and. &
            all(IP3 == IP3_rf), "kl=2 results differ for mfi_sgbsv")
    end block

    ! Singular band reports info > 0 (same as the reference)
    block
        real(REAL32) :: A4(LDAB,N), A4_rf(LDAB,N), B4(N,NRHS), B4_rf(N,NRHS)
        integer :: IP4(N), IP4_rf(N), info4
        A4 = 0.0_wp
        A4_rf = A4
        B4 = B
        B4_rf = B
        call sgbsv(N, KL, KU, NRHS, A4_rf, LDAB, IP4_rf, B4_rf, N, info_rf)
        call mfi_sgbsv(A4, IP4, B4, info=info4)
        call assert(info4 == info_rf .and. info4 > 0, &
            "singular band not reported by mfi_sgbsv")
    end block

    ! Empty problems
    block
        real(REAL32) :: AB0(LDAB,0), B0(0,NRHS), B_N0(N,0)
        integer :: IP0(N), info0
        IP0 = 0
        call mfi_sgbsv(AB0, IP0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_sgbsv")
        AB_mfi = AB
        call mfi_sgbsv(AB_mfi, IP0, B_N0, info=info0)
        call assert(info0 == 0, "nrhs=0 should succeed for mfi_sgbsv")
    end block

    ! Short buffers must be rejected
    block
        real(REAL32) :: B_bad(1,NRHS)
        integer :: IPIV_bad(1), info0
        B_bad = 0.0_wp
        IPIV_bad = 0
        AB_mfi = AB
        call mfi_sgbsv(AB_mfi, IPIV_bad, B_mfi, info=info0)
        call assert(info0 == -1001, "short ipiv not rejected by mfi_sgbsv")
        call mfi_sgbsv(AB_mfi, IPIV_mfi, B_bad, info=info0)
        call assert(info0 == -1001, "short b not rejected by mfi_sgbsv")
        call mfi_sgbsv(AB_mfi, IPIV_mfi, B_mfi, kl=huge(0), info=info0)
        call assert(info0 == -1001, "overflowing kl not rejected by mfi_sgbsv")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dgbsv_gpu
    use f77_lapack, only: dgbsv, f77_gbsv
    use mfi_blas
    use mfi_lapack, only: mfi_gbsv, mfi_dgbsv

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 5, KL = 1, KU = 1, LDAB = 2*KL+KU+1, NRHS = 2
    real(REAL64) :: AB(LDAB,N), AB_rf(LDAB,N), AB_mfi(LDAB,N)
    real(REAL64) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: IPIV_rf(N), IPIV_mfi(N), i
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Tridiagonal band matrix that forces row interchanges
    AB = 0.0_wp
    AB(KL+KU+1,:) = 4.0_wp
    AB(KL+KU,2:N) = cmplx(-2.0_wp, 1.0_wp, wp)
    AB(KL+KU+2,1:N-1) = -10.0_wp
    B = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                 cmplx(3.0_wp, 0.5_wp, wp), cmplx(4.0_wp, 0.0_wp, wp), cmplx(5.0_wp, 1.0_wp, wp), &
                 cmplx(-1.0_wp, 0.0_wp, wp), cmplx(0.5_wp, 1.0_wp, wp), &
                 cmplx(2.0_wp, -0.5_wp, wp), cmplx(1.0_wp, 0.0_wp, wp), cmplx(0.0_wp, 2.0_wp, wp)], [N,NRHS])

    ! Test f77 interface
    AB_rf = AB
    B_rf = B
    call dgbsv(N, KL, KU, NRHS, AB_rf, LDAB, IPIV_rf, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 dgbsv failed")
    call assert(any(IPIV_rf /= [(i, i=1,N)]), "reference did not pivot")

    ! Test mfi interface (explicit band parameters)
    AB_mfi = AB
    B_mfi = B
    IPIV_mfi = 0
    call mfi_dgbsv(AB_mfi, IPIV_mfi, B_mfi, kl=KL, ku=KU, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(AB_mfi - AB_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(IPIV_mfi == IPIV_rf), "different results for mfi_dgbsv")

    ! ipiv omitted (internal allocation; b must be a keyword argument)
    AB_mfi = AB
    B_mfi = B
    call mfi_dgbsv(AB_mfi, b=B_mfi, kl=KL, ku=KU, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dgbsv without ipiv")

    ! Defaults
    AB_mfi = AB
    B_mfi = B
    IPIV_mfi = 0
    call mfi_dgbsv(AB_mfi, IPIV_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(IPIV_mfi == IPIV_rf), "default arguments differ for mfi_dgbsv")

    ! Generic entry point
    AB_mfi = AB
    B_mfi = B
    IPIV_mfi = 0
    call mfi_gbsv(AB_mfi, IPIV_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(IPIV_mfi == IPIV_rf), "generic results differ for mfi_gbsv")

    ! kl=2, ku=1 (kl and ku cannot be swapped)
    block
        integer, parameter :: KL2 = 2, KU2 = 1, LD2 = 2*KL2+KU2+1
        real(REAL64) :: A3(LD2,N), A3_rf(LD2,N), B3(N,NRHS), B3_rf(N,NRHS)
        integer :: IP3(N), IP3_rf(N), info3
        A3 = 0.0_wp
        A3(KL2+KU2+1,:) = 4.0_wp
        A3(KL2+KU2,2:N) = -1.0_wp
        A3(KL2+KU2+2,1:N-1) = -2.0_wp
        A3(KL2+KU2+3,1:N-2) = -3.0_wp
        A3_rf = A3
        B3_rf = B
        call dgbsv(N, KL2, KU2, NRHS, A3_rf, LD2, IP3_rf, B3_rf, N, info_rf)
        call assert(info_rf == 0, "f77 dgbsv failed (kl=2)")
        B3 = B
        call mfi_dgbsv(A3, IP3, B3, kl=KL2, ku=KU2, info=info3)
        call assert(info3 == info_rf .and. all(abs(B3 - B3_rf) < sqrt(epsilon(1.0_wp))) .and. &
            all(IP3 == IP3_rf), "kl=2 results differ for mfi_dgbsv")
    end block

    ! Singular band reports info > 0 (same as the reference)
    block
        real(REAL64) :: A4(LDAB,N), A4_rf(LDAB,N), B4(N,NRHS), B4_rf(N,NRHS)
        integer :: IP4(N), IP4_rf(N), info4
        A4 = 0.0_wp
        A4_rf = A4
        B4 = B
        B4_rf = B
        call dgbsv(N, KL, KU, NRHS, A4_rf, LDAB, IP4_rf, B4_rf, N, info_rf)
        call mfi_dgbsv(A4, IP4, B4, info=info4)
        call assert(info4 == info_rf .and. info4 > 0, &
            "singular band not reported by mfi_dgbsv")
    end block

    ! Empty problems
    block
        real(REAL64) :: AB0(LDAB,0), B0(0,NRHS), B_N0(N,0)
        integer :: IP0(N), info0
        IP0 = 0
        call mfi_dgbsv(AB0, IP0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_dgbsv")
        AB_mfi = AB
        call mfi_dgbsv(AB_mfi, IP0, B_N0, info=info0)
        call assert(info0 == 0, "nrhs=0 should succeed for mfi_dgbsv")
    end block

    ! Short buffers must be rejected
    block
        real(REAL64) :: B_bad(1,NRHS)
        integer :: IPIV_bad(1), info0
        B_bad = 0.0_wp
        IPIV_bad = 0
        AB_mfi = AB
        call mfi_dgbsv(AB_mfi, IPIV_bad, B_mfi, info=info0)
        call assert(info0 == -1001, "short ipiv not rejected by mfi_dgbsv")
        call mfi_dgbsv(AB_mfi, IPIV_mfi, B_bad, info=info0)
        call assert(info0 == -1001, "short b not rejected by mfi_dgbsv")
        call mfi_dgbsv(AB_mfi, IPIV_mfi, B_mfi, kl=huge(0), info=info0)
        call assert(info0 == -1001, "overflowing kl not rejected by mfi_dgbsv")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_cgbsv_gpu
    use f77_lapack, only: cgbsv, f77_gbsv
    use mfi_blas
    use mfi_lapack, only: mfi_gbsv, mfi_cgbsv

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 5, KL = 1, KU = 1, LDAB = 2*KL+KU+1, NRHS = 2
    complex(REAL32) :: AB(LDAB,N), AB_rf(LDAB,N), AB_mfi(LDAB,N)
    complex(REAL32) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: IPIV_rf(N), IPIV_mfi(N), i
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Tridiagonal band matrix that forces row interchanges
    AB = 0.0_wp
    AB(KL+KU+1,:) = 4.0_wp
    AB(KL+KU,2:N) = cmplx(-2.0_wp, 1.0_wp, wp)
    AB(KL+KU+2,1:N-1) = -10.0_wp
    B = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                 cmplx(3.0_wp, 0.5_wp, wp), cmplx(4.0_wp, 0.0_wp, wp), cmplx(5.0_wp, 1.0_wp, wp), &
                 cmplx(-1.0_wp, 0.0_wp, wp), cmplx(0.5_wp, 1.0_wp, wp), &
                 cmplx(2.0_wp, -0.5_wp, wp), cmplx(1.0_wp, 0.0_wp, wp), cmplx(0.0_wp, 2.0_wp, wp)], [N,NRHS])

    ! Test f77 interface
    AB_rf = AB
    B_rf = B
    call cgbsv(N, KL, KU, NRHS, AB_rf, LDAB, IPIV_rf, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 cgbsv failed")
    call assert(any(IPIV_rf /= [(i, i=1,N)]), "reference did not pivot")

    ! Test mfi interface (explicit band parameters)
    AB_mfi = AB
    B_mfi = B
    IPIV_mfi = 0
    call mfi_cgbsv(AB_mfi, IPIV_mfi, B_mfi, kl=KL, ku=KU, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(AB_mfi - AB_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(IPIV_mfi == IPIV_rf), "different results for mfi_cgbsv")

    ! ipiv omitted (internal allocation; b must be a keyword argument)
    AB_mfi = AB
    B_mfi = B
    call mfi_cgbsv(AB_mfi, b=B_mfi, kl=KL, ku=KU, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_cgbsv without ipiv")

    ! Defaults
    AB_mfi = AB
    B_mfi = B
    IPIV_mfi = 0
    call mfi_cgbsv(AB_mfi, IPIV_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(IPIV_mfi == IPIV_rf), "default arguments differ for mfi_cgbsv")

    ! Generic entry point
    AB_mfi = AB
    B_mfi = B
    IPIV_mfi = 0
    call mfi_gbsv(AB_mfi, IPIV_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(IPIV_mfi == IPIV_rf), "generic results differ for mfi_gbsv")

    ! kl=2, ku=1 (kl and ku cannot be swapped)
    block
        integer, parameter :: KL2 = 2, KU2 = 1, LD2 = 2*KL2+KU2+1
        complex(REAL32) :: A3(LD2,N), A3_rf(LD2,N), B3(N,NRHS), B3_rf(N,NRHS)
        integer :: IP3(N), IP3_rf(N), info3
        A3 = 0.0_wp
        A3(KL2+KU2+1,:) = 4.0_wp
        A3(KL2+KU2,2:N) = -1.0_wp
        A3(KL2+KU2+2,1:N-1) = -2.0_wp
        A3(KL2+KU2+3,1:N-2) = -3.0_wp
        A3_rf = A3
        B3_rf = B
        call cgbsv(N, KL2, KU2, NRHS, A3_rf, LD2, IP3_rf, B3_rf, N, info_rf)
        call assert(info_rf == 0, "f77 cgbsv failed (kl=2)")
        B3 = B
        call mfi_cgbsv(A3, IP3, B3, kl=KL2, ku=KU2, info=info3)
        call assert(info3 == info_rf .and. all(abs(B3 - B3_rf) < sqrt(epsilon(1.0_wp))) .and. &
            all(IP3 == IP3_rf), "kl=2 results differ for mfi_cgbsv")
    end block

    ! Singular band reports info > 0 (same as the reference)
    block
        complex(REAL32) :: A4(LDAB,N), A4_rf(LDAB,N), B4(N,NRHS), B4_rf(N,NRHS)
        integer :: IP4(N), IP4_rf(N), info4
        A4 = 0.0_wp
        A4_rf = A4
        B4 = B
        B4_rf = B
        call cgbsv(N, KL, KU, NRHS, A4_rf, LDAB, IP4_rf, B4_rf, N, info_rf)
        call mfi_cgbsv(A4, IP4, B4, info=info4)
        call assert(info4 == info_rf .and. info4 > 0, &
            "singular band not reported by mfi_cgbsv")
    end block

    ! Empty problems
    block
        complex(REAL32) :: AB0(LDAB,0), B0(0,NRHS), B_N0(N,0)
        integer :: IP0(N), info0
        IP0 = 0
        call mfi_cgbsv(AB0, IP0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_cgbsv")
        AB_mfi = AB
        call mfi_cgbsv(AB_mfi, IP0, B_N0, info=info0)
        call assert(info0 == 0, "nrhs=0 should succeed for mfi_cgbsv")
    end block

    ! Short buffers must be rejected
    block
        complex(REAL32) :: B_bad(1,NRHS)
        integer :: IPIV_bad(1), info0
        B_bad = 0.0_wp
        IPIV_bad = 0
        AB_mfi = AB
        call mfi_cgbsv(AB_mfi, IPIV_bad, B_mfi, info=info0)
        call assert(info0 == -1001, "short ipiv not rejected by mfi_cgbsv")
        call mfi_cgbsv(AB_mfi, IPIV_mfi, B_bad, info=info0)
        call assert(info0 == -1001, "short b not rejected by mfi_cgbsv")
        call mfi_cgbsv(AB_mfi, IPIV_mfi, B_mfi, kl=huge(0), info=info0)
        call assert(info0 == -1001, "overflowing kl not rejected by mfi_cgbsv")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zgbsv_gpu
    use f77_lapack, only: zgbsv, f77_gbsv
    use mfi_blas
    use mfi_lapack, only: mfi_gbsv, mfi_zgbsv

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 5, KL = 1, KU = 1, LDAB = 2*KL+KU+1, NRHS = 2
    complex(REAL64) :: AB(LDAB,N), AB_rf(LDAB,N), AB_mfi(LDAB,N)
    complex(REAL64) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: IPIV_rf(N), IPIV_mfi(N), i
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Tridiagonal band matrix that forces row interchanges
    AB = 0.0_wp
    AB(KL+KU+1,:) = 4.0_wp
    AB(KL+KU,2:N) = cmplx(-2.0_wp, 1.0_wp, wp)
    AB(KL+KU+2,1:N-1) = -10.0_wp
    B = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                 cmplx(3.0_wp, 0.5_wp, wp), cmplx(4.0_wp, 0.0_wp, wp), cmplx(5.0_wp, 1.0_wp, wp), &
                 cmplx(-1.0_wp, 0.0_wp, wp), cmplx(0.5_wp, 1.0_wp, wp), &
                 cmplx(2.0_wp, -0.5_wp, wp), cmplx(1.0_wp, 0.0_wp, wp), cmplx(0.0_wp, 2.0_wp, wp)], [N,NRHS])

    ! Test f77 interface
    AB_rf = AB
    B_rf = B
    call zgbsv(N, KL, KU, NRHS, AB_rf, LDAB, IPIV_rf, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 zgbsv failed")
    call assert(any(IPIV_rf /= [(i, i=1,N)]), "reference did not pivot")

    ! Test mfi interface (explicit band parameters)
    AB_mfi = AB
    B_mfi = B
    IPIV_mfi = 0
    call mfi_zgbsv(AB_mfi, IPIV_mfi, B_mfi, kl=KL, ku=KU, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(AB_mfi - AB_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(IPIV_mfi == IPIV_rf), "different results for mfi_zgbsv")

    ! ipiv omitted (internal allocation; b must be a keyword argument)
    AB_mfi = AB
    B_mfi = B
    call mfi_zgbsv(AB_mfi, b=B_mfi, kl=KL, ku=KU, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_zgbsv without ipiv")

    ! Defaults
    AB_mfi = AB
    B_mfi = B
    IPIV_mfi = 0
    call mfi_zgbsv(AB_mfi, IPIV_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(IPIV_mfi == IPIV_rf), "default arguments differ for mfi_zgbsv")

    ! Generic entry point
    AB_mfi = AB
    B_mfi = B
    IPIV_mfi = 0
    call mfi_gbsv(AB_mfi, IPIV_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(IPIV_mfi == IPIV_rf), "generic results differ for mfi_gbsv")

    ! kl=2, ku=1 (kl and ku cannot be swapped)
    block
        integer, parameter :: KL2 = 2, KU2 = 1, LD2 = 2*KL2+KU2+1
        complex(REAL64) :: A3(LD2,N), A3_rf(LD2,N), B3(N,NRHS), B3_rf(N,NRHS)
        integer :: IP3(N), IP3_rf(N), info3
        A3 = 0.0_wp
        A3(KL2+KU2+1,:) = 4.0_wp
        A3(KL2+KU2,2:N) = -1.0_wp
        A3(KL2+KU2+2,1:N-1) = -2.0_wp
        A3(KL2+KU2+3,1:N-2) = -3.0_wp
        A3_rf = A3
        B3_rf = B
        call zgbsv(N, KL2, KU2, NRHS, A3_rf, LD2, IP3_rf, B3_rf, N, info_rf)
        call assert(info_rf == 0, "f77 zgbsv failed (kl=2)")
        B3 = B
        call mfi_zgbsv(A3, IP3, B3, kl=KL2, ku=KU2, info=info3)
        call assert(info3 == info_rf .and. all(abs(B3 - B3_rf) < sqrt(epsilon(1.0_wp))) .and. &
            all(IP3 == IP3_rf), "kl=2 results differ for mfi_zgbsv")
    end block

    ! Singular band reports info > 0 (same as the reference)
    block
        complex(REAL64) :: A4(LDAB,N), A4_rf(LDAB,N), B4(N,NRHS), B4_rf(N,NRHS)
        integer :: IP4(N), IP4_rf(N), info4
        A4 = 0.0_wp
        A4_rf = A4
        B4 = B
        B4_rf = B
        call zgbsv(N, KL, KU, NRHS, A4_rf, LDAB, IP4_rf, B4_rf, N, info_rf)
        call mfi_zgbsv(A4, IP4, B4, info=info4)
        call assert(info4 == info_rf .and. info4 > 0, &
            "singular band not reported by mfi_zgbsv")
    end block

    ! Empty problems
    block
        complex(REAL64) :: AB0(LDAB,0), B0(0,NRHS), B_N0(N,0)
        integer :: IP0(N), info0
        IP0 = 0
        call mfi_zgbsv(AB0, IP0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_zgbsv")
        AB_mfi = AB
        call mfi_zgbsv(AB_mfi, IP0, B_N0, info=info0)
        call assert(info0 == 0, "nrhs=0 should succeed for mfi_zgbsv")
    end block

    ! Short buffers must be rejected
    block
        complex(REAL64) :: B_bad(1,NRHS)
        integer :: IPIV_bad(1), info0
        B_bad = 0.0_wp
        IPIV_bad = 0
        AB_mfi = AB
        call mfi_zgbsv(AB_mfi, IPIV_bad, B_mfi, info=info0)
        call assert(info0 == -1001, "short ipiv not rejected by mfi_zgbsv")
        call mfi_zgbsv(AB_mfi, IPIV_mfi, B_bad, info=info0)
        call assert(info0 == -1001, "short b not rejected by mfi_zgbsv")
        call mfi_zgbsv(AB_mfi, IPIV_mfi, B_mfi, kl=huge(0), info=info0)
        call assert(info0 == -1001, "overflowing kl not rejected by mfi_zgbsv")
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


