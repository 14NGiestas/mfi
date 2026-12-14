  program test_gbtrs_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sgbtrs, dgbtrs, cgbtrs, zgbtrs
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
 call test_sgbtrs_gpu 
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
        "testing [31ms[0m mfi_gbtrs ([32mGPU[0m) against [31msgbtrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dgbtrs_gpu 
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
        "testing [32md[0m mfi_gbtrs ([32mGPU[0m) against [32mdgbtrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cgbtrs_gpu 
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
        "testing [34mc[0m mfi_gbtrs ([32mGPU[0m) against [34mcgbtrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zgbtrs_gpu 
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
        "testing [33mz[0m mfi_gbtrs ([32mGPU[0m) against [33mzgbtrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sgbtrs_gpu
    use f77_lapack, only: sgbtrs, f77_gbtrs, sgbtrf
    use mfi_blas
    use mfi_lapack, only: mfi_gbtrs, mfi_sgbtrs, mfi_gbtrf

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 5, KL = 1, KU = 1, LDAB = 2*KL+KU+1, NRHS = 2
    real(REAL32) :: AB(LDAB,N), AB_rf(LDAB,N), AB_mfi(LDAB,N)
    real(REAL32) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: IPIV(N), IPIV_rf(N), IPIV_mfi(N)
    integer :: info, info_rf, info_mfi, i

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

    ! Reference: f77 factorization + f77 solve
    AB_rf = AB
    call sgbtrf(N, N, KL, KU, AB_rf, LDAB, IPIV_rf, info)
    call assert(info == 0, "f77 sgbtrf failed")
    call assert(any(IPIV_rf /= [(i, i=1,N)]), "reference did not pivot")
    B_rf = B
    call sgbtrs('N', N, KL, KU, NRHS, AB_rf, LDAB, IPIV_rf, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 sgbtrs failed")

    ! MFI: factor with the wrapper, then solve (default trans)
    AB_mfi = AB
    call mfi_gbtrf(AB_mfi, ipiv=IPIV_mfi, info=info_mfi)
    call assert(info_mfi == 0, "mfi_gbtrf failed")
    B_mfi = B
    call mfi_sgbtrs(AB_mfi, IPIV_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_sgbtrs")

    ! Transpose, via the generic entry point
    B_rf = B
    call sgbtrs('T', N, KL, KU, NRHS, AB_rf, LDAB, IPIV_rf, B_rf, N, info_rf)
    B_mfi = B
    call mfi_gbtrs(AB_mfi, IPIV_mfi, B_mfi, trans='T', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "transposed results differ for mfi_gbtrs")

    ! Conjugate-transpose solve ('C'), and AB must stay untouched
    B_rf = B
    call sgbtrs('C', N, KL, KU, NRHS, AB_rf, LDAB, IPIV_rf, B_rf, N, info_rf)
    block
        real(REAL32) :: AB_save(LDAB,N)
        B_mfi = B
        AB_save = AB_mfi
        call mfi_sgbtrs(AB_mfi, IPIV_mfi, B_mfi, trans='C', info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(AB_mfi == AB_save), "conjugate-transposed results differ for mfi_sgbtrs")
    end block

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
        call sgbtrf(N, N, KL2, KU2, A3_rf, LD2, IP3_rf, info)
        call assert(info == 0, "f77 sgbtrf failed (kl=2)")
        B3_rf = B
        call sgbtrs('N', N, KL2, KU2, NRHS, A3_rf, LD2, IP3_rf, B3_rf, N, info_rf)
        call mfi_gbtrf(A3, ipiv=IP3, kl=KL2, ku=KU2, info=info3)
        B3 = B
        call mfi_sgbtrs(A3, IP3, B3, kl=KL2, ku=KU2, info=info3)
        call assert(info3 == info_rf .and. all(abs(B3 - B3_rf) < sqrt(epsilon(1.0_wp))), &
            "kl=2 results differ for mfi_sgbtrs")
    end block

    ! Empty problems
    block
        real(REAL32) :: AB0(1,0), B0(1,0), B_N0(N,0)
        integer :: IP0(1), info0
        IP0 = 0
        call mfi_sgbtrs(AB0, IP0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_sgbtrs")
        call mfi_sgbtrs(AB_mfi, IPIV_mfi, B_N0, info=info0)
        call assert(info0 == 0, "nrhs=0 should succeed for mfi_sgbtrs")
    end block

    ! Short B, short ipiv and invalid kl/trans must be rejected
    block
        real(REAL32) :: B_bad(1,NRHS)
        integer :: IPIV_bad(1)
        B_bad = 0.0_wp
        IPIV_bad = 0
        B_mfi = B
        call mfi_sgbtrs(AB_mfi, IPIV_mfi, B_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short b not rejected by mfi_sgbtrs")
        call mfi_sgbtrs(AB_mfi, IPIV_bad, B_mfi, info=info_mfi)
        call assert(info_mfi == -1001, "short ipiv not rejected by mfi_sgbtrs")
        call mfi_sgbtrs(AB_mfi, IPIV_mfi, B_mfi, kl=-1, info=info_mfi)
        call assert(info_mfi == -1001, "negative kl not rejected by mfi_sgbtrs")
        call mfi_sgbtrs(AB_mfi, IPIV_mfi, B_mfi, trans='X', info=info_mfi)
        call assert(info_mfi == -1001, "invalid trans not rejected by mfi_sgbtrs")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dgbtrs_gpu
    use f77_lapack, only: dgbtrs, f77_gbtrs, dgbtrf
    use mfi_blas
    use mfi_lapack, only: mfi_gbtrs, mfi_dgbtrs, mfi_gbtrf

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 5, KL = 1, KU = 1, LDAB = 2*KL+KU+1, NRHS = 2
    real(REAL64) :: AB(LDAB,N), AB_rf(LDAB,N), AB_mfi(LDAB,N)
    real(REAL64) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: IPIV(N), IPIV_rf(N), IPIV_mfi(N)
    integer :: info, info_rf, info_mfi, i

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

    ! Reference: f77 factorization + f77 solve
    AB_rf = AB
    call dgbtrf(N, N, KL, KU, AB_rf, LDAB, IPIV_rf, info)
    call assert(info == 0, "f77 dgbtrf failed")
    call assert(any(IPIV_rf /= [(i, i=1,N)]), "reference did not pivot")
    B_rf = B
    call dgbtrs('N', N, KL, KU, NRHS, AB_rf, LDAB, IPIV_rf, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 dgbtrs failed")

    ! MFI: factor with the wrapper, then solve (default trans)
    AB_mfi = AB
    call mfi_gbtrf(AB_mfi, ipiv=IPIV_mfi, info=info_mfi)
    call assert(info_mfi == 0, "mfi_gbtrf failed")
    B_mfi = B
    call mfi_dgbtrs(AB_mfi, IPIV_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dgbtrs")

    ! Transpose, via the generic entry point
    B_rf = B
    call dgbtrs('T', N, KL, KU, NRHS, AB_rf, LDAB, IPIV_rf, B_rf, N, info_rf)
    B_mfi = B
    call mfi_gbtrs(AB_mfi, IPIV_mfi, B_mfi, trans='T', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "transposed results differ for mfi_gbtrs")

    ! Conjugate-transpose solve ('C'), and AB must stay untouched
    B_rf = B
    call dgbtrs('C', N, KL, KU, NRHS, AB_rf, LDAB, IPIV_rf, B_rf, N, info_rf)
    block
        real(REAL64) :: AB_save(LDAB,N)
        B_mfi = B
        AB_save = AB_mfi
        call mfi_dgbtrs(AB_mfi, IPIV_mfi, B_mfi, trans='C', info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(AB_mfi == AB_save), "conjugate-transposed results differ for mfi_dgbtrs")
    end block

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
        call dgbtrf(N, N, KL2, KU2, A3_rf, LD2, IP3_rf, info)
        call assert(info == 0, "f77 dgbtrf failed (kl=2)")
        B3_rf = B
        call dgbtrs('N', N, KL2, KU2, NRHS, A3_rf, LD2, IP3_rf, B3_rf, N, info_rf)
        call mfi_gbtrf(A3, ipiv=IP3, kl=KL2, ku=KU2, info=info3)
        B3 = B
        call mfi_dgbtrs(A3, IP3, B3, kl=KL2, ku=KU2, info=info3)
        call assert(info3 == info_rf .and. all(abs(B3 - B3_rf) < sqrt(epsilon(1.0_wp))), &
            "kl=2 results differ for mfi_dgbtrs")
    end block

    ! Empty problems
    block
        real(REAL64) :: AB0(1,0), B0(1,0), B_N0(N,0)
        integer :: IP0(1), info0
        IP0 = 0
        call mfi_dgbtrs(AB0, IP0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_dgbtrs")
        call mfi_dgbtrs(AB_mfi, IPIV_mfi, B_N0, info=info0)
        call assert(info0 == 0, "nrhs=0 should succeed for mfi_dgbtrs")
    end block

    ! Short B, short ipiv and invalid kl/trans must be rejected
    block
        real(REAL64) :: B_bad(1,NRHS)
        integer :: IPIV_bad(1)
        B_bad = 0.0_wp
        IPIV_bad = 0
        B_mfi = B
        call mfi_dgbtrs(AB_mfi, IPIV_mfi, B_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short b not rejected by mfi_dgbtrs")
        call mfi_dgbtrs(AB_mfi, IPIV_bad, B_mfi, info=info_mfi)
        call assert(info_mfi == -1001, "short ipiv not rejected by mfi_dgbtrs")
        call mfi_dgbtrs(AB_mfi, IPIV_mfi, B_mfi, kl=-1, info=info_mfi)
        call assert(info_mfi == -1001, "negative kl not rejected by mfi_dgbtrs")
        call mfi_dgbtrs(AB_mfi, IPIV_mfi, B_mfi, trans='X', info=info_mfi)
        call assert(info_mfi == -1001, "invalid trans not rejected by mfi_dgbtrs")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_cgbtrs_gpu
    use f77_lapack, only: cgbtrs, f77_gbtrs, cgbtrf
    use mfi_blas
    use mfi_lapack, only: mfi_gbtrs, mfi_cgbtrs, mfi_gbtrf

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 5, KL = 1, KU = 1, LDAB = 2*KL+KU+1, NRHS = 2
    complex(REAL32) :: AB(LDAB,N), AB_rf(LDAB,N), AB_mfi(LDAB,N)
    complex(REAL32) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: IPIV(N), IPIV_rf(N), IPIV_mfi(N)
    integer :: info, info_rf, info_mfi, i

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

    ! Reference: f77 factorization + f77 solve
    AB_rf = AB
    call cgbtrf(N, N, KL, KU, AB_rf, LDAB, IPIV_rf, info)
    call assert(info == 0, "f77 cgbtrf failed")
    call assert(any(IPIV_rf /= [(i, i=1,N)]), "reference did not pivot")
    B_rf = B
    call cgbtrs('N', N, KL, KU, NRHS, AB_rf, LDAB, IPIV_rf, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 cgbtrs failed")

    ! MFI: factor with the wrapper, then solve (default trans)
    AB_mfi = AB
    call mfi_gbtrf(AB_mfi, ipiv=IPIV_mfi, info=info_mfi)
    call assert(info_mfi == 0, "mfi_gbtrf failed")
    B_mfi = B
    call mfi_cgbtrs(AB_mfi, IPIV_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_cgbtrs")

    ! Transpose, via the generic entry point
    B_rf = B
    call cgbtrs('T', N, KL, KU, NRHS, AB_rf, LDAB, IPIV_rf, B_rf, N, info_rf)
    B_mfi = B
    call mfi_gbtrs(AB_mfi, IPIV_mfi, B_mfi, trans='T', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "transposed results differ for mfi_gbtrs")

    ! Conjugate-transpose solve ('C'), and AB must stay untouched
    B_rf = B
    call cgbtrs('C', N, KL, KU, NRHS, AB_rf, LDAB, IPIV_rf, B_rf, N, info_rf)
    block
        complex(REAL32) :: AB_save(LDAB,N)
        B_mfi = B
        AB_save = AB_mfi
        call mfi_cgbtrs(AB_mfi, IPIV_mfi, B_mfi, trans='C', info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(AB_mfi == AB_save), "conjugate-transposed results differ for mfi_cgbtrs")
    end block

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
        call cgbtrf(N, N, KL2, KU2, A3_rf, LD2, IP3_rf, info)
        call assert(info == 0, "f77 cgbtrf failed (kl=2)")
        B3_rf = B
        call cgbtrs('N', N, KL2, KU2, NRHS, A3_rf, LD2, IP3_rf, B3_rf, N, info_rf)
        call mfi_gbtrf(A3, ipiv=IP3, kl=KL2, ku=KU2, info=info3)
        B3 = B
        call mfi_cgbtrs(A3, IP3, B3, kl=KL2, ku=KU2, info=info3)
        call assert(info3 == info_rf .and. all(abs(B3 - B3_rf) < sqrt(epsilon(1.0_wp))), &
            "kl=2 results differ for mfi_cgbtrs")
    end block

    ! Empty problems
    block
        complex(REAL32) :: AB0(1,0), B0(1,0), B_N0(N,0)
        integer :: IP0(1), info0
        IP0 = 0
        call mfi_cgbtrs(AB0, IP0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_cgbtrs")
        call mfi_cgbtrs(AB_mfi, IPIV_mfi, B_N0, info=info0)
        call assert(info0 == 0, "nrhs=0 should succeed for mfi_cgbtrs")
    end block

    ! Short B, short ipiv and invalid kl/trans must be rejected
    block
        complex(REAL32) :: B_bad(1,NRHS)
        integer :: IPIV_bad(1)
        B_bad = 0.0_wp
        IPIV_bad = 0
        B_mfi = B
        call mfi_cgbtrs(AB_mfi, IPIV_mfi, B_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short b not rejected by mfi_cgbtrs")
        call mfi_cgbtrs(AB_mfi, IPIV_bad, B_mfi, info=info_mfi)
        call assert(info_mfi == -1001, "short ipiv not rejected by mfi_cgbtrs")
        call mfi_cgbtrs(AB_mfi, IPIV_mfi, B_mfi, kl=-1, info=info_mfi)
        call assert(info_mfi == -1001, "negative kl not rejected by mfi_cgbtrs")
        call mfi_cgbtrs(AB_mfi, IPIV_mfi, B_mfi, trans='X', info=info_mfi)
        call assert(info_mfi == -1001, "invalid trans not rejected by mfi_cgbtrs")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zgbtrs_gpu
    use f77_lapack, only: zgbtrs, f77_gbtrs, zgbtrf
    use mfi_blas
    use mfi_lapack, only: mfi_gbtrs, mfi_zgbtrs, mfi_gbtrf

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 5, KL = 1, KU = 1, LDAB = 2*KL+KU+1, NRHS = 2
    complex(REAL64) :: AB(LDAB,N), AB_rf(LDAB,N), AB_mfi(LDAB,N)
    complex(REAL64) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    integer :: IPIV(N), IPIV_rf(N), IPIV_mfi(N)
    integer :: info, info_rf, info_mfi, i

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

    ! Reference: f77 factorization + f77 solve
    AB_rf = AB
    call zgbtrf(N, N, KL, KU, AB_rf, LDAB, IPIV_rf, info)
    call assert(info == 0, "f77 zgbtrf failed")
    call assert(any(IPIV_rf /= [(i, i=1,N)]), "reference did not pivot")
    B_rf = B
    call zgbtrs('N', N, KL, KU, NRHS, AB_rf, LDAB, IPIV_rf, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 zgbtrs failed")

    ! MFI: factor with the wrapper, then solve (default trans)
    AB_mfi = AB
    call mfi_gbtrf(AB_mfi, ipiv=IPIV_mfi, info=info_mfi)
    call assert(info_mfi == 0, "mfi_gbtrf failed")
    B_mfi = B
    call mfi_zgbtrs(AB_mfi, IPIV_mfi, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_zgbtrs")

    ! Transpose, via the generic entry point
    B_rf = B
    call zgbtrs('T', N, KL, KU, NRHS, AB_rf, LDAB, IPIV_rf, B_rf, N, info_rf)
    B_mfi = B
    call mfi_gbtrs(AB_mfi, IPIV_mfi, B_mfi, trans='T', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "transposed results differ for mfi_gbtrs")

    ! Conjugate-transpose solve ('C'), and AB must stay untouched
    B_rf = B
    call zgbtrs('C', N, KL, KU, NRHS, AB_rf, LDAB, IPIV_rf, B_rf, N, info_rf)
    block
        complex(REAL64) :: AB_save(LDAB,N)
        B_mfi = B
        AB_save = AB_mfi
        call mfi_zgbtrs(AB_mfi, IPIV_mfi, B_mfi, trans='C', info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(AB_mfi == AB_save), "conjugate-transposed results differ for mfi_zgbtrs")
    end block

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
        call zgbtrf(N, N, KL2, KU2, A3_rf, LD2, IP3_rf, info)
        call assert(info == 0, "f77 zgbtrf failed (kl=2)")
        B3_rf = B
        call zgbtrs('N', N, KL2, KU2, NRHS, A3_rf, LD2, IP3_rf, B3_rf, N, info_rf)
        call mfi_gbtrf(A3, ipiv=IP3, kl=KL2, ku=KU2, info=info3)
        B3 = B
        call mfi_zgbtrs(A3, IP3, B3, kl=KL2, ku=KU2, info=info3)
        call assert(info3 == info_rf .and. all(abs(B3 - B3_rf) < sqrt(epsilon(1.0_wp))), &
            "kl=2 results differ for mfi_zgbtrs")
    end block

    ! Empty problems
    block
        complex(REAL64) :: AB0(1,0), B0(1,0), B_N0(N,0)
        integer :: IP0(1), info0
        IP0 = 0
        call mfi_zgbtrs(AB0, IP0, B0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_zgbtrs")
        call mfi_zgbtrs(AB_mfi, IPIV_mfi, B_N0, info=info0)
        call assert(info0 == 0, "nrhs=0 should succeed for mfi_zgbtrs")
    end block

    ! Short B, short ipiv and invalid kl/trans must be rejected
    block
        complex(REAL64) :: B_bad(1,NRHS)
        integer :: IPIV_bad(1)
        B_bad = 0.0_wp
        IPIV_bad = 0
        B_mfi = B
        call mfi_zgbtrs(AB_mfi, IPIV_mfi, B_bad, info=info_mfi)
        call assert(info_mfi == -1001, "short b not rejected by mfi_zgbtrs")
        call mfi_zgbtrs(AB_mfi, IPIV_bad, B_mfi, info=info_mfi)
        call assert(info_mfi == -1001, "short ipiv not rejected by mfi_zgbtrs")
        call mfi_zgbtrs(AB_mfi, IPIV_mfi, B_mfi, kl=-1, info=info_mfi)
        call assert(info_mfi == -1001, "negative kl not rejected by mfi_zgbtrs")
        call mfi_zgbtrs(AB_mfi, IPIV_mfi, B_mfi, trans='X', info=info_mfi)
        call assert(info_mfi == -1001, "invalid trans not rejected by mfi_zgbtrs")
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


