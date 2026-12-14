  program test_gbtf2_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sgbtf2, dgbtf2, cgbtf2, zgbtf2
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
 call test_sgbtf2_gpu 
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
        "testing [31ms[0m mfi_gbtf2 ([32mGPU[0m) against [31msgbtf2[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dgbtf2_gpu 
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
        "testing [32md[0m mfi_gbtf2 ([32mGPU[0m) against [32mdgbtf2[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cgbtf2_gpu 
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
        "testing [34mc[0m mfi_gbtf2 ([32mGPU[0m) against [34mcgbtf2[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zgbtf2_gpu 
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
        "testing [33mz[0m mfi_gbtf2 ([32mGPU[0m) against [33mzgbtf2[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sgbtf2_gpu
    use f77_lapack, only: sgbtf2, f77_gbtf2
    use mfi_blas
    use mfi_lapack, only: mfi_gbtf2, mfi_sgbtf2

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 5, N = 5, KL = 1, KU = 1, LDAB = 2*KL+KU+1
    real(REAL32) :: AB(LDAB,N), AB_rf(LDAB,N), AB_mfi(LDAB,N)
    integer :: IPIV(M), IPIV_rf(M), IPIV_mfi(M), i
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Tridiagonal band matrix that forces row interchanges (|sub| > |diag|)
    AB = 0.0_wp
    AB(KL+KU+1,:) = 4.0_wp
    AB(KL+KU,2:N) = -2.0_wp
    AB(KL+KU+2,1:N-1) = -10.0_wp

    ! Test f77 interface
    AB_rf = AB
    call sgbtf2(M, N, KL, KU, AB_rf, LDAB, IPIV_rf, info_rf)
    call assert(info_rf == 0, "f77 sgbtf2 failed")
    call assert(any(IPIV_rf /= [(i, i=1,M)]), "reference did not pivot")

    ! Test mfi interface with explicit sizes
    AB_mfi = AB
    IPIV_mfi = 0
    call mfi_sgbtf2(AB_mfi, ipiv=IPIV_mfi, m=M, kl=KL, ku=KU, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(AB_mfi - AB_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(IPIV_mfi == IPIV_rf), "different results for mfi_sgbtf2")

    ! Defaults (kl=(ldab-1)/3, ku=ldab-2kl-1, m=n)
    AB_mfi = AB
    call mfi_sgbtf2(AB_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(AB_mfi - AB_rf) < sqrt(epsilon(1.0_wp))), &
                "default arguments differ for mfi_sgbtf2")

    ! Generic entry point
    AB_mfi = AB
    call mfi_gbtf2(AB_mfi, kl=KL, ku=KU, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(AB_mfi - AB_rf) < sqrt(epsilon(1.0_wp))), &
                "generic results differ for mfi_gbtf2")

    ! Rectangular case m < n
    block
        real(REAL32) :: A2(LDAB,N), A2_rf(LDAB,N)
        integer :: IP2(3), IP2_rf(3), info2
        A2 = AB
        A2_rf = A2
        call sgbtf2(3, N, KL, KU, A2_rf, LDAB, IP2_rf, info_rf)
        call assert(info_rf == 0, "f77 sgbtf2 failed (m<n)")
        call mfi_sgbtf2(A2, ipiv=IP2, m=3, kl=KL, ku=KU, info=info2)
        call assert(info2 == info_rf .and. &
                    all(abs(A2 - A2_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(IP2 == IP2_rf), "m<n results differ for mfi_sgbtf2")
    end block

    ! Wider lower bandwidth (kl=2, ku=1) so kl and ku cannot be swapped
    block
        integer, parameter :: KL2 = 2, KU2 = 1, LD2 = 2*KL2+KU2+1, N2 = 6
        real(REAL32) :: A3(LD2,N2), A3_rf(LD2,N2)
        integer :: IP3(N2), IP3_rf(N2), info3
        A3 = 0.0_wp
        A3(KL2+KU2+1,:) = 4.0_wp
        A3(KL2+KU2,2:N2) = -1.0_wp
        A3(KL2+KU2+2,1:N2-1) = -2.0_wp
        A3(KL2+KU2+3,1:N2-2) = -3.0_wp
        A3_rf = A3
        call sgbtf2(N2, N2, KL2, KU2, A3_rf, LD2, IP3_rf, info_rf)
        call assert(info_rf == 0, "f77 sgbtf2 failed (kl=2)")
        call mfi_sgbtf2(A3, ipiv=IP3, kl=KL2, ku=KU2, info=info3)
        call assert(info3 == info_rf .and. &
                    all(abs(A3 - A3_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(IP3 == IP3_rf), "kl=2 results differ for mfi_sgbtf2")
    end block

    ! Singular band reports info > 0 (same as the reference)
    block
        real(REAL32) :: A4(LDAB,N), A4_rf(LDAB,N)
        integer :: IP4(N), IP4_rf(N), info4
        A4 = 0.0_wp
        A4_rf = A4
        call sgbtf2(N, N, KL, KU, A4_rf, LDAB, IP4_rf, info_rf)
        call mfi_sgbtf2(A4, ipiv=IP4, kl=KL, ku=KU, info=info4)
        call assert(info4 == info_rf .and. info4 > 0, &
                    "singular band not reported by mfi_sgbtf2")
    end block

    ! Error paths
    block
        real(REAL32) :: A0(1,0), A_bad(0,2)
        integer :: info0
        call mfi_sgbtf2(A0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_sgbtf2")
        call mfi_sgbtf2(A0, m=-1, info=info0)
        call assert(info0 == -1001, "negative m not rejected for n=0 by mfi_sgbtf2")
        call mfi_sgbtf2(A_bad, info=info0)
        call assert(info0 == -1001, "empty band not rejected by mfi_sgbtf2")
        AB_mfi = AB
        call mfi_sgbtf2(AB_mfi, kl=-1, info=info0)
        call assert(info0 == -1001, "negative kl not rejected by mfi_sgbtf2")
        call mfi_sgbtf2(AB_mfi, kl=2, ku=KU, info=info0)
        call assert(info0 == -1001, "oversized kl not rejected by mfi_sgbtf2")
        call mfi_sgbtf2(AB_mfi, ipiv=IPIV_rf(1:1), info=info0)
        call assert(info0 == -1001, "short ipiv not rejected by mfi_sgbtf2")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dgbtf2_gpu
    use f77_lapack, only: dgbtf2, f77_gbtf2
    use mfi_blas
    use mfi_lapack, only: mfi_gbtf2, mfi_dgbtf2

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 5, N = 5, KL = 1, KU = 1, LDAB = 2*KL+KU+1
    real(REAL64) :: AB(LDAB,N), AB_rf(LDAB,N), AB_mfi(LDAB,N)
    integer :: IPIV(M), IPIV_rf(M), IPIV_mfi(M), i
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Tridiagonal band matrix that forces row interchanges (|sub| > |diag|)
    AB = 0.0_wp
    AB(KL+KU+1,:) = 4.0_wp
    AB(KL+KU,2:N) = -2.0_wp
    AB(KL+KU+2,1:N-1) = -10.0_wp

    ! Test f77 interface
    AB_rf = AB
    call dgbtf2(M, N, KL, KU, AB_rf, LDAB, IPIV_rf, info_rf)
    call assert(info_rf == 0, "f77 dgbtf2 failed")
    call assert(any(IPIV_rf /= [(i, i=1,M)]), "reference did not pivot")

    ! Test mfi interface with explicit sizes
    AB_mfi = AB
    IPIV_mfi = 0
    call mfi_dgbtf2(AB_mfi, ipiv=IPIV_mfi, m=M, kl=KL, ku=KU, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(AB_mfi - AB_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(IPIV_mfi == IPIV_rf), "different results for mfi_dgbtf2")

    ! Defaults (kl=(ldab-1)/3, ku=ldab-2kl-1, m=n)
    AB_mfi = AB
    call mfi_dgbtf2(AB_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(AB_mfi - AB_rf) < sqrt(epsilon(1.0_wp))), &
                "default arguments differ for mfi_dgbtf2")

    ! Generic entry point
    AB_mfi = AB
    call mfi_gbtf2(AB_mfi, kl=KL, ku=KU, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(AB_mfi - AB_rf) < sqrt(epsilon(1.0_wp))), &
                "generic results differ for mfi_gbtf2")

    ! Rectangular case m < n
    block
        real(REAL64) :: A2(LDAB,N), A2_rf(LDAB,N)
        integer :: IP2(3), IP2_rf(3), info2
        A2 = AB
        A2_rf = A2
        call dgbtf2(3, N, KL, KU, A2_rf, LDAB, IP2_rf, info_rf)
        call assert(info_rf == 0, "f77 dgbtf2 failed (m<n)")
        call mfi_dgbtf2(A2, ipiv=IP2, m=3, kl=KL, ku=KU, info=info2)
        call assert(info2 == info_rf .and. &
                    all(abs(A2 - A2_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(IP2 == IP2_rf), "m<n results differ for mfi_dgbtf2")
    end block

    ! Wider lower bandwidth (kl=2, ku=1) so kl and ku cannot be swapped
    block
        integer, parameter :: KL2 = 2, KU2 = 1, LD2 = 2*KL2+KU2+1, N2 = 6
        real(REAL64) :: A3(LD2,N2), A3_rf(LD2,N2)
        integer :: IP3(N2), IP3_rf(N2), info3
        A3 = 0.0_wp
        A3(KL2+KU2+1,:) = 4.0_wp
        A3(KL2+KU2,2:N2) = -1.0_wp
        A3(KL2+KU2+2,1:N2-1) = -2.0_wp
        A3(KL2+KU2+3,1:N2-2) = -3.0_wp
        A3_rf = A3
        call dgbtf2(N2, N2, KL2, KU2, A3_rf, LD2, IP3_rf, info_rf)
        call assert(info_rf == 0, "f77 dgbtf2 failed (kl=2)")
        call mfi_dgbtf2(A3, ipiv=IP3, kl=KL2, ku=KU2, info=info3)
        call assert(info3 == info_rf .and. &
                    all(abs(A3 - A3_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(IP3 == IP3_rf), "kl=2 results differ for mfi_dgbtf2")
    end block

    ! Singular band reports info > 0 (same as the reference)
    block
        real(REAL64) :: A4(LDAB,N), A4_rf(LDAB,N)
        integer :: IP4(N), IP4_rf(N), info4
        A4 = 0.0_wp
        A4_rf = A4
        call dgbtf2(N, N, KL, KU, A4_rf, LDAB, IP4_rf, info_rf)
        call mfi_dgbtf2(A4, ipiv=IP4, kl=KL, ku=KU, info=info4)
        call assert(info4 == info_rf .and. info4 > 0, &
                    "singular band not reported by mfi_dgbtf2")
    end block

    ! Error paths
    block
        real(REAL64) :: A0(1,0), A_bad(0,2)
        integer :: info0
        call mfi_dgbtf2(A0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_dgbtf2")
        call mfi_dgbtf2(A0, m=-1, info=info0)
        call assert(info0 == -1001, "negative m not rejected for n=0 by mfi_dgbtf2")
        call mfi_dgbtf2(A_bad, info=info0)
        call assert(info0 == -1001, "empty band not rejected by mfi_dgbtf2")
        AB_mfi = AB
        call mfi_dgbtf2(AB_mfi, kl=-1, info=info0)
        call assert(info0 == -1001, "negative kl not rejected by mfi_dgbtf2")
        call mfi_dgbtf2(AB_mfi, kl=2, ku=KU, info=info0)
        call assert(info0 == -1001, "oversized kl not rejected by mfi_dgbtf2")
        call mfi_dgbtf2(AB_mfi, ipiv=IPIV_rf(1:1), info=info0)
        call assert(info0 == -1001, "short ipiv not rejected by mfi_dgbtf2")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_cgbtf2_gpu
    use f77_lapack, only: cgbtf2, f77_gbtf2
    use mfi_blas
    use mfi_lapack, only: mfi_gbtf2, mfi_cgbtf2

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 5, N = 5, KL = 1, KU = 1, LDAB = 2*KL+KU+1
    complex(REAL32) :: AB(LDAB,N), AB_rf(LDAB,N), AB_mfi(LDAB,N)
    integer :: IPIV(M), IPIV_rf(M), IPIV_mfi(M), i
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Tridiagonal band matrix that forces row interchanges (|sub| > |diag|)
    AB = 0.0_wp
    AB(KL+KU+1,:) = 4.0_wp
    AB(KL+KU,2:N) = -2.0_wp
    AB(KL+KU+2,1:N-1) = -10.0_wp

    ! Test f77 interface
    AB_rf = AB
    call cgbtf2(M, N, KL, KU, AB_rf, LDAB, IPIV_rf, info_rf)
    call assert(info_rf == 0, "f77 cgbtf2 failed")
    call assert(any(IPIV_rf /= [(i, i=1,M)]), "reference did not pivot")

    ! Test mfi interface with explicit sizes
    AB_mfi = AB
    IPIV_mfi = 0
    call mfi_cgbtf2(AB_mfi, ipiv=IPIV_mfi, m=M, kl=KL, ku=KU, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(AB_mfi - AB_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(IPIV_mfi == IPIV_rf), "different results for mfi_cgbtf2")

    ! Defaults (kl=(ldab-1)/3, ku=ldab-2kl-1, m=n)
    AB_mfi = AB
    call mfi_cgbtf2(AB_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(AB_mfi - AB_rf) < sqrt(epsilon(1.0_wp))), &
                "default arguments differ for mfi_cgbtf2")

    ! Generic entry point
    AB_mfi = AB
    call mfi_gbtf2(AB_mfi, kl=KL, ku=KU, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(AB_mfi - AB_rf) < sqrt(epsilon(1.0_wp))), &
                "generic results differ for mfi_gbtf2")

    ! Rectangular case m < n
    block
        complex(REAL32) :: A2(LDAB,N), A2_rf(LDAB,N)
        integer :: IP2(3), IP2_rf(3), info2
        A2 = AB
        A2_rf = A2
        call cgbtf2(3, N, KL, KU, A2_rf, LDAB, IP2_rf, info_rf)
        call assert(info_rf == 0, "f77 cgbtf2 failed (m<n)")
        call mfi_cgbtf2(A2, ipiv=IP2, m=3, kl=KL, ku=KU, info=info2)
        call assert(info2 == info_rf .and. &
                    all(abs(A2 - A2_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(IP2 == IP2_rf), "m<n results differ for mfi_cgbtf2")
    end block

    ! Wider lower bandwidth (kl=2, ku=1) so kl and ku cannot be swapped
    block
        integer, parameter :: KL2 = 2, KU2 = 1, LD2 = 2*KL2+KU2+1, N2 = 6
        complex(REAL32) :: A3(LD2,N2), A3_rf(LD2,N2)
        integer :: IP3(N2), IP3_rf(N2), info3
        A3 = 0.0_wp
        A3(KL2+KU2+1,:) = 4.0_wp
        A3(KL2+KU2,2:N2) = -1.0_wp
        A3(KL2+KU2+2,1:N2-1) = -2.0_wp
        A3(KL2+KU2+3,1:N2-2) = -3.0_wp
        A3_rf = A3
        call cgbtf2(N2, N2, KL2, KU2, A3_rf, LD2, IP3_rf, info_rf)
        call assert(info_rf == 0, "f77 cgbtf2 failed (kl=2)")
        call mfi_cgbtf2(A3, ipiv=IP3, kl=KL2, ku=KU2, info=info3)
        call assert(info3 == info_rf .and. &
                    all(abs(A3 - A3_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(IP3 == IP3_rf), "kl=2 results differ for mfi_cgbtf2")
    end block

    ! Singular band reports info > 0 (same as the reference)
    block
        complex(REAL32) :: A4(LDAB,N), A4_rf(LDAB,N)
        integer :: IP4(N), IP4_rf(N), info4
        A4 = 0.0_wp
        A4_rf = A4
        call cgbtf2(N, N, KL, KU, A4_rf, LDAB, IP4_rf, info_rf)
        call mfi_cgbtf2(A4, ipiv=IP4, kl=KL, ku=KU, info=info4)
        call assert(info4 == info_rf .and. info4 > 0, &
                    "singular band not reported by mfi_cgbtf2")
    end block

    ! Error paths
    block
        complex(REAL32) :: A0(1,0), A_bad(0,2)
        integer :: info0
        call mfi_cgbtf2(A0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_cgbtf2")
        call mfi_cgbtf2(A0, m=-1, info=info0)
        call assert(info0 == -1001, "negative m not rejected for n=0 by mfi_cgbtf2")
        call mfi_cgbtf2(A_bad, info=info0)
        call assert(info0 == -1001, "empty band not rejected by mfi_cgbtf2")
        AB_mfi = AB
        call mfi_cgbtf2(AB_mfi, kl=-1, info=info0)
        call assert(info0 == -1001, "negative kl not rejected by mfi_cgbtf2")
        call mfi_cgbtf2(AB_mfi, kl=2, ku=KU, info=info0)
        call assert(info0 == -1001, "oversized kl not rejected by mfi_cgbtf2")
        call mfi_cgbtf2(AB_mfi, ipiv=IPIV_rf(1:1), info=info0)
        call assert(info0 == -1001, "short ipiv not rejected by mfi_cgbtf2")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zgbtf2_gpu
    use f77_lapack, only: zgbtf2, f77_gbtf2
    use mfi_blas
    use mfi_lapack, only: mfi_gbtf2, mfi_zgbtf2

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 5, N = 5, KL = 1, KU = 1, LDAB = 2*KL+KU+1
    complex(REAL64) :: AB(LDAB,N), AB_rf(LDAB,N), AB_mfi(LDAB,N)
    integer :: IPIV(M), IPIV_rf(M), IPIV_mfi(M), i
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Tridiagonal band matrix that forces row interchanges (|sub| > |diag|)
    AB = 0.0_wp
    AB(KL+KU+1,:) = 4.0_wp
    AB(KL+KU,2:N) = -2.0_wp
    AB(KL+KU+2,1:N-1) = -10.0_wp

    ! Test f77 interface
    AB_rf = AB
    call zgbtf2(M, N, KL, KU, AB_rf, LDAB, IPIV_rf, info_rf)
    call assert(info_rf == 0, "f77 zgbtf2 failed")
    call assert(any(IPIV_rf /= [(i, i=1,M)]), "reference did not pivot")

    ! Test mfi interface with explicit sizes
    AB_mfi = AB
    IPIV_mfi = 0
    call mfi_zgbtf2(AB_mfi, ipiv=IPIV_mfi, m=M, kl=KL, ku=KU, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(AB_mfi - AB_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(IPIV_mfi == IPIV_rf), "different results for mfi_zgbtf2")

    ! Defaults (kl=(ldab-1)/3, ku=ldab-2kl-1, m=n)
    AB_mfi = AB
    call mfi_zgbtf2(AB_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(AB_mfi - AB_rf) < sqrt(epsilon(1.0_wp))), &
                "default arguments differ for mfi_zgbtf2")

    ! Generic entry point
    AB_mfi = AB
    call mfi_gbtf2(AB_mfi, kl=KL, ku=KU, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(AB_mfi - AB_rf) < sqrt(epsilon(1.0_wp))), &
                "generic results differ for mfi_gbtf2")

    ! Rectangular case m < n
    block
        complex(REAL64) :: A2(LDAB,N), A2_rf(LDAB,N)
        integer :: IP2(3), IP2_rf(3), info2
        A2 = AB
        A2_rf = A2
        call zgbtf2(3, N, KL, KU, A2_rf, LDAB, IP2_rf, info_rf)
        call assert(info_rf == 0, "f77 zgbtf2 failed (m<n)")
        call mfi_zgbtf2(A2, ipiv=IP2, m=3, kl=KL, ku=KU, info=info2)
        call assert(info2 == info_rf .and. &
                    all(abs(A2 - A2_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(IP2 == IP2_rf), "m<n results differ for mfi_zgbtf2")
    end block

    ! Wider lower bandwidth (kl=2, ku=1) so kl and ku cannot be swapped
    block
        integer, parameter :: KL2 = 2, KU2 = 1, LD2 = 2*KL2+KU2+1, N2 = 6
        complex(REAL64) :: A3(LD2,N2), A3_rf(LD2,N2)
        integer :: IP3(N2), IP3_rf(N2), info3
        A3 = 0.0_wp
        A3(KL2+KU2+1,:) = 4.0_wp
        A3(KL2+KU2,2:N2) = -1.0_wp
        A3(KL2+KU2+2,1:N2-1) = -2.0_wp
        A3(KL2+KU2+3,1:N2-2) = -3.0_wp
        A3_rf = A3
        call zgbtf2(N2, N2, KL2, KU2, A3_rf, LD2, IP3_rf, info_rf)
        call assert(info_rf == 0, "f77 zgbtf2 failed (kl=2)")
        call mfi_zgbtf2(A3, ipiv=IP3, kl=KL2, ku=KU2, info=info3)
        call assert(info3 == info_rf .and. &
                    all(abs(A3 - A3_rf) < sqrt(epsilon(1.0_wp))) .and. &
                    all(IP3 == IP3_rf), "kl=2 results differ for mfi_zgbtf2")
    end block

    ! Singular band reports info > 0 (same as the reference)
    block
        complex(REAL64) :: A4(LDAB,N), A4_rf(LDAB,N)
        integer :: IP4(N), IP4_rf(N), info4
        A4 = 0.0_wp
        A4_rf = A4
        call zgbtf2(N, N, KL, KU, A4_rf, LDAB, IP4_rf, info_rf)
        call mfi_zgbtf2(A4, ipiv=IP4, kl=KL, ku=KU, info=info4)
        call assert(info4 == info_rf .and. info4 > 0, &
                    "singular band not reported by mfi_zgbtf2")
    end block

    ! Error paths
    block
        complex(REAL64) :: A0(1,0), A_bad(0,2)
        integer :: info0
        call mfi_zgbtf2(A0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_zgbtf2")
        call mfi_zgbtf2(A0, m=-1, info=info0)
        call assert(info0 == -1001, "negative m not rejected for n=0 by mfi_zgbtf2")
        call mfi_zgbtf2(A_bad, info=info0)
        call assert(info0 == -1001, "empty band not rejected by mfi_zgbtf2")
        AB_mfi = AB
        call mfi_zgbtf2(AB_mfi, kl=-1, info=info0)
        call assert(info0 == -1001, "negative kl not rejected by mfi_zgbtf2")
        call mfi_zgbtf2(AB_mfi, kl=2, ku=KU, info=info0)
        call assert(info0 == -1001, "oversized kl not rejected by mfi_zgbtf2")
        call mfi_zgbtf2(AB_mfi, ipiv=IPIV_rf(1:1), info=info0)
        call assert(info0 == -1001, "short ipiv not rejected by mfi_zgbtf2")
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


