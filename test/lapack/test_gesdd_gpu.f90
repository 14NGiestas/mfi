  program test_gesdd_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sgesdd, dgesdd, cgesdd, zgesdd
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
 call test_sgesdd_gpu 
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
        "testing [31ms[0m mfi_gesdd ([32mGPU[0m) against [31msgesdd[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dgesdd_gpu 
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
        "testing [32md[0m mfi_gesdd ([32mGPU[0m) against [32mdgesdd[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cgesdd_gpu 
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
        "testing [34mc[0m mfi_gesdd ([32mGPU[0m) against [34mcgesdd[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zgesdd_gpu 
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
        "testing [33mz[0m mfi_gesdd ([32mGPU[0m) against [33mzgesdd[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sgesdd_gpu
    use f77_lapack, only: sgesdd, f77_gesdd
    use mfi_blas
    use mfi_lapack, only: mfi_gesdd, mfi_sgesdd

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 4, N = 2, K = min(M,N)
    real(REAL32) :: A(M,N), A_in(M,N)
    real(REAL32) :: S(K), S_rf(K), S_mfi(K)
    real(REAL32) :: U(M,K), U_rf(M,K), VT(K,N), VT_rf(K,N)
    real(REAL32), allocatable :: work(:)
    integer, allocatable :: iwork(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    A = reshape([1.0_wp, 3.0_wp, 5.0_wp, 7.0_wp, &
                 2.0_wp, 4.0_wp, 6.0_wp, 8.0_wp], [M,N])

    ! Test f77 interface (jobz='S') - workspace query and actual call
    A_in = A
    allocate(iwork(8*K))
    allocate(work(1))
    lwork = -1
    call sgesdd('S', M, N, A_in, M, S, U_rf, M, VT_rf, K, work, lwork, iwork, info)
    call assert(info == 0, "workspace query failed for sgesdd")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    call sgesdd('S', M, N, A_in, M, S, U_rf, M, VT_rf, K, work, lwork, iwork, info)
    info_rf = info
    deallocate(work)
    call assert(info_rf == 0, "f77 sgesdd failed")
    S_rf = S

    ! Test mfi interface (jobz='N', singular values only)
    A_in = A
    S_mfi = 0.0_wp
    call mfi_sgesdd(A_in, S_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(S_mfi - S_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_sgesdd (jobz='N')")

    ! Test mfi interface (jobz='S', with U and VT)
    A_in = A
    S_mfi = 0.0_wp
    U = 0.0_wp
    VT = 0.0_wp
    call mfi_gesdd(A_in, S_mfi, jobz='S', u=U, vt=VT, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(S_mfi - S_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_gesdd (jobz='S')")
    ! Singular vectors are only unique up to signs, so check the reconstruction
    call assert(all(abs(matmul(U * spread(S_mfi, 1, M), VT) - A) &
        < sqrt(epsilon(1.0_wp)) * maxval(abs(A))), &
        "SVD reconstruction failed for mfi_gesdd")

    ! Test mfi interface with an undersized U (must be rejected)
    block
        real(REAL32) :: U_bad(1,1)
        U_bad = 0.0_wp
        A_in = A
        call mfi_sgesdd(A_in, S_mfi, jobz='S', u=U_bad, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "undersized u not rejected by mfi_sgesdd")
    end block

    ! jobz='A': full U and VT
    block
        real(REAL32) :: U_A(M,M), VT_A(N,N)
        A_in = A
        S_mfi = 0.0_wp
        call mfi_gesdd(A_in, S_mfi, jobz='A', u=U_A, vt=VT_A, info=info_mfi)
        call assert(info_mfi == 0 .and. all(abs(S_mfi - S_rf) < sqrt(epsilon(1.0_wp))), &
            "jobz='A' results differ for mfi_gesdd")
        call assert(all(abs(matmul(U_A(:,1:K) * spread(S_mfi, 1, M), VT_A(1:K,:)) - A) &
            < sqrt(epsilon(1.0_wp)) * maxval(abs(A))), "SVD reconstruction failed for jobz='A'")
    end block

    ! jobz='O' with M >= N: VT is returned, U overwrites A
    block
        real(REAL32) :: VT_O(N,N)
        A_in = A
        S_mfi = 0.0_wp
        VT_O = 0.0_wp
        call mfi_sgesdd(A_in, S_mfi, vt=VT_O, jobz='O', info=info_mfi)
        call assert(info_mfi == 0 .and. all(abs(S_mfi - S_rf) < sqrt(epsilon(1.0_wp))), &
            "jobz='O' results differ for mfi_sgesdd")
        call assert(all(abs(matmul(A_in(:,1:K) * spread(S_mfi, 1, M), VT_O) - A) &
            < sqrt(epsilon(1.0_wp)) * maxval(abs(A))), "SVD reconstruction failed for jobz='O'")
    end block

    ! jobz='O' with M < N: U is returned, VT overwrites A
    block
        integer, parameter :: M2 = N, N2 = M, K2 = min(M2,N2)
        real(REAL32) :: AT(M2,N2), AT_in(M2,N2), U_O(M2,M2)
        real(REAL32) :: S2(K2)
        AT = transpose(A)
        AT_in = AT
        S2 = 0.0_wp
        U_O = 0.0_wp
        call mfi_sgesdd(AT_in, S2, jobz='O', u=U_O, info=info_mfi)
        call assert(info_mfi == 0, "jobz='O' (M<N) failed for mfi_sgesdd")
        call assert(all(abs(matmul(U_O * spread(S2, 1, M2), AT_in(1:K2,:)) - AT) &
            < sqrt(epsilon(1.0_wp)) * maxval(abs(AT))), "SVD reconstruction failed for jobz='O' (M<N)")
    end block

    ! Required outputs must not be silently stubbed
    block
        A_in = A
        call mfi_sgesdd(A_in, S_mfi, jobz='A', info=info_mfi)
        call assert(info_mfi == -1001, "jobz='A' without u/vt not rejected by mfi_sgesdd")
        A_in = A
        call mfi_sgesdd(A_in, S_mfi, jobz='O', info=info_mfi)
        call assert(info_mfi == -1001, "jobz='O' without vt not rejected by mfi_sgesdd")
    end block

    ! short S and undersized VT must be rejected
    block
        real(REAL32) :: S_short(1)
        real(REAL32) :: VT_bad(1,1)
        S_short = 0.0_wp
        A_in = A
        call mfi_sgesdd(A_in, S_short, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "short s not rejected by mfi_sgesdd")
        VT_bad = 0.0_wp
        A_in = A
        call mfi_sgesdd(A_in, S_mfi, jobz='S', u=U, vt=VT_bad, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "undersized vt not rejected by mfi_sgesdd")
    end block

    deallocate(iwork)

    call mfi_force_cpu()
end subroutine
subroutine test_dgesdd_gpu
    use f77_lapack, only: dgesdd, f77_gesdd
    use mfi_blas
    use mfi_lapack, only: mfi_gesdd, mfi_dgesdd

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 4, N = 2, K = min(M,N)
    real(REAL64) :: A(M,N), A_in(M,N)
    real(REAL64) :: S(K), S_rf(K), S_mfi(K)
    real(REAL64) :: U(M,K), U_rf(M,K), VT(K,N), VT_rf(K,N)
    real(REAL64), allocatable :: work(:)
    integer, allocatable :: iwork(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    A = reshape([1.0_wp, 3.0_wp, 5.0_wp, 7.0_wp, &
                 2.0_wp, 4.0_wp, 6.0_wp, 8.0_wp], [M,N])

    ! Test f77 interface (jobz='S') - workspace query and actual call
    A_in = A
    allocate(iwork(8*K))
    allocate(work(1))
    lwork = -1
    call dgesdd('S', M, N, A_in, M, S, U_rf, M, VT_rf, K, work, lwork, iwork, info)
    call assert(info == 0, "workspace query failed for dgesdd")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    call dgesdd('S', M, N, A_in, M, S, U_rf, M, VT_rf, K, work, lwork, iwork, info)
    info_rf = info
    deallocate(work)
    call assert(info_rf == 0, "f77 dgesdd failed")
    S_rf = S

    ! Test mfi interface (jobz='N', singular values only)
    A_in = A
    S_mfi = 0.0_wp
    call mfi_dgesdd(A_in, S_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(S_mfi - S_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dgesdd (jobz='N')")

    ! Test mfi interface (jobz='S', with U and VT)
    A_in = A
    S_mfi = 0.0_wp
    U = 0.0_wp
    VT = 0.0_wp
    call mfi_gesdd(A_in, S_mfi, jobz='S', u=U, vt=VT, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(S_mfi - S_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_gesdd (jobz='S')")
    ! Singular vectors are only unique up to signs, so check the reconstruction
    call assert(all(abs(matmul(U * spread(S_mfi, 1, M), VT) - A) &
        < sqrt(epsilon(1.0_wp)) * maxval(abs(A))), &
        "SVD reconstruction failed for mfi_gesdd")

    ! Test mfi interface with an undersized U (must be rejected)
    block
        real(REAL64) :: U_bad(1,1)
        U_bad = 0.0_wp
        A_in = A
        call mfi_dgesdd(A_in, S_mfi, jobz='S', u=U_bad, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "undersized u not rejected by mfi_dgesdd")
    end block

    ! jobz='A': full U and VT
    block
        real(REAL64) :: U_A(M,M), VT_A(N,N)
        A_in = A
        S_mfi = 0.0_wp
        call mfi_gesdd(A_in, S_mfi, jobz='A', u=U_A, vt=VT_A, info=info_mfi)
        call assert(info_mfi == 0 .and. all(abs(S_mfi - S_rf) < sqrt(epsilon(1.0_wp))), &
            "jobz='A' results differ for mfi_gesdd")
        call assert(all(abs(matmul(U_A(:,1:K) * spread(S_mfi, 1, M), VT_A(1:K,:)) - A) &
            < sqrt(epsilon(1.0_wp)) * maxval(abs(A))), "SVD reconstruction failed for jobz='A'")
    end block

    ! jobz='O' with M >= N: VT is returned, U overwrites A
    block
        real(REAL64) :: VT_O(N,N)
        A_in = A
        S_mfi = 0.0_wp
        VT_O = 0.0_wp
        call mfi_dgesdd(A_in, S_mfi, vt=VT_O, jobz='O', info=info_mfi)
        call assert(info_mfi == 0 .and. all(abs(S_mfi - S_rf) < sqrt(epsilon(1.0_wp))), &
            "jobz='O' results differ for mfi_dgesdd")
        call assert(all(abs(matmul(A_in(:,1:K) * spread(S_mfi, 1, M), VT_O) - A) &
            < sqrt(epsilon(1.0_wp)) * maxval(abs(A))), "SVD reconstruction failed for jobz='O'")
    end block

    ! jobz='O' with M < N: U is returned, VT overwrites A
    block
        integer, parameter :: M2 = N, N2 = M, K2 = min(M2,N2)
        real(REAL64) :: AT(M2,N2), AT_in(M2,N2), U_O(M2,M2)
        real(REAL64) :: S2(K2)
        AT = transpose(A)
        AT_in = AT
        S2 = 0.0_wp
        U_O = 0.0_wp
        call mfi_dgesdd(AT_in, S2, jobz='O', u=U_O, info=info_mfi)
        call assert(info_mfi == 0, "jobz='O' (M<N) failed for mfi_dgesdd")
        call assert(all(abs(matmul(U_O * spread(S2, 1, M2), AT_in(1:K2,:)) - AT) &
            < sqrt(epsilon(1.0_wp)) * maxval(abs(AT))), "SVD reconstruction failed for jobz='O' (M<N)")
    end block

    ! Required outputs must not be silently stubbed
    block
        A_in = A
        call mfi_dgesdd(A_in, S_mfi, jobz='A', info=info_mfi)
        call assert(info_mfi == -1001, "jobz='A' without u/vt not rejected by mfi_dgesdd")
        A_in = A
        call mfi_dgesdd(A_in, S_mfi, jobz='O', info=info_mfi)
        call assert(info_mfi == -1001, "jobz='O' without vt not rejected by mfi_dgesdd")
    end block

    ! short S and undersized VT must be rejected
    block
        real(REAL64) :: S_short(1)
        real(REAL64) :: VT_bad(1,1)
        S_short = 0.0_wp
        A_in = A
        call mfi_dgesdd(A_in, S_short, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "short s not rejected by mfi_dgesdd")
        VT_bad = 0.0_wp
        A_in = A
        call mfi_dgesdd(A_in, S_mfi, jobz='S', u=U, vt=VT_bad, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "undersized vt not rejected by mfi_dgesdd")
    end block

    deallocate(iwork)

    call mfi_force_cpu()
end subroutine
subroutine test_cgesdd_gpu
    use f77_lapack, only: cgesdd, f77_gesdd
    use mfi_blas
    use mfi_lapack, only: mfi_gesdd, mfi_cgesdd

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 4, N = 2, K = min(M,N)
    complex(REAL32) :: A(M,N), A_in(M,N)
    real(REAL32) :: S(K), S_rf(K), S_mfi(K)
    complex(REAL32) :: U(M,K), U_rf(M,K), VT(K,N), VT_rf(K,N)
    real(REAL32), allocatable :: rwork(:)
    complex(REAL32), allocatable :: work(:)
    integer, allocatable :: iwork(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    A = reshape([1.0_wp, 3.0_wp, 5.0_wp, 7.0_wp, &
                 2.0_wp, 4.0_wp, 6.0_wp, 8.0_wp], [M,N])

    ! Test f77 interface (jobz='S') - workspace query and actual call
    A_in = A
    allocate(iwork(8*K))
    allocate(rwork(5*K*K+7*K))
    allocate(work(1))
    lwork = -1
    call cgesdd('S', M, N, A_in, M, S, U_rf, M, VT_rf, K, work, lwork, rwork, iwork, info)
    call assert(info == 0, "workspace query failed for cgesdd")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    call cgesdd('S', M, N, A_in, M, S, U_rf, M, VT_rf, K, work, lwork, rwork, iwork, info)
    info_rf = info
    deallocate(work)
    call assert(info_rf == 0, "f77 cgesdd failed")
    S_rf = S

    ! Test mfi interface (jobz='N', singular values only)
    A_in = A
    S_mfi = 0.0_wp
    call mfi_cgesdd(A_in, S_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(S_mfi - S_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_cgesdd (jobz='N')")

    ! Test mfi interface (jobz='S', with U and VT)
    A_in = A
    S_mfi = 0.0_wp
    U = 0.0_wp
    VT = 0.0_wp
    call mfi_gesdd(A_in, S_mfi, jobz='S', u=U, vt=VT, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(S_mfi - S_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_gesdd (jobz='S')")
    ! Singular vectors are only unique up to signs, so check the reconstruction
    call assert(all(abs(matmul(U * spread(S_mfi, 1, M), VT) - A) &
        < sqrt(epsilon(1.0_wp)) * maxval(abs(A))), &
        "SVD reconstruction failed for mfi_gesdd")

    ! Test mfi interface with an undersized U (must be rejected)
    block
        complex(REAL32) :: U_bad(1,1)
        U_bad = 0.0_wp
        A_in = A
        call mfi_cgesdd(A_in, S_mfi, jobz='S', u=U_bad, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "undersized u not rejected by mfi_cgesdd")
    end block

    ! jobz='A': full U and VT
    block
        complex(REAL32) :: U_A(M,M), VT_A(N,N)
        A_in = A
        S_mfi = 0.0_wp
        call mfi_gesdd(A_in, S_mfi, jobz='A', u=U_A, vt=VT_A, info=info_mfi)
        call assert(info_mfi == 0 .and. all(abs(S_mfi - S_rf) < sqrt(epsilon(1.0_wp))), &
            "jobz='A' results differ for mfi_gesdd")
        call assert(all(abs(matmul(U_A(:,1:K) * spread(S_mfi, 1, M), VT_A(1:K,:)) - A) &
            < sqrt(epsilon(1.0_wp)) * maxval(abs(A))), "SVD reconstruction failed for jobz='A'")
    end block

    ! jobz='O' with M >= N: VT is returned, U overwrites A
    block
        complex(REAL32) :: VT_O(N,N)
        A_in = A
        S_mfi = 0.0_wp
        VT_O = 0.0_wp
        call mfi_cgesdd(A_in, S_mfi, vt=VT_O, jobz='O', info=info_mfi)
        call assert(info_mfi == 0 .and. all(abs(S_mfi - S_rf) < sqrt(epsilon(1.0_wp))), &
            "jobz='O' results differ for mfi_cgesdd")
        call assert(all(abs(matmul(A_in(:,1:K) * spread(S_mfi, 1, M), VT_O) - A) &
            < sqrt(epsilon(1.0_wp)) * maxval(abs(A))), "SVD reconstruction failed for jobz='O'")
    end block

    ! jobz='O' with M < N: U is returned, VT overwrites A
    block
        integer, parameter :: M2 = N, N2 = M, K2 = min(M2,N2)
        complex(REAL32) :: AT(M2,N2), AT_in(M2,N2), U_O(M2,M2)
        real(REAL32) :: S2(K2)
        AT = transpose(A)
        AT_in = AT
        S2 = 0.0_wp
        U_O = 0.0_wp
        call mfi_cgesdd(AT_in, S2, jobz='O', u=U_O, info=info_mfi)
        call assert(info_mfi == 0, "jobz='O' (M<N) failed for mfi_cgesdd")
        call assert(all(abs(matmul(U_O * spread(S2, 1, M2), AT_in(1:K2,:)) - AT) &
            < sqrt(epsilon(1.0_wp)) * maxval(abs(AT))), "SVD reconstruction failed for jobz='O' (M<N)")
    end block

    ! Required outputs must not be silently stubbed
    block
        A_in = A
        call mfi_cgesdd(A_in, S_mfi, jobz='A', info=info_mfi)
        call assert(info_mfi == -1001, "jobz='A' without u/vt not rejected by mfi_cgesdd")
        A_in = A
        call mfi_cgesdd(A_in, S_mfi, jobz='O', info=info_mfi)
        call assert(info_mfi == -1001, "jobz='O' without vt not rejected by mfi_cgesdd")
    end block

    ! short S and undersized VT must be rejected
    block
        real(REAL32) :: S_short(1)
        complex(REAL32) :: VT_bad(1,1)
        S_short = 0.0_wp
        A_in = A
        call mfi_cgesdd(A_in, S_short, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "short s not rejected by mfi_cgesdd")
        VT_bad = 0.0_wp
        A_in = A
        call mfi_cgesdd(A_in, S_mfi, jobz='S', u=U, vt=VT_bad, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "undersized vt not rejected by mfi_cgesdd")
    end block

    deallocate(iwork)
    deallocate(rwork)

    call mfi_force_cpu()
end subroutine
subroutine test_zgesdd_gpu
    use f77_lapack, only: zgesdd, f77_gesdd
    use mfi_blas
    use mfi_lapack, only: mfi_gesdd, mfi_zgesdd

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 4, N = 2, K = min(M,N)
    complex(REAL64) :: A(M,N), A_in(M,N)
    real(REAL64) :: S(K), S_rf(K), S_mfi(K)
    complex(REAL64) :: U(M,K), U_rf(M,K), VT(K,N), VT_rf(K,N)
    real(REAL64), allocatable :: rwork(:)
    complex(REAL64), allocatable :: work(:)
    integer, allocatable :: iwork(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    A = reshape([1.0_wp, 3.0_wp, 5.0_wp, 7.0_wp, &
                 2.0_wp, 4.0_wp, 6.0_wp, 8.0_wp], [M,N])

    ! Test f77 interface (jobz='S') - workspace query and actual call
    A_in = A
    allocate(iwork(8*K))
    allocate(rwork(5*K*K+7*K))
    allocate(work(1))
    lwork = -1
    call zgesdd('S', M, N, A_in, M, S, U_rf, M, VT_rf, K, work, lwork, rwork, iwork, info)
    call assert(info == 0, "workspace query failed for zgesdd")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    call zgesdd('S', M, N, A_in, M, S, U_rf, M, VT_rf, K, work, lwork, rwork, iwork, info)
    info_rf = info
    deallocate(work)
    call assert(info_rf == 0, "f77 zgesdd failed")
    S_rf = S

    ! Test mfi interface (jobz='N', singular values only)
    A_in = A
    S_mfi = 0.0_wp
    call mfi_zgesdd(A_in, S_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(S_mfi - S_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_zgesdd (jobz='N')")

    ! Test mfi interface (jobz='S', with U and VT)
    A_in = A
    S_mfi = 0.0_wp
    U = 0.0_wp
    VT = 0.0_wp
    call mfi_gesdd(A_in, S_mfi, jobz='S', u=U, vt=VT, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(S_mfi - S_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_gesdd (jobz='S')")
    ! Singular vectors are only unique up to signs, so check the reconstruction
    call assert(all(abs(matmul(U * spread(S_mfi, 1, M), VT) - A) &
        < sqrt(epsilon(1.0_wp)) * maxval(abs(A))), &
        "SVD reconstruction failed for mfi_gesdd")

    ! Test mfi interface with an undersized U (must be rejected)
    block
        complex(REAL64) :: U_bad(1,1)
        U_bad = 0.0_wp
        A_in = A
        call mfi_zgesdd(A_in, S_mfi, jobz='S', u=U_bad, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "undersized u not rejected by mfi_zgesdd")
    end block

    ! jobz='A': full U and VT
    block
        complex(REAL64) :: U_A(M,M), VT_A(N,N)
        A_in = A
        S_mfi = 0.0_wp
        call mfi_gesdd(A_in, S_mfi, jobz='A', u=U_A, vt=VT_A, info=info_mfi)
        call assert(info_mfi == 0 .and. all(abs(S_mfi - S_rf) < sqrt(epsilon(1.0_wp))), &
            "jobz='A' results differ for mfi_gesdd")
        call assert(all(abs(matmul(U_A(:,1:K) * spread(S_mfi, 1, M), VT_A(1:K,:)) - A) &
            < sqrt(epsilon(1.0_wp)) * maxval(abs(A))), "SVD reconstruction failed for jobz='A'")
    end block

    ! jobz='O' with M >= N: VT is returned, U overwrites A
    block
        complex(REAL64) :: VT_O(N,N)
        A_in = A
        S_mfi = 0.0_wp
        VT_O = 0.0_wp
        call mfi_zgesdd(A_in, S_mfi, vt=VT_O, jobz='O', info=info_mfi)
        call assert(info_mfi == 0 .and. all(abs(S_mfi - S_rf) < sqrt(epsilon(1.0_wp))), &
            "jobz='O' results differ for mfi_zgesdd")
        call assert(all(abs(matmul(A_in(:,1:K) * spread(S_mfi, 1, M), VT_O) - A) &
            < sqrt(epsilon(1.0_wp)) * maxval(abs(A))), "SVD reconstruction failed for jobz='O'")
    end block

    ! jobz='O' with M < N: U is returned, VT overwrites A
    block
        integer, parameter :: M2 = N, N2 = M, K2 = min(M2,N2)
        complex(REAL64) :: AT(M2,N2), AT_in(M2,N2), U_O(M2,M2)
        real(REAL64) :: S2(K2)
        AT = transpose(A)
        AT_in = AT
        S2 = 0.0_wp
        U_O = 0.0_wp
        call mfi_zgesdd(AT_in, S2, jobz='O', u=U_O, info=info_mfi)
        call assert(info_mfi == 0, "jobz='O' (M<N) failed for mfi_zgesdd")
        call assert(all(abs(matmul(U_O * spread(S2, 1, M2), AT_in(1:K2,:)) - AT) &
            < sqrt(epsilon(1.0_wp)) * maxval(abs(AT))), "SVD reconstruction failed for jobz='O' (M<N)")
    end block

    ! Required outputs must not be silently stubbed
    block
        A_in = A
        call mfi_zgesdd(A_in, S_mfi, jobz='A', info=info_mfi)
        call assert(info_mfi == -1001, "jobz='A' without u/vt not rejected by mfi_zgesdd")
        A_in = A
        call mfi_zgesdd(A_in, S_mfi, jobz='O', info=info_mfi)
        call assert(info_mfi == -1001, "jobz='O' without vt not rejected by mfi_zgesdd")
    end block

    ! short S and undersized VT must be rejected
    block
        real(REAL64) :: S_short(1)
        complex(REAL64) :: VT_bad(1,1)
        S_short = 0.0_wp
        A_in = A
        call mfi_zgesdd(A_in, S_short, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "short s not rejected by mfi_zgesdd")
        VT_bad = 0.0_wp
        A_in = A
        call mfi_zgesdd(A_in, S_mfi, jobz='S', u=U, vt=VT_bad, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_in == A), &
            "undersized vt not rejected by mfi_zgesdd")
    end block

    deallocate(iwork)
    deallocate(rwork)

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


