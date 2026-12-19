  program test_gbbrd_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sgbbrd, dgbbrd, cgbbrd, zgbbrd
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
 call test_sgbbrd_gpu 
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
        "testing [31ms[0m mfi_gbbrd ([32mGPU[0m) against [31msgbbrd[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dgbbrd_gpu 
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
        "testing [32md[0m mfi_gbbrd ([32mGPU[0m) against [32mdgbbrd[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cgbbrd_gpu 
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
        "testing [34mc[0m mfi_gbbrd ([32mGPU[0m) against [34mcgbbrd[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zgbbrd_gpu 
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
        "testing [33mz[0m mfi_gbbrd ([32mGPU[0m) against [33mzgbbrd[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sgbbrd_gpu
    use f77_lapack, only: sgbbrd
    use mfi_blas
    use mfi_lapack, only: mfi_gbbrd

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 5, N = 4, KL = 2, KU = 1, LDAB = KL+KU+1, NCC = 2
    integer, parameter :: MINMN = min(M,N)
    real(REAL32) :: A(M,N), AB(LDAB,N), AB_in(LDAB,N), AB_rf(LDAB,N)
    real(REAL32) :: D(MINMN), D_rf(MINMN), E(MINMN-1), E_rf(MINMN-1)
    real(REAL32) :: Q(M,M), Q_rf(M,M), PT(N,N), PT_rf(N,N)
    real(REAL32) :: C(M,NCC), C_rf(M,NCC)
    real(REAL32) :: work_rf(2*max(M,N))
    real(REAL32) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Dense band matrix with kl /= ku, packed into LAPACK band storage
    A = 0.0_wp
    do j = 1, N
        A(j,j) = real(j, wp) + 1.0_wp
        if (j < N) A(j,j+1) = 0.5_wp * real(j, wp)
        if (j < M) A(j+1,j) = -0.25_wp * real(j, wp)
    end do
    A(3,1) = 0.75_wp
    AB = 0.0_wp
    do j = 1, N
        do i = max(1,j-KU), min(M,j+KL)
            AB(KU+1+i-j, j) = A(i,j)
        end do
    end do
    do j = 1, NCC
        do i = 1, M
            C(i,j) = real(i - j, wp) + 0.5_wp
        end do
    end do

    ! Reference: form Q and P^T and apply them to C
    AB_in = AB
    Q_rf = 0.0_wp
    PT_rf = 0.0_wp
    C_rf = C
    call sgbbrd('B', M, N, NCC, KL, KU, AB_in, LDAB, D_rf, E_rf, Q_rf, M, PT_rf, N, &
                 C_rf, M, work_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 sgbbrd failed")
    AB_rf = AB_in

    ! mfi: same call
    AB_in = AB
    D = 0.0_wp
    E = 0.0_wp
    Q = 0.0_wp
    PT = 0.0_wp
    C = 0.0_wp
    do j = 1, NCC
        do i = 1, M
            C(i,j) = real(i - j, wp) + 0.5_wp
        end do
    end do
    call mfi_gbbrd(AB_in, D, E, m=M, kl=KL, ku=KU, c=C, q=Q, pt=PT, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(D - D_rf) <= tol * max(1.0_wp, maxval(abs(D_rf)))) .and. &
        all(abs(E - E_rf) <= tol * max(1.0_wp, maxval(abs(E_rf)))) .and. &
        all(abs(C - C_rf) <= tol * max(1.0_wp, maxval(abs(C_rf)))) .and. &
        all(abs(Q - Q_rf) <= tol * max(1.0_wp, maxval(abs(Q_rf)))) .and. &
        all(abs(PT - PT_rf) <= tol * max(1.0_wp, maxval(abs(PT_rf)))) .and. &
        all(abs(AB_in - AB_rf) <= tol * max(1.0_wp, maxval(abs(AB_rf)))), &
        "different results for mfi_gbbrd")

    ! mfi: bidiagonalization only (no Q, P^T or C)
    AB_in = AB
    D = 0.0_wp
    E = 0.0_wp
    call mfi_gbbrd(AB_in, D, E, m=M, kl=KL, ku=KU, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(D - D_rf) <= tol * max(1.0_wp, maxval(abs(D_rf)))) .and. &
        all(abs(E - E_rf) <= tol * max(1.0_wp, maxval(abs(E_rf)))), &
        "different results for mfi_gbbrd (bidiagonal only)")

    ! Error paths
    AB_in = AB
    call mfi_gbbrd(AB_in, D(1:MINMN-1), E, info=info_mfi)
    call assert(info_mfi == -1001, "short d not rejected by mfi_gbbrd")

    call mfi_gbbrd(AB_in, D, E(1:MINMN-2), info=info_mfi)
    call assert(info_mfi == -1001, "short e not rejected by mfi_gbbrd")

    call mfi_gbbrd(AB_in, D, E, m=M, q=Q(1:M-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short q not rejected by mfi_gbbrd")

    call mfi_gbbrd(AB_in, D, E, m=M, pt=PT(1:N-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short pt not rejected by mfi_gbbrd")

    call mfi_gbbrd(AB_in, D, E, m=M, c=C(1:M-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short c not rejected by mfi_gbbrd")

    call mfi_gbbrd(AB_in(1:0,:), D, E, info=info_mfi)
    call assert(info_mfi == -1001, "empty band array not rejected by mfi_gbbrd")

    call mfi_gbbrd(AB(1:LDAB,1:0), D(1:0), E(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_gbbrd")

    call mfi_gbbrd(AB, D, E, m=-1, info=info_mfi)
    call assert(info_mfi == -1001, "negative m not rejected by mfi_gbbrd")
    call mfi_gbbrd(AB, D, E, kl=-1, info=info_mfi)
    call assert(info_mfi == -1001, "negative kl not rejected by mfi_gbbrd")
    call mfi_gbbrd(AB, D, E, ku=-1, info=info_mfi)
    call assert(info_mfi == -1001, "negative ku not rejected by mfi_gbbrd")

    call mfi_force_cpu()
end subroutine
subroutine test_dgbbrd_gpu
    use f77_lapack, only: dgbbrd
    use mfi_blas
    use mfi_lapack, only: mfi_gbbrd

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 5, N = 4, KL = 2, KU = 1, LDAB = KL+KU+1, NCC = 2
    integer, parameter :: MINMN = min(M,N)
    real(REAL64) :: A(M,N), AB(LDAB,N), AB_in(LDAB,N), AB_rf(LDAB,N)
    real(REAL64) :: D(MINMN), D_rf(MINMN), E(MINMN-1), E_rf(MINMN-1)
    real(REAL64) :: Q(M,M), Q_rf(M,M), PT(N,N), PT_rf(N,N)
    real(REAL64) :: C(M,NCC), C_rf(M,NCC)
    real(REAL64) :: work_rf(2*max(M,N))
    real(REAL64) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Dense band matrix with kl /= ku, packed into LAPACK band storage
    A = 0.0_wp
    do j = 1, N
        A(j,j) = real(j, wp) + 1.0_wp
        if (j < N) A(j,j+1) = 0.5_wp * real(j, wp)
        if (j < M) A(j+1,j) = -0.25_wp * real(j, wp)
    end do
    A(3,1) = 0.75_wp
    AB = 0.0_wp
    do j = 1, N
        do i = max(1,j-KU), min(M,j+KL)
            AB(KU+1+i-j, j) = A(i,j)
        end do
    end do
    do j = 1, NCC
        do i = 1, M
            C(i,j) = real(i - j, wp) + 0.5_wp
        end do
    end do

    ! Reference: form Q and P^T and apply them to C
    AB_in = AB
    Q_rf = 0.0_wp
    PT_rf = 0.0_wp
    C_rf = C
    call dgbbrd('B', M, N, NCC, KL, KU, AB_in, LDAB, D_rf, E_rf, Q_rf, M, PT_rf, N, &
                 C_rf, M, work_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 dgbbrd failed")
    AB_rf = AB_in

    ! mfi: same call
    AB_in = AB
    D = 0.0_wp
    E = 0.0_wp
    Q = 0.0_wp
    PT = 0.0_wp
    C = 0.0_wp
    do j = 1, NCC
        do i = 1, M
            C(i,j) = real(i - j, wp) + 0.5_wp
        end do
    end do
    call mfi_gbbrd(AB_in, D, E, m=M, kl=KL, ku=KU, c=C, q=Q, pt=PT, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(D - D_rf) <= tol * max(1.0_wp, maxval(abs(D_rf)))) .and. &
        all(abs(E - E_rf) <= tol * max(1.0_wp, maxval(abs(E_rf)))) .and. &
        all(abs(C - C_rf) <= tol * max(1.0_wp, maxval(abs(C_rf)))) .and. &
        all(abs(Q - Q_rf) <= tol * max(1.0_wp, maxval(abs(Q_rf)))) .and. &
        all(abs(PT - PT_rf) <= tol * max(1.0_wp, maxval(abs(PT_rf)))) .and. &
        all(abs(AB_in - AB_rf) <= tol * max(1.0_wp, maxval(abs(AB_rf)))), &
        "different results for mfi_gbbrd")

    ! mfi: bidiagonalization only (no Q, P^T or C)
    AB_in = AB
    D = 0.0_wp
    E = 0.0_wp
    call mfi_gbbrd(AB_in, D, E, m=M, kl=KL, ku=KU, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(D - D_rf) <= tol * max(1.0_wp, maxval(abs(D_rf)))) .and. &
        all(abs(E - E_rf) <= tol * max(1.0_wp, maxval(abs(E_rf)))), &
        "different results for mfi_gbbrd (bidiagonal only)")

    ! Error paths
    AB_in = AB
    call mfi_gbbrd(AB_in, D(1:MINMN-1), E, info=info_mfi)
    call assert(info_mfi == -1001, "short d not rejected by mfi_gbbrd")

    call mfi_gbbrd(AB_in, D, E(1:MINMN-2), info=info_mfi)
    call assert(info_mfi == -1001, "short e not rejected by mfi_gbbrd")

    call mfi_gbbrd(AB_in, D, E, m=M, q=Q(1:M-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short q not rejected by mfi_gbbrd")

    call mfi_gbbrd(AB_in, D, E, m=M, pt=PT(1:N-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short pt not rejected by mfi_gbbrd")

    call mfi_gbbrd(AB_in, D, E, m=M, c=C(1:M-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short c not rejected by mfi_gbbrd")

    call mfi_gbbrd(AB_in(1:0,:), D, E, info=info_mfi)
    call assert(info_mfi == -1001, "empty band array not rejected by mfi_gbbrd")

    call mfi_gbbrd(AB(1:LDAB,1:0), D(1:0), E(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_gbbrd")

    call mfi_gbbrd(AB, D, E, m=-1, info=info_mfi)
    call assert(info_mfi == -1001, "negative m not rejected by mfi_gbbrd")
    call mfi_gbbrd(AB, D, E, kl=-1, info=info_mfi)
    call assert(info_mfi == -1001, "negative kl not rejected by mfi_gbbrd")
    call mfi_gbbrd(AB, D, E, ku=-1, info=info_mfi)
    call assert(info_mfi == -1001, "negative ku not rejected by mfi_gbbrd")

    call mfi_force_cpu()
end subroutine
subroutine test_cgbbrd_gpu
    use f77_lapack, only: cgbbrd
    use mfi_blas
    use mfi_lapack, only: mfi_gbbrd

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 5, N = 4, KL = 2, KU = 1, LDAB = KL+KU+1, NCC = 2
    integer, parameter :: MINMN = min(M,N)
    complex(REAL32) :: A(M,N), AB(LDAB,N), AB_in(LDAB,N), AB_rf(LDAB,N)
    real(REAL32) :: D(MINMN), D_rf(MINMN), E(MINMN-1), E_rf(MINMN-1)
    complex(REAL32) :: Q(M,M), Q_rf(M,M), PT(N,N), PT_rf(N,N)
    complex(REAL32) :: C(M,NCC), C_rf(M,NCC)
    complex(REAL32) :: work_rf(2*max(M,N))
    real(REAL32) :: rwork_rf(2*max(M,N))
    real(REAL32) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Dense band matrix with kl /= ku, packed into LAPACK band storage
    A = 0.0_wp
    do j = 1, N
        A(j,j) = real(j, wp) + 1.0_wp
        if (j < N) A(j,j+1) = 0.5_wp * real(j, wp)
        if (j < M) A(j+1,j) = -0.25_wp * real(j, wp)
    end do
    A(3,1) = 0.75_wp
    AB = 0.0_wp
    do j = 1, N
        do i = max(1,j-KU), min(M,j+KL)
            AB(KU+1+i-j, j) = A(i,j)
        end do
    end do
    do j = 1, NCC
        do i = 1, M
            C(i,j) = real(i - j, wp) + 0.5_wp
        end do
    end do

    ! Reference: form Q and P^T and apply them to C
    AB_in = AB
    Q_rf = 0.0_wp
    PT_rf = 0.0_wp
    C_rf = C
    call cgbbrd('B', M, N, NCC, KL, KU, AB_in, LDAB, D_rf, E_rf, Q_rf, M, PT_rf, N, &
                 C_rf, M, work_rf, rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 cgbbrd failed")
    AB_rf = AB_in

    ! mfi: same call
    AB_in = AB
    D = 0.0_wp
    E = 0.0_wp
    Q = 0.0_wp
    PT = 0.0_wp
    C = 0.0_wp
    do j = 1, NCC
        do i = 1, M
            C(i,j) = real(i - j, wp) + 0.5_wp
        end do
    end do
    call mfi_gbbrd(AB_in, D, E, m=M, kl=KL, ku=KU, c=C, q=Q, pt=PT, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(D - D_rf) <= tol * max(1.0_wp, maxval(abs(D_rf)))) .and. &
        all(abs(E - E_rf) <= tol * max(1.0_wp, maxval(abs(E_rf)))) .and. &
        all(abs(C - C_rf) <= tol * max(1.0_wp, maxval(abs(C_rf)))) .and. &
        all(abs(Q - Q_rf) <= tol * max(1.0_wp, maxval(abs(Q_rf)))) .and. &
        all(abs(PT - PT_rf) <= tol * max(1.0_wp, maxval(abs(PT_rf)))) .and. &
        all(abs(AB_in - AB_rf) <= tol * max(1.0_wp, maxval(abs(AB_rf)))), &
        "different results for mfi_gbbrd")

    ! mfi: bidiagonalization only (no Q, P^T or C)
    AB_in = AB
    D = 0.0_wp
    E = 0.0_wp
    call mfi_gbbrd(AB_in, D, E, m=M, kl=KL, ku=KU, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(D - D_rf) <= tol * max(1.0_wp, maxval(abs(D_rf)))) .and. &
        all(abs(E - E_rf) <= tol * max(1.0_wp, maxval(abs(E_rf)))), &
        "different results for mfi_gbbrd (bidiagonal only)")

    ! Error paths
    AB_in = AB
    call mfi_gbbrd(AB_in, D(1:MINMN-1), E, info=info_mfi)
    call assert(info_mfi == -1001, "short d not rejected by mfi_gbbrd")

    call mfi_gbbrd(AB_in, D, E(1:MINMN-2), info=info_mfi)
    call assert(info_mfi == -1001, "short e not rejected by mfi_gbbrd")

    call mfi_gbbrd(AB_in, D, E, m=M, q=Q(1:M-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short q not rejected by mfi_gbbrd")

    call mfi_gbbrd(AB_in, D, E, m=M, pt=PT(1:N-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short pt not rejected by mfi_gbbrd")

    call mfi_gbbrd(AB_in, D, E, m=M, c=C(1:M-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short c not rejected by mfi_gbbrd")

    call mfi_gbbrd(AB_in(1:0,:), D, E, info=info_mfi)
    call assert(info_mfi == -1001, "empty band array not rejected by mfi_gbbrd")

    call mfi_gbbrd(AB(1:LDAB,1:0), D(1:0), E(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_gbbrd")

    call mfi_gbbrd(AB, D, E, m=-1, info=info_mfi)
    call assert(info_mfi == -1001, "negative m not rejected by mfi_gbbrd")
    call mfi_gbbrd(AB, D, E, kl=-1, info=info_mfi)
    call assert(info_mfi == -1001, "negative kl not rejected by mfi_gbbrd")
    call mfi_gbbrd(AB, D, E, ku=-1, info=info_mfi)
    call assert(info_mfi == -1001, "negative ku not rejected by mfi_gbbrd")

    call mfi_force_cpu()
end subroutine
subroutine test_zgbbrd_gpu
    use f77_lapack, only: zgbbrd
    use mfi_blas
    use mfi_lapack, only: mfi_gbbrd

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 5, N = 4, KL = 2, KU = 1, LDAB = KL+KU+1, NCC = 2
    integer, parameter :: MINMN = min(M,N)
    complex(REAL64) :: A(M,N), AB(LDAB,N), AB_in(LDAB,N), AB_rf(LDAB,N)
    real(REAL64) :: D(MINMN), D_rf(MINMN), E(MINMN-1), E_rf(MINMN-1)
    complex(REAL64) :: Q(M,M), Q_rf(M,M), PT(N,N), PT_rf(N,N)
    complex(REAL64) :: C(M,NCC), C_rf(M,NCC)
    complex(REAL64) :: work_rf(2*max(M,N))
    real(REAL64) :: rwork_rf(2*max(M,N))
    real(REAL64) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    ! Dense band matrix with kl /= ku, packed into LAPACK band storage
    A = 0.0_wp
    do j = 1, N
        A(j,j) = real(j, wp) + 1.0_wp
        if (j < N) A(j,j+1) = 0.5_wp * real(j, wp)
        if (j < M) A(j+1,j) = -0.25_wp * real(j, wp)
    end do
    A(3,1) = 0.75_wp
    AB = 0.0_wp
    do j = 1, N
        do i = max(1,j-KU), min(M,j+KL)
            AB(KU+1+i-j, j) = A(i,j)
        end do
    end do
    do j = 1, NCC
        do i = 1, M
            C(i,j) = real(i - j, wp) + 0.5_wp
        end do
    end do

    ! Reference: form Q and P^T and apply them to C
    AB_in = AB
    Q_rf = 0.0_wp
    PT_rf = 0.0_wp
    C_rf = C
    call zgbbrd('B', M, N, NCC, KL, KU, AB_in, LDAB, D_rf, E_rf, Q_rf, M, PT_rf, N, &
                 C_rf, M, work_rf, rwork_rf, info)
    info_rf = info
    call assert(info_rf == 0, "f77 zgbbrd failed")
    AB_rf = AB_in

    ! mfi: same call
    AB_in = AB
    D = 0.0_wp
    E = 0.0_wp
    Q = 0.0_wp
    PT = 0.0_wp
    C = 0.0_wp
    do j = 1, NCC
        do i = 1, M
            C(i,j) = real(i - j, wp) + 0.5_wp
        end do
    end do
    call mfi_gbbrd(AB_in, D, E, m=M, kl=KL, ku=KU, c=C, q=Q, pt=PT, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(D - D_rf) <= tol * max(1.0_wp, maxval(abs(D_rf)))) .and. &
        all(abs(E - E_rf) <= tol * max(1.0_wp, maxval(abs(E_rf)))) .and. &
        all(abs(C - C_rf) <= tol * max(1.0_wp, maxval(abs(C_rf)))) .and. &
        all(abs(Q - Q_rf) <= tol * max(1.0_wp, maxval(abs(Q_rf)))) .and. &
        all(abs(PT - PT_rf) <= tol * max(1.0_wp, maxval(abs(PT_rf)))) .and. &
        all(abs(AB_in - AB_rf) <= tol * max(1.0_wp, maxval(abs(AB_rf)))), &
        "different results for mfi_gbbrd")

    ! mfi: bidiagonalization only (no Q, P^T or C)
    AB_in = AB
    D = 0.0_wp
    E = 0.0_wp
    call mfi_gbbrd(AB_in, D, E, m=M, kl=KL, ku=KU, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(D - D_rf) <= tol * max(1.0_wp, maxval(abs(D_rf)))) .and. &
        all(abs(E - E_rf) <= tol * max(1.0_wp, maxval(abs(E_rf)))), &
        "different results for mfi_gbbrd (bidiagonal only)")

    ! Error paths
    AB_in = AB
    call mfi_gbbrd(AB_in, D(1:MINMN-1), E, info=info_mfi)
    call assert(info_mfi == -1001, "short d not rejected by mfi_gbbrd")

    call mfi_gbbrd(AB_in, D, E(1:MINMN-2), info=info_mfi)
    call assert(info_mfi == -1001, "short e not rejected by mfi_gbbrd")

    call mfi_gbbrd(AB_in, D, E, m=M, q=Q(1:M-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short q not rejected by mfi_gbbrd")

    call mfi_gbbrd(AB_in, D, E, m=M, pt=PT(1:N-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short pt not rejected by mfi_gbbrd")

    call mfi_gbbrd(AB_in, D, E, m=M, c=C(1:M-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short c not rejected by mfi_gbbrd")

    call mfi_gbbrd(AB_in(1:0,:), D, E, info=info_mfi)
    call assert(info_mfi == -1001, "empty band array not rejected by mfi_gbbrd")

    call mfi_gbbrd(AB(1:LDAB,1:0), D(1:0), E(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_gbbrd")

    call mfi_gbbrd(AB, D, E, m=-1, info=info_mfi)
    call assert(info_mfi == -1001, "negative m not rejected by mfi_gbbrd")
    call mfi_gbbrd(AB, D, E, kl=-1, info=info_mfi)
    call assert(info_mfi == -1001, "negative kl not rejected by mfi_gbbrd")
    call mfi_gbbrd(AB, D, E, ku=-1, info=info_mfi)
    call assert(info_mfi == -1001, "negative ku not rejected by mfi_gbbrd")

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


