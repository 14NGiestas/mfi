  program test_gejsv_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sgejsv, dgejsv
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
 call test_sgejsv_gpu 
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
        "testing [31ms[0m mfi_gejsv ([32mGPU[0m) against [31msgejsv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dgejsv_gpu 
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
        "testing [32md[0m mfi_gejsv ([32mGPU[0m) against [32mdgejsv[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sgejsv_gpu
    use f77_lapack, only: sgejsv, f77_gejsv
    use mfi_blas
    use mfi_lapack, only: mfi_gejsv

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 5, N = 3
    ! Documented minimum for the reference call (JOBU = 'U', JOBV = 'V')
    integer, parameter :: LWORK = max(2*M+N, 6*N+2*N*N)
    real(REAL32) :: A(M,N), A_in(M,N)
    real(REAL32) :: SVA(N), SVA_rf(N), tol
    real(REAL32) :: U(M,N), U_rf(M,N), V(N,N), V_rf(N,N)
    real(REAL32) :: work(LWORK)
    integer :: iwork(max(3, M+3*N))
    integer :: info, info_rf, info_mfi, j
    ! Square case for the jobt = 'T' transpose heuristic
    real(REAL32) :: A4(4,4), A_in4(4,4), U4(4,4), U4_rf(4,4), V4(4,4), V4_rf(4,4)
    real(REAL32) :: SVA4(4), SVA4_rf(4)
    real(REAL32) :: work4(128)
    integer :: iwork4(128)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    A(1,1) = 1.0_wp
    A(1,3) = 0.25_wp
    A(2,2) = 2.0_wp
    A(3,3) = 3.0_wp
    A(4,1) = 0.5_wp
    A(4,2) = -1.0_wp
    A(5,3) = 2.5_wp

    ! Reference: thin U, V, rank-revealing preconditioning
    A_in = A
    call sgejsv('C', 'U', 'V', 'R', 'N', 'N', M, N, A_in, M, SVA_rf, U_rf, M, V_rf, N, &
                 work, LWORK, iwork, info)
    info_rf = info
    call assert(info_rf == 0, "f77 sgejsv failed")

    ! mfi: singular values and both singular vector sets
    A_in = A
    SVA = 0.0_wp
    U = 0.0_wp
    V = 0.0_wp
    call mfi_gejsv(A_in, SVA, u=U, v=V, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(SVA - SVA_rf) <= tol * max(1.0_wp, maxval(abs(SVA_rf)))) .and. &
        all(abs(abs(U) - abs(U_rf)) <= tol * max(1.0_wp, maxval(abs(U_rf)))) .and. &
        all(abs(abs(V) - abs(V_rf)) <= tol * max(1.0_wp, maxval(abs(V_rf)))), &
        "different results for mfi_gejsv (full)")

    ! Reconstruction: A * V(:,j) = SVA(j) * U(:,j)
    do j = 1, N
        call assert(maxval(abs(matmul(A, V(:,j)) - SVA(j) * U(:,j))) <= &
            tol * max(1.0_wp, SVA(j)), "mfi_gejsv: bad singular triplet")
    end do

    ! mfi: singular values only (defaults)
    A_in = A
    SVA = 0.0_wp
    call mfi_gejsv(A_in, SVA, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(SVA - SVA_rf) <= tol * max(1.0_wp, maxval(abs(SVA_rf)))), &
        "different singular values for mfi_gejsv (defaults)")

    ! mfi: joba = 'G' (with a scaled condition estimate)
    A_in = A
    SVA = 0.0_wp
    call mfi_gejsv(A_in, SVA, joba='G', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(SVA - SVA_rf) <= 10*tol * max(1.0_wp, maxval(abs(SVA_rf)))), &
        "different singular values for mfi_gejsv (joba = 'G')")

    ! mfi: only U requested
    A_in = A
    SVA = 0.0_wp
    U = 0.0_wp
    call mfi_gejsv(A_in, SVA, u=U, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(SVA - SVA_rf) <= tol * max(1.0_wp, maxval(abs(SVA_rf)))) .and. &
        all(abs(abs(U) - abs(U_rf)) <= tol * max(1.0_wp, maxval(abs(U_rf)))), &
        "different results for mfi_gejsv (u only)")

    ! Square matrix with jobt = 'T': ?gejsv may transpose A and then uses the
    ! missing vector array as workspace, so the wrapper must provide it.
    ! ENTRA > ENTRAT for this matrix, so ?gejsv transposes A and then needs
    ! both U and V as workspace/output.
    A4 = 0.0_wp
    A4(1,1) = 1.0_wp
    A4(2,2) = 2.0_wp
    A4(3,3) = 3.0_wp
    A4(4,:) = 10.0_wp
    A_in4 = A4
    call sgejsv('C', 'U', 'V', 'R', 'T', 'N', 4, 4, A_in4, 4, SVA4_rf, U4_rf, 4, V4_rf, 4, &
                 work4, size(work4), iwork4, info)
    call assert(info == 0, "f77 sgejsv failed (square, jobt = 'T')")
    A_in4 = A4
    SVA4 = 0.0_wp
    V4 = 0.0_wp
    call mfi_gejsv(A_in4, SVA4, v=V4, jobt='T', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(SVA4 - SVA4_rf) <= tol * max(1.0_wp, maxval(abs(SVA4_rf)))) .and. &
        all(abs(abs(V4) - abs(V4_rf)) <= tol * max(1.0_wp, maxval(abs(V4_rf)))), &
        "different results for mfi_gejsv (square, jobt = 'T', v only)")

    A_in4 = A4
    SVA4 = 0.0_wp
    U4 = 0.0_wp
    call mfi_gejsv(A_in4, SVA4, u=U4, jobt='T', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(SVA4 - SVA4_rf) <= tol * max(1.0_wp, maxval(abs(SVA4_rf)))) .and. &
        all(abs(abs(U4) - abs(U4_rf)) <= tol * max(1.0_wp, maxval(abs(U4_rf)))), &
        "different results for mfi_gejsv (square, jobt = 'T', u only)")

    ! n = 0
    call mfi_gejsv(A(1:0,1:0), SVA(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_gejsv")

    ! Error paths
    A_in = A
    call mfi_gejsv(A_in, SVA(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short sva not rejected by mfi_gejsv")

    call mfi_gejsv(A_in(1:2,:), SVA, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(A_in == A), "m < n not rejected by mfi_gejsv")

    call mfi_gejsv(A_in, SVA, u=U(1:M-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short u (rows) not rejected by mfi_gejsv")

    call mfi_gejsv(A_in, SVA, u=U(:,1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short u (cols) not rejected by mfi_gejsv")

    call mfi_gejsv(A_in, SVA, v=V(1:N-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short v not rejected by mfi_gejsv")

    call assert(all(A_in == A), "a modified by mfi_gejsv on error")

    call mfi_force_cpu()
end subroutine
subroutine test_dgejsv_gpu
    use f77_lapack, only: dgejsv, f77_gejsv
    use mfi_blas
    use mfi_lapack, only: mfi_gejsv

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 5, N = 3
    ! Documented minimum for the reference call (JOBU = 'U', JOBV = 'V')
    integer, parameter :: LWORK = max(2*M+N, 6*N+2*N*N)
    real(REAL64) :: A(M,N), A_in(M,N)
    real(REAL64) :: SVA(N), SVA_rf(N), tol
    real(REAL64) :: U(M,N), U_rf(M,N), V(N,N), V_rf(N,N)
    real(REAL64) :: work(LWORK)
    integer :: iwork(max(3, M+3*N))
    integer :: info, info_rf, info_mfi, j
    ! Square case for the jobt = 'T' transpose heuristic
    real(REAL64) :: A4(4,4), A_in4(4,4), U4(4,4), U4_rf(4,4), V4(4,4), V4_rf(4,4)
    real(REAL64) :: SVA4(4), SVA4_rf(4)
    real(REAL64) :: work4(128)
    integer :: iwork4(128)

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    A(1,1) = 1.0_wp
    A(1,3) = 0.25_wp
    A(2,2) = 2.0_wp
    A(3,3) = 3.0_wp
    A(4,1) = 0.5_wp
    A(4,2) = -1.0_wp
    A(5,3) = 2.5_wp

    ! Reference: thin U, V, rank-revealing preconditioning
    A_in = A
    call dgejsv('C', 'U', 'V', 'R', 'N', 'N', M, N, A_in, M, SVA_rf, U_rf, M, V_rf, N, &
                 work, LWORK, iwork, info)
    info_rf = info
    call assert(info_rf == 0, "f77 dgejsv failed")

    ! mfi: singular values and both singular vector sets
    A_in = A
    SVA = 0.0_wp
    U = 0.0_wp
    V = 0.0_wp
    call mfi_gejsv(A_in, SVA, u=U, v=V, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(SVA - SVA_rf) <= tol * max(1.0_wp, maxval(abs(SVA_rf)))) .and. &
        all(abs(abs(U) - abs(U_rf)) <= tol * max(1.0_wp, maxval(abs(U_rf)))) .and. &
        all(abs(abs(V) - abs(V_rf)) <= tol * max(1.0_wp, maxval(abs(V_rf)))), &
        "different results for mfi_gejsv (full)")

    ! Reconstruction: A * V(:,j) = SVA(j) * U(:,j)
    do j = 1, N
        call assert(maxval(abs(matmul(A, V(:,j)) - SVA(j) * U(:,j))) <= &
            tol * max(1.0_wp, SVA(j)), "mfi_gejsv: bad singular triplet")
    end do

    ! mfi: singular values only (defaults)
    A_in = A
    SVA = 0.0_wp
    call mfi_gejsv(A_in, SVA, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(SVA - SVA_rf) <= tol * max(1.0_wp, maxval(abs(SVA_rf)))), &
        "different singular values for mfi_gejsv (defaults)")

    ! mfi: joba = 'G' (with a scaled condition estimate)
    A_in = A
    SVA = 0.0_wp
    call mfi_gejsv(A_in, SVA, joba='G', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(SVA - SVA_rf) <= 10*tol * max(1.0_wp, maxval(abs(SVA_rf)))), &
        "different singular values for mfi_gejsv (joba = 'G')")

    ! mfi: only U requested
    A_in = A
    SVA = 0.0_wp
    U = 0.0_wp
    call mfi_gejsv(A_in, SVA, u=U, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(SVA - SVA_rf) <= tol * max(1.0_wp, maxval(abs(SVA_rf)))) .and. &
        all(abs(abs(U) - abs(U_rf)) <= tol * max(1.0_wp, maxval(abs(U_rf)))), &
        "different results for mfi_gejsv (u only)")

    ! Square matrix with jobt = 'T': ?gejsv may transpose A and then uses the
    ! missing vector array as workspace, so the wrapper must provide it.
    ! ENTRA > ENTRAT for this matrix, so ?gejsv transposes A and then needs
    ! both U and V as workspace/output.
    A4 = 0.0_wp
    A4(1,1) = 1.0_wp
    A4(2,2) = 2.0_wp
    A4(3,3) = 3.0_wp
    A4(4,:) = 10.0_wp
    A_in4 = A4
    call dgejsv('C', 'U', 'V', 'R', 'T', 'N', 4, 4, A_in4, 4, SVA4_rf, U4_rf, 4, V4_rf, 4, &
                 work4, size(work4), iwork4, info)
    call assert(info == 0, "f77 dgejsv failed (square, jobt = 'T')")
    A_in4 = A4
    SVA4 = 0.0_wp
    V4 = 0.0_wp
    call mfi_gejsv(A_in4, SVA4, v=V4, jobt='T', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(SVA4 - SVA4_rf) <= tol * max(1.0_wp, maxval(abs(SVA4_rf)))) .and. &
        all(abs(abs(V4) - abs(V4_rf)) <= tol * max(1.0_wp, maxval(abs(V4_rf)))), &
        "different results for mfi_gejsv (square, jobt = 'T', v only)")

    A_in4 = A4
    SVA4 = 0.0_wp
    U4 = 0.0_wp
    call mfi_gejsv(A_in4, SVA4, u=U4, jobt='T', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(SVA4 - SVA4_rf) <= tol * max(1.0_wp, maxval(abs(SVA4_rf)))) .and. &
        all(abs(abs(U4) - abs(U4_rf)) <= tol * max(1.0_wp, maxval(abs(U4_rf)))), &
        "different results for mfi_gejsv (square, jobt = 'T', u only)")

    ! n = 0
    call mfi_gejsv(A(1:0,1:0), SVA(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_gejsv")

    ! Error paths
    A_in = A
    call mfi_gejsv(A_in, SVA(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short sva not rejected by mfi_gejsv")

    call mfi_gejsv(A_in(1:2,:), SVA, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(A_in == A), "m < n not rejected by mfi_gejsv")

    call mfi_gejsv(A_in, SVA, u=U(1:M-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short u (rows) not rejected by mfi_gejsv")

    call mfi_gejsv(A_in, SVA, u=U(:,1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short u (cols) not rejected by mfi_gejsv")

    call mfi_gejsv(A_in, SVA, v=V(1:N-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short v not rejected by mfi_gejsv")

    call assert(all(A_in == A), "a modified by mfi_gejsv on error")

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


