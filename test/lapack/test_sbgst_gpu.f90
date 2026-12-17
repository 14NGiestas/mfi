  program test_sbgst_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: ssbgst, dsbgst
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
 call test_ssbgst_gpu 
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
        "testing [31ms[0m mfi_sbgst ([32mGPU[0m) against [31mssbgst[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dsbgst_gpu 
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
        "testing [32md[0m mfi_sbgst ([32mGPU[0m) against [32mdsbgst[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_ssbgst_gpu
    use f77_lapack, only: ssbgst, f77_sbgst, spbstf
    use mfi_blas
    use mfi_lapack, only: mfi_sbgst, mfi_ssbgst

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, KA = 1, KB = 1, LDAB = KA + 1, LDBB = KB + 1
    real(REAL32) :: AB(LDAB,N), AB_in(LDAB,N), AB_rf(LDAB,N)
    real(REAL32) :: BB(LDBB,N), BB_chol(LDBB,N)
    real(REAL32) :: X(N,N), X_rf(N,N)
    real(REAL32) :: tol
    real(REAL32) :: work(2*N)
    integer :: i, j, info, info_rf, info_mfi

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Banded SPD A (ka = 1) and B (kb = 1), stored upper
    AB = 0.0_wp
    BB = 0.0_wp
    do j = 1, N
        AB(KA+1, j) = 10.0_wp + j
        BB(KB+1, j) = 2.0_wp + j
        if (j < N) then
            AB(KA, j+1) = 1.0_wp
            BB(KB, j+1) = 0.5_wp
        end if
    end do

    ! Split Cholesky factor of B
    BB_chol = BB
    call spbstf('U', N, KB, BB_chol, LDBB, info)
    call assert(info == 0, "f77 spbstf failed")

    ! Reference without the transformation matrix
    AB_rf = AB
    call ssbgst('N', 'U', N, KA, KB, AB_rf, LDAB, BB_chol, LDBB, X, N, work, info_rf)
    call assert(info_rf == 0, "f77 ssbgst failed")

    ! mfi short form
    AB_in = AB
    call mfi_ssbgst(AB_in, BB_chol, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AB_in - AB_rf) <= tol * max(1.0_wp, maxval(abs(AB_rf)))), &
        "different results for mfi_ssbgst")

    ! Reference with the transformation matrix
    AB_rf = AB
    X_rf = 0.0_wp
    call ssbgst('V', 'U', N, KA, KB, AB_rf, LDAB, BB_chol, LDBB, X_rf, N, work, info_rf)
    call assert(info_rf == 0, "f77 ssbgst failed (vect = 'V')")

    ! mfi full form
    AB_in = AB
    X = 0.0_wp
    call mfi_sbgst(AB_in, BB_chol, x=X, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AB_in - AB_rf) <= tol * max(1.0_wp, maxval(abs(AB_rf)))) .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_sbgst (vect = 'V')")

    ! Lower triangle
    AB = 0.0_wp
    BB = 0.0_wp
    do j = 1, N
        AB(1, j) = 10.0_wp + j
        BB(1, j) = 2.0_wp + j
        if (j < N) then
            AB(2, j) = 1.0_wp
            BB(2, j) = 0.5_wp
        end if
    end do
    BB_chol = BB
    call spbstf('L', N, KB, BB_chol, LDBB, info)
    call assert(info == 0, "f77 spbstf failed (uplo = 'L')")
    AB_rf = AB
    call ssbgst('N', 'L', N, KA, KB, AB_rf, LDAB, BB_chol, LDBB, X, N, work, info_rf)
    call assert(info_rf == 0, "f77 ssbgst failed (uplo = 'L')")
    AB_in = AB
    call mfi_ssbgst(AB_in, BB_chol, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AB_in - AB_rf) <= tol * max(1.0_wp, maxval(abs(AB_rf)))), &
        "different results for mfi_ssbgst (uplo = 'L')")

    AB_rf = AB
    X_rf = 0.0_wp
    call ssbgst('V', 'L', N, KA, KB, AB_rf, LDAB, BB_chol, LDBB, X_rf, N, work, info_rf)
    call assert(info_rf == 0, "f77 ssbgst failed (uplo = 'L', vect = 'V')")
    AB_in = AB
    X = 0.0_wp
    call mfi_sbgst(AB_in, BB_chol, uplo='L', x=X, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AB_in - AB_rf) <= tol * max(1.0_wp, maxval(abs(AB_rf)))) .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_sbgst (uplo = 'L', vect = 'V')")

    ! Error paths
    AB_in = AB
    call mfi_sbgst(AB_in, BB_chol, ka=1, kb=2, info=info_mfi)
    call assert(info_mfi == -1001, "kb > ka not rejected by mfi_sbgst")

    call mfi_sbgst(AB_in, BB_chol, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_sbgst")

    call mfi_sbgst(AB_in, BB_chol(:,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short bb not rejected by mfi_sbgst")

    call mfi_force_cpu()
end subroutine
subroutine test_dsbgst_gpu
    use f77_lapack, only: dsbgst, f77_sbgst, dpbstf
    use mfi_blas
    use mfi_lapack, only: mfi_sbgst, mfi_dsbgst

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, KA = 1, KB = 1, LDAB = KA + 1, LDBB = KB + 1
    real(REAL64) :: AB(LDAB,N), AB_in(LDAB,N), AB_rf(LDAB,N)
    real(REAL64) :: BB(LDBB,N), BB_chol(LDBB,N)
    real(REAL64) :: X(N,N), X_rf(N,N)
    real(REAL64) :: tol
    real(REAL64) :: work(2*N)
    integer :: i, j, info, info_rf, info_mfi

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Banded SPD A (ka = 1) and B (kb = 1), stored upper
    AB = 0.0_wp
    BB = 0.0_wp
    do j = 1, N
        AB(KA+1, j) = 10.0_wp + j
        BB(KB+1, j) = 2.0_wp + j
        if (j < N) then
            AB(KA, j+1) = 1.0_wp
            BB(KB, j+1) = 0.5_wp
        end if
    end do

    ! Split Cholesky factor of B
    BB_chol = BB
    call dpbstf('U', N, KB, BB_chol, LDBB, info)
    call assert(info == 0, "f77 dpbstf failed")

    ! Reference without the transformation matrix
    AB_rf = AB
    call dsbgst('N', 'U', N, KA, KB, AB_rf, LDAB, BB_chol, LDBB, X, N, work, info_rf)
    call assert(info_rf == 0, "f77 dsbgst failed")

    ! mfi short form
    AB_in = AB
    call mfi_dsbgst(AB_in, BB_chol, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AB_in - AB_rf) <= tol * max(1.0_wp, maxval(abs(AB_rf)))), &
        "different results for mfi_dsbgst")

    ! Reference with the transformation matrix
    AB_rf = AB
    X_rf = 0.0_wp
    call dsbgst('V', 'U', N, KA, KB, AB_rf, LDAB, BB_chol, LDBB, X_rf, N, work, info_rf)
    call assert(info_rf == 0, "f77 dsbgst failed (vect = 'V')")

    ! mfi full form
    AB_in = AB
    X = 0.0_wp
    call mfi_sbgst(AB_in, BB_chol, x=X, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AB_in - AB_rf) <= tol * max(1.0_wp, maxval(abs(AB_rf)))) .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_sbgst (vect = 'V')")

    ! Lower triangle
    AB = 0.0_wp
    BB = 0.0_wp
    do j = 1, N
        AB(1, j) = 10.0_wp + j
        BB(1, j) = 2.0_wp + j
        if (j < N) then
            AB(2, j) = 1.0_wp
            BB(2, j) = 0.5_wp
        end if
    end do
    BB_chol = BB
    call dpbstf('L', N, KB, BB_chol, LDBB, info)
    call assert(info == 0, "f77 dpbstf failed (uplo = 'L')")
    AB_rf = AB
    call dsbgst('N', 'L', N, KA, KB, AB_rf, LDAB, BB_chol, LDBB, X, N, work, info_rf)
    call assert(info_rf == 0, "f77 dsbgst failed (uplo = 'L')")
    AB_in = AB
    call mfi_dsbgst(AB_in, BB_chol, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AB_in - AB_rf) <= tol * max(1.0_wp, maxval(abs(AB_rf)))), &
        "different results for mfi_dsbgst (uplo = 'L')")

    AB_rf = AB
    X_rf = 0.0_wp
    call dsbgst('V', 'L', N, KA, KB, AB_rf, LDAB, BB_chol, LDBB, X_rf, N, work, info_rf)
    call assert(info_rf == 0, "f77 dsbgst failed (uplo = 'L', vect = 'V')")
    AB_in = AB
    X = 0.0_wp
    call mfi_sbgst(AB_in, BB_chol, uplo='L', x=X, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AB_in - AB_rf) <= tol * max(1.0_wp, maxval(abs(AB_rf)))) .and. &
        all(abs(X - X_rf) <= tol * max(1.0_wp, maxval(abs(X_rf)))), &
        "different results for mfi_sbgst (uplo = 'L', vect = 'V')")

    ! Error paths
    AB_in = AB
    call mfi_sbgst(AB_in, BB_chol, ka=1, kb=2, info=info_mfi)
    call assert(info_mfi == -1001, "kb > ka not rejected by mfi_sbgst")

    call mfi_sbgst(AB_in, BB_chol, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_sbgst")

    call mfi_sbgst(AB_in, BB_chol(:,1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short bb not rejected by mfi_sbgst")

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


