  program test_pbequ_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: spbequ, dpbequ, cpbequ, zpbequ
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
 call test_spbequ_gpu 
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
        "testing [31ms[0m mfi_pbequ ([32mGPU[0m) against [31mspbequ[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dpbequ_gpu 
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
        "testing [32md[0m mfi_pbequ ([32mGPU[0m) against [32mdpbequ[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cpbequ_gpu 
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
        "testing [34mc[0m mfi_pbequ ([32mGPU[0m) against [34mcpbequ[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zpbequ_gpu 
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
        "testing [33mz[0m mfi_pbequ ([32mGPU[0m) against [33mzpbequ[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_spbequ_gpu
    use f77_lapack, only: spbequ
    use mfi_blas
    use mfi_lapack, only: mfi_pbequ

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, KD = 1, LDAB = KD+1
    real(REAL32) :: AB(LDAB,N), ABL(LDAB,N)
    real(REAL32) :: S_rf(N), S_mfi(N), sc_rf, sc_mfi, am_rf, am_mfi
    integer :: info_rf, info_mfi, i, j

    call mfi_force_gpu()

    ! Symmetric band matrix with a magnitude spread
    AB = 0.0_wp
    AB(KD+1, 1) = 4.0_wp
    AB(KD+1, 2) = 0.25_wp
    AB(KD+1, 3) = 100.0_wp
    AB(KD+1, 4) = 1.0_wp
    do j = 1, N-1
        AB(KD, j+1) = 1.0_wp
    end do

    ! Same matrix in lower band storage
    ABL = 0.0_wp
    do j = 1, N
        ABL(1, j) = AB(KD+1, j)
        if (j < N) ABL(2, j) = AB(KD, j+1)
    end do

    call spbequ('U', N, KD, AB, LDAB, S_rf, sc_rf, am_rf, info_rf)
    call assert(info_rf == 0, "f77 spbequ failed")

    call mfi_pbequ(AB, S_mfi, scond=sc_mfi, amax=am_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(S_mfi - S_rf) < sqrt(epsilon(1.0_wp))) .and. &
                abs(sc_mfi - sc_rf) < sqrt(epsilon(1.0_wp)) .and. &
                abs(am_mfi - am_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_pbequ")

    ! Lower band storage
    call spbequ('L', N, KD, ABL, LDAB, S_rf, sc_rf, am_rf, info_rf)
    call assert(info_rf == 0, "f77 spbequ failed (uplo = 'L')")
    call mfi_pbequ(ABL, S_mfi, uplo='L', scond=sc_mfi, amax=am_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(S_mfi - S_rf) < sqrt(epsilon(1.0_wp))) .and. &
                abs(sc_mfi - sc_rf) < sqrt(epsilon(1.0_wp)) .and. &
                abs(am_mfi - am_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_pbequ (uplo = 'L')")

    ! Not positive definite: info = i
    AB(KD+1, 2) = 0.0_wp
    call spbequ('U', N, KD, AB, LDAB, S_rf, sc_rf, am_rf, info_rf)
    call mfi_pbequ(AB, S_mfi, info=info_mfi)
    call assert(info_rf == 2 .and. info_mfi == info_rf, &
                "non-positive diagonal not reported by mfi_pbequ")

    ! Error paths
    call mfi_pbequ(AB, S_mfi(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short s not rejected by mfi_pbequ")

    call mfi_pbequ(AB(1:0,:), S_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "empty band array not rejected by mfi_pbequ")

    call mfi_pbequ(AB(1:KD+1,1:0), S_mfi(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_pbequ")

    call mfi_pbequ(AB, S_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_pbequ")

    call mfi_force_cpu()
end subroutine
subroutine test_dpbequ_gpu
    use f77_lapack, only: dpbequ
    use mfi_blas
    use mfi_lapack, only: mfi_pbequ

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, KD = 1, LDAB = KD+1
    real(REAL64) :: AB(LDAB,N), ABL(LDAB,N)
    real(REAL64) :: S_rf(N), S_mfi(N), sc_rf, sc_mfi, am_rf, am_mfi
    integer :: info_rf, info_mfi, i, j

    call mfi_force_gpu()

    ! Symmetric band matrix with a magnitude spread
    AB = 0.0_wp
    AB(KD+1, 1) = 4.0_wp
    AB(KD+1, 2) = 0.25_wp
    AB(KD+1, 3) = 100.0_wp
    AB(KD+1, 4) = 1.0_wp
    do j = 1, N-1
        AB(KD, j+1) = 1.0_wp
    end do

    ! Same matrix in lower band storage
    ABL = 0.0_wp
    do j = 1, N
        ABL(1, j) = AB(KD+1, j)
        if (j < N) ABL(2, j) = AB(KD, j+1)
    end do

    call dpbequ('U', N, KD, AB, LDAB, S_rf, sc_rf, am_rf, info_rf)
    call assert(info_rf == 0, "f77 dpbequ failed")

    call mfi_pbequ(AB, S_mfi, scond=sc_mfi, amax=am_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(S_mfi - S_rf) < sqrt(epsilon(1.0_wp))) .and. &
                abs(sc_mfi - sc_rf) < sqrt(epsilon(1.0_wp)) .and. &
                abs(am_mfi - am_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_pbequ")

    ! Lower band storage
    call dpbequ('L', N, KD, ABL, LDAB, S_rf, sc_rf, am_rf, info_rf)
    call assert(info_rf == 0, "f77 dpbequ failed (uplo = 'L')")
    call mfi_pbequ(ABL, S_mfi, uplo='L', scond=sc_mfi, amax=am_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(S_mfi - S_rf) < sqrt(epsilon(1.0_wp))) .and. &
                abs(sc_mfi - sc_rf) < sqrt(epsilon(1.0_wp)) .and. &
                abs(am_mfi - am_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_pbequ (uplo = 'L')")

    ! Not positive definite: info = i
    AB(KD+1, 2) = 0.0_wp
    call dpbequ('U', N, KD, AB, LDAB, S_rf, sc_rf, am_rf, info_rf)
    call mfi_pbequ(AB, S_mfi, info=info_mfi)
    call assert(info_rf == 2 .and. info_mfi == info_rf, &
                "non-positive diagonal not reported by mfi_pbequ")

    ! Error paths
    call mfi_pbequ(AB, S_mfi(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short s not rejected by mfi_pbequ")

    call mfi_pbequ(AB(1:0,:), S_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "empty band array not rejected by mfi_pbequ")

    call mfi_pbequ(AB(1:KD+1,1:0), S_mfi(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_pbequ")

    call mfi_pbequ(AB, S_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_pbequ")

    call mfi_force_cpu()
end subroutine
subroutine test_cpbequ_gpu
    use f77_lapack, only: cpbequ
    use mfi_blas
    use mfi_lapack, only: mfi_pbequ

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, KD = 1, LDAB = KD+1
    complex(REAL32) :: AB(LDAB,N), ABL(LDAB,N)
    real(REAL32) :: S_rf(N), S_mfi(N), sc_rf, sc_mfi, am_rf, am_mfi
    integer :: info_rf, info_mfi, i, j

    call mfi_force_gpu()

    ! Symmetric band matrix with a magnitude spread
    AB = 0.0_wp
    AB(KD+1, 1) = 4.0_wp
    AB(KD+1, 2) = 0.25_wp
    AB(KD+1, 3) = 100.0_wp
    AB(KD+1, 4) = 1.0_wp
    do j = 1, N-1
        AB(KD, j+1) = 1.0_wp
    end do

    ! Same matrix in lower band storage
    ABL = 0.0_wp
    do j = 1, N
        ABL(1, j) = AB(KD+1, j)
        if (j < N) ABL(2, j) = AB(KD, j+1)
    end do

    call cpbequ('U', N, KD, AB, LDAB, S_rf, sc_rf, am_rf, info_rf)
    call assert(info_rf == 0, "f77 cpbequ failed")

    call mfi_pbequ(AB, S_mfi, scond=sc_mfi, amax=am_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(S_mfi - S_rf) < sqrt(epsilon(1.0_wp))) .and. &
                abs(sc_mfi - sc_rf) < sqrt(epsilon(1.0_wp)) .and. &
                abs(am_mfi - am_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_pbequ")

    ! Lower band storage
    call cpbequ('L', N, KD, ABL, LDAB, S_rf, sc_rf, am_rf, info_rf)
    call assert(info_rf == 0, "f77 cpbequ failed (uplo = 'L')")
    call mfi_pbequ(ABL, S_mfi, uplo='L', scond=sc_mfi, amax=am_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(S_mfi - S_rf) < sqrt(epsilon(1.0_wp))) .and. &
                abs(sc_mfi - sc_rf) < sqrt(epsilon(1.0_wp)) .and. &
                abs(am_mfi - am_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_pbequ (uplo = 'L')")

    ! Not positive definite: info = i
    AB(KD+1, 2) = 0.0_wp
    call cpbequ('U', N, KD, AB, LDAB, S_rf, sc_rf, am_rf, info_rf)
    call mfi_pbequ(AB, S_mfi, info=info_mfi)
    call assert(info_rf == 2 .and. info_mfi == info_rf, &
                "non-positive diagonal not reported by mfi_pbequ")

    ! Error paths
    call mfi_pbequ(AB, S_mfi(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short s not rejected by mfi_pbequ")

    call mfi_pbequ(AB(1:0,:), S_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "empty band array not rejected by mfi_pbequ")

    call mfi_pbequ(AB(1:KD+1,1:0), S_mfi(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_pbequ")

    call mfi_pbequ(AB, S_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_pbequ")

    call mfi_force_cpu()
end subroutine
subroutine test_zpbequ_gpu
    use f77_lapack, only: zpbequ
    use mfi_blas
    use mfi_lapack, only: mfi_pbequ

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, KD = 1, LDAB = KD+1
    complex(REAL64) :: AB(LDAB,N), ABL(LDAB,N)
    real(REAL64) :: S_rf(N), S_mfi(N), sc_rf, sc_mfi, am_rf, am_mfi
    integer :: info_rf, info_mfi, i, j

    call mfi_force_gpu()

    ! Symmetric band matrix with a magnitude spread
    AB = 0.0_wp
    AB(KD+1, 1) = 4.0_wp
    AB(KD+1, 2) = 0.25_wp
    AB(KD+1, 3) = 100.0_wp
    AB(KD+1, 4) = 1.0_wp
    do j = 1, N-1
        AB(KD, j+1) = 1.0_wp
    end do

    ! Same matrix in lower band storage
    ABL = 0.0_wp
    do j = 1, N
        ABL(1, j) = AB(KD+1, j)
        if (j < N) ABL(2, j) = AB(KD, j+1)
    end do

    call zpbequ('U', N, KD, AB, LDAB, S_rf, sc_rf, am_rf, info_rf)
    call assert(info_rf == 0, "f77 zpbequ failed")

    call mfi_pbequ(AB, S_mfi, scond=sc_mfi, amax=am_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(S_mfi - S_rf) < sqrt(epsilon(1.0_wp))) .and. &
                abs(sc_mfi - sc_rf) < sqrt(epsilon(1.0_wp)) .and. &
                abs(am_mfi - am_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_pbequ")

    ! Lower band storage
    call zpbequ('L', N, KD, ABL, LDAB, S_rf, sc_rf, am_rf, info_rf)
    call assert(info_rf == 0, "f77 zpbequ failed (uplo = 'L')")
    call mfi_pbequ(ABL, S_mfi, uplo='L', scond=sc_mfi, amax=am_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(S_mfi - S_rf) < sqrt(epsilon(1.0_wp))) .and. &
                abs(sc_mfi - sc_rf) < sqrt(epsilon(1.0_wp)) .and. &
                abs(am_mfi - am_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_pbequ (uplo = 'L')")

    ! Not positive definite: info = i
    AB(KD+1, 2) = 0.0_wp
    call zpbequ('U', N, KD, AB, LDAB, S_rf, sc_rf, am_rf, info_rf)
    call mfi_pbequ(AB, S_mfi, info=info_mfi)
    call assert(info_rf == 2 .and. info_mfi == info_rf, &
                "non-positive diagonal not reported by mfi_pbequ")

    ! Error paths
    call mfi_pbequ(AB, S_mfi(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short s not rejected by mfi_pbequ")

    call mfi_pbequ(AB(1:0,:), S_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "empty band array not rejected by mfi_pbequ")

    call mfi_pbequ(AB(1:KD+1,1:0), S_mfi(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_pbequ")

    call mfi_pbequ(AB, S_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_pbequ")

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


