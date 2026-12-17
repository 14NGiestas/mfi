  program test_pbstf_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: spbstf, dpbstf, cpbstf, zpbstf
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
 call test_spbstf_gpu 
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
        "testing [31ms[0m mfi_pbstf ([32mGPU[0m) against [31mspbstf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dpbstf_gpu 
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
        "testing [32md[0m mfi_pbstf ([32mGPU[0m) against [32mdpbstf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cpbstf_gpu 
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
        "testing [34mc[0m mfi_pbstf ([32mGPU[0m) against [34mcpbstf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zpbstf_gpu 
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
        "testing [33mz[0m mfi_pbstf ([32mGPU[0m) against [33mzpbstf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_spbstf_gpu
    use f77_lapack, only: spbstf, f77_pbstf
    use mfi_blas
    use mfi_lapack, only: mfi_pbstf, mfi_spbstf

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, KD = 1, LDAB = KD + 1
    real(REAL32) :: B(N,N), AB(LDAB,N), AB_in(LDAB,N), AB_rf(LDAB,N)
    real(REAL32) :: tol
    integer :: i, j, info_rf, info_mfi

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    B = 0.0_wp
    do i = 1, N
        B(i,i) = 2.0_wp + i
        if (i < N) B(i,i+1) = 0.5_wp
        if (i < N) B(i+1,i) = 0.5_wp
    end do
    ! Pack the upper triangle
    AB = 0.0_wp
    do j = 1, N
        do i = max(1, j-KD), j
            AB(KD+1+i-j, j) = B(i,j)
        end do
    end do

    ! Reference
    AB_rf = AB
    call spbstf('U', N, KD, AB_rf, LDAB, info_rf)
    call assert(info_rf == 0, "f77 spbstf failed")

    ! mfi wrapper
    AB_in = AB
    call mfi_spbstf(AB_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AB_in - AB_rf) <= tol * max(1.0_wp, maxval(abs(AB_rf)))), &
        "different results for mfi_spbstf")

    ! Lower triangle
    B = 0.0_wp
    do i = 1, N
        B(i,i) = 2.0_wp + i
        if (i < N) B(i,i+1) = 0.5_wp
        if (i < N) B(i+1,i) = 0.5_wp
    end do
    k_loop: do j = 1, N
        do i = j, min(N, j+KD)
            AB(1+i-j, j) = B(i,j)
        end do
    end do k_loop
    AB_rf = AB
    call spbstf('L', N, KD, AB_rf, LDAB, info_rf)
    call assert(info_rf == 0, "f77 spbstf failed (uplo = 'L')")
    AB_in = AB
    call mfi_spbstf(AB_in, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AB_in - AB_rf) <= tol * max(1.0_wp, maxval(abs(AB_rf)))), &
        "different results for mfi_spbstf (uplo = 'L')")

    ! Error paths
    AB_in = -AB
    call mfi_spbstf(AB_in, info=info_mfi)
    call assert(info_mfi > 0, "non positive definite matrix not reported by mfi_spbstf")

    AB_in = AB
    call mfi_spbstf(AB_in, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_spbstf")

    call mfi_force_cpu()
end subroutine
subroutine test_dpbstf_gpu
    use f77_lapack, only: dpbstf, f77_pbstf
    use mfi_blas
    use mfi_lapack, only: mfi_pbstf, mfi_dpbstf

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, KD = 1, LDAB = KD + 1
    real(REAL64) :: B(N,N), AB(LDAB,N), AB_in(LDAB,N), AB_rf(LDAB,N)
    real(REAL64) :: tol
    integer :: i, j, info_rf, info_mfi

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    B = 0.0_wp
    do i = 1, N
        B(i,i) = 2.0_wp + i
        if (i < N) B(i,i+1) = 0.5_wp
        if (i < N) B(i+1,i) = 0.5_wp
    end do
    ! Pack the upper triangle
    AB = 0.0_wp
    do j = 1, N
        do i = max(1, j-KD), j
            AB(KD+1+i-j, j) = B(i,j)
        end do
    end do

    ! Reference
    AB_rf = AB
    call dpbstf('U', N, KD, AB_rf, LDAB, info_rf)
    call assert(info_rf == 0, "f77 dpbstf failed")

    ! mfi wrapper
    AB_in = AB
    call mfi_dpbstf(AB_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AB_in - AB_rf) <= tol * max(1.0_wp, maxval(abs(AB_rf)))), &
        "different results for mfi_dpbstf")

    ! Lower triangle
    B = 0.0_wp
    do i = 1, N
        B(i,i) = 2.0_wp + i
        if (i < N) B(i,i+1) = 0.5_wp
        if (i < N) B(i+1,i) = 0.5_wp
    end do
    k_loop: do j = 1, N
        do i = j, min(N, j+KD)
            AB(1+i-j, j) = B(i,j)
        end do
    end do k_loop
    AB_rf = AB
    call dpbstf('L', N, KD, AB_rf, LDAB, info_rf)
    call assert(info_rf == 0, "f77 dpbstf failed (uplo = 'L')")
    AB_in = AB
    call mfi_dpbstf(AB_in, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AB_in - AB_rf) <= tol * max(1.0_wp, maxval(abs(AB_rf)))), &
        "different results for mfi_dpbstf (uplo = 'L')")

    ! Error paths
    AB_in = -AB
    call mfi_dpbstf(AB_in, info=info_mfi)
    call assert(info_mfi > 0, "non positive definite matrix not reported by mfi_dpbstf")

    AB_in = AB
    call mfi_dpbstf(AB_in, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_dpbstf")

    call mfi_force_cpu()
end subroutine
subroutine test_cpbstf_gpu
    use f77_lapack, only: cpbstf, f77_pbstf
    use mfi_blas
    use mfi_lapack, only: mfi_pbstf, mfi_cpbstf

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, KD = 1, LDAB = KD + 1
    complex(REAL32) :: B(N,N), AB(LDAB,N), AB_in(LDAB,N), AB_rf(LDAB,N)
    real(REAL32) :: tol
    integer :: i, j, info_rf, info_mfi

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    B = 0.0_wp
    do i = 1, N
        B(i,i) = 2.0_wp + i
        if (i < N) B(i,i+1) = 0.5_wp
        if (i < N) B(i+1,i) = 0.5_wp
    end do
    B(1,2) = cmplx(0.5_wp, 0.25_wp, wp)
    B(2,1) = conjg(B(1,2))
    ! Pack the upper triangle
    AB = 0.0_wp
    do j = 1, N
        do i = max(1, j-KD), j
            AB(KD+1+i-j, j) = B(i,j)
        end do
    end do

    ! Reference
    AB_rf = AB
    call cpbstf('U', N, KD, AB_rf, LDAB, info_rf)
    call assert(info_rf == 0, "f77 cpbstf failed")

    ! mfi wrapper
    AB_in = AB
    call mfi_cpbstf(AB_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AB_in - AB_rf) <= tol * max(1.0_wp, maxval(abs(AB_rf)))), &
        "different results for mfi_cpbstf")

    ! Lower triangle
    B = 0.0_wp
    do i = 1, N
        B(i,i) = 2.0_wp + i
        if (i < N) B(i,i+1) = 0.5_wp
        if (i < N) B(i+1,i) = 0.5_wp
    end do
    k_loop: do j = 1, N
        do i = j, min(N, j+KD)
            AB(1+i-j, j) = B(i,j)
        end do
    end do k_loop
    AB_rf = AB
    call cpbstf('L', N, KD, AB_rf, LDAB, info_rf)
    call assert(info_rf == 0, "f77 cpbstf failed (uplo = 'L')")
    AB_in = AB
    call mfi_cpbstf(AB_in, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AB_in - AB_rf) <= tol * max(1.0_wp, maxval(abs(AB_rf)))), &
        "different results for mfi_cpbstf (uplo = 'L')")

    ! Error paths
    AB_in = -AB
    call mfi_cpbstf(AB_in, info=info_mfi)
    call assert(info_mfi > 0, "non positive definite matrix not reported by mfi_cpbstf")

    AB_in = AB
    call mfi_cpbstf(AB_in, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_cpbstf")

    call mfi_force_cpu()
end subroutine
subroutine test_zpbstf_gpu
    use f77_lapack, only: zpbstf, f77_pbstf
    use mfi_blas
    use mfi_lapack, only: mfi_pbstf, mfi_zpbstf

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, KD = 1, LDAB = KD + 1
    complex(REAL64) :: B(N,N), AB(LDAB,N), AB_in(LDAB,N), AB_rf(LDAB,N)
    real(REAL64) :: tol
    integer :: i, j, info_rf, info_mfi

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    B = 0.0_wp
    do i = 1, N
        B(i,i) = 2.0_wp + i
        if (i < N) B(i,i+1) = 0.5_wp
        if (i < N) B(i+1,i) = 0.5_wp
    end do
    B(1,2) = cmplx(0.5_wp, 0.25_wp, wp)
    B(2,1) = conjg(B(1,2))
    ! Pack the upper triangle
    AB = 0.0_wp
    do j = 1, N
        do i = max(1, j-KD), j
            AB(KD+1+i-j, j) = B(i,j)
        end do
    end do

    ! Reference
    AB_rf = AB
    call zpbstf('U', N, KD, AB_rf, LDAB, info_rf)
    call assert(info_rf == 0, "f77 zpbstf failed")

    ! mfi wrapper
    AB_in = AB
    call mfi_zpbstf(AB_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AB_in - AB_rf) <= tol * max(1.0_wp, maxval(abs(AB_rf)))), &
        "different results for mfi_zpbstf")

    ! Lower triangle
    B = 0.0_wp
    do i = 1, N
        B(i,i) = 2.0_wp + i
        if (i < N) B(i,i+1) = 0.5_wp
        if (i < N) B(i+1,i) = 0.5_wp
    end do
    k_loop: do j = 1, N
        do i = j, min(N, j+KD)
            AB(1+i-j, j) = B(i,j)
        end do
    end do k_loop
    AB_rf = AB
    call zpbstf('L', N, KD, AB_rf, LDAB, info_rf)
    call assert(info_rf == 0, "f77 zpbstf failed (uplo = 'L')")
    AB_in = AB
    call mfi_zpbstf(AB_in, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AB_in - AB_rf) <= tol * max(1.0_wp, maxval(abs(AB_rf)))), &
        "different results for mfi_zpbstf (uplo = 'L')")

    ! Error paths
    AB_in = -AB
    call mfi_zpbstf(AB_in, info=info_mfi)
    call assert(info_mfi > 0, "non positive definite matrix not reported by mfi_zpbstf")

    AB_in = AB
    call mfi_zpbstf(AB_in, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_zpbstf")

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


