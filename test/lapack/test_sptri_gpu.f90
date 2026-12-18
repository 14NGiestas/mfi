  program test_sptri_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: ssptri, dsptri, csptri, zsptri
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
 call test_ssptri_gpu 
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
        "testing [31ms[0m mfi_sptri ([32mGPU[0m) against [31mssptri[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dsptri_gpu 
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
        "testing [32md[0m mfi_sptri ([32mGPU[0m) against [32mdsptri[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_csptri_gpu 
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
        "testing [34mc[0m mfi_sptri ([32mGPU[0m) against [34mcsptri[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zsptri_gpu 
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
        "testing [33mz[0m mfi_sptri ([32mGPU[0m) against [33mzsptri[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_ssptri_gpu
    use f77_lapack, only: ssptri, ssptrf
    use mfi_blas
    use mfi_lapack, only: mfi_sptri, mfi_ssptri

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NP = N*(N+1)/2
    real(REAL32) :: A(N,N), Ainv(N,N), EYE(N,N), AP(NP), AP0(NP), AP_in(NP), AP_rf(NP)
    real(REAL32) :: work(N)
    integer :: IPIV(N), info, info_rf, info_mfi, i, j, k

    call mfi_force_gpu()

    ! Symmetric/Hermitian indefinite matrix, packed upper
    A = 0.0_wp
    do i = 1, N
        A(i,i) = 2.0_wp + i
        if (i < N) then
            A(i,i+1) = 1.0_wp
            A(i+1,i) = 1.0_wp
        end if
    end do
    k = 0
    do j = 1, N
        do i = 1, j
            k = k + 1
            AP0(k) = A(i,j)
        end do
    end do

    ! Factorize, then invert
    AP = AP0
    call ssptrf('U', N, AP, IPIV, info)
    call assert(info == 0, "f77 ssptrf failed")

    AP_rf = AP
    call ssptri('U', N, AP_rf, IPIV, work, info_rf)
    call assert(info_rf == 0, "f77 ssptri failed")

    AP_in = AP
    call mfi_ssptri(AP_in, IPIV, info=info_mfi)
    AP_in = AP
    call mfi_sptri(AP_in, IPIV, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AP_in - AP_rf) <= sqrt(epsilon(1.0_wp)) * max(1.0_wp, maxval(abs(AP_rf)))), &
        "different results for mfi_ssptri")

    ! The result must be the inverse of A
    Ainv = 0.0_wp
    EYE = 0.0_wp
    do i = 1, N
        EYE(i,i) = 1.0_wp
    end do
    k = 0
    do j = 1, N
        do i = 1, j
            k = k + 1
            Ainv(i,j) = AP_rf(k)
        end do
    end do
    do j = 1, N
        do i = 1, j-1
            A(j,i) = A(i,j)
            Ainv(j,i) = Ainv(i,j)
        end do
    end do
    call assert(maxval(abs(matmul(A, Ainv) - EYE)) <= &
        10.0_wp * sqrt(epsilon(1.0_wp)), "wrong inverse from ssptri")

    ! Lower triangle
    k = 0
    do j = 1, N
        do i = j, N
            k = k + 1
            AP0(k) = A(i,j)
        end do
    end do
    AP = AP0
    call ssptrf('L', N, AP, IPIV, info)
    call assert(info == 0, "f77 ssptrf failed (uplo = 'L')")
    AP_rf = AP
    call ssptri('L', N, AP_rf, IPIV, work, info_rf)
    call assert(info_rf == 0, "f77 ssptri failed (uplo = 'L')")
    AP_in = AP
    call mfi_ssptri(AP_in, IPIV, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AP_in - AP_rf) <= sqrt(epsilon(1.0_wp)) * max(1.0_wp, maxval(abs(AP_rf)))), &
        "different results for mfi_ssptri (uplo = 'L')")

    ! Error paths
    AP_in = AP0
    call mfi_ssptri(AP_in, IPIV(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_ssptri")

    call mfi_ssptri(AP_in, IPIV, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_ssptri")

    call mfi_force_cpu()
end subroutine
subroutine test_dsptri_gpu
    use f77_lapack, only: dsptri, dsptrf
    use mfi_blas
    use mfi_lapack, only: mfi_sptri, mfi_dsptri

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NP = N*(N+1)/2
    real(REAL64) :: A(N,N), Ainv(N,N), EYE(N,N), AP(NP), AP0(NP), AP_in(NP), AP_rf(NP)
    real(REAL64) :: work(N)
    integer :: IPIV(N), info, info_rf, info_mfi, i, j, k

    call mfi_force_gpu()

    ! Symmetric/Hermitian indefinite matrix, packed upper
    A = 0.0_wp
    do i = 1, N
        A(i,i) = 2.0_wp + i
        if (i < N) then
            A(i,i+1) = 1.0_wp
            A(i+1,i) = 1.0_wp
        end if
    end do
    k = 0
    do j = 1, N
        do i = 1, j
            k = k + 1
            AP0(k) = A(i,j)
        end do
    end do

    ! Factorize, then invert
    AP = AP0
    call dsptrf('U', N, AP, IPIV, info)
    call assert(info == 0, "f77 dsptrf failed")

    AP_rf = AP
    call dsptri('U', N, AP_rf, IPIV, work, info_rf)
    call assert(info_rf == 0, "f77 dsptri failed")

    AP_in = AP
    call mfi_dsptri(AP_in, IPIV, info=info_mfi)
    AP_in = AP
    call mfi_sptri(AP_in, IPIV, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AP_in - AP_rf) <= sqrt(epsilon(1.0_wp)) * max(1.0_wp, maxval(abs(AP_rf)))), &
        "different results for mfi_dsptri")

    ! The result must be the inverse of A
    Ainv = 0.0_wp
    EYE = 0.0_wp
    do i = 1, N
        EYE(i,i) = 1.0_wp
    end do
    k = 0
    do j = 1, N
        do i = 1, j
            k = k + 1
            Ainv(i,j) = AP_rf(k)
        end do
    end do
    do j = 1, N
        do i = 1, j-1
            A(j,i) = A(i,j)
            Ainv(j,i) = Ainv(i,j)
        end do
    end do
    call assert(maxval(abs(matmul(A, Ainv) - EYE)) <= &
        10.0_wp * sqrt(epsilon(1.0_wp)), "wrong inverse from dsptri")

    ! Lower triangle
    k = 0
    do j = 1, N
        do i = j, N
            k = k + 1
            AP0(k) = A(i,j)
        end do
    end do
    AP = AP0
    call dsptrf('L', N, AP, IPIV, info)
    call assert(info == 0, "f77 dsptrf failed (uplo = 'L')")
    AP_rf = AP
    call dsptri('L', N, AP_rf, IPIV, work, info_rf)
    call assert(info_rf == 0, "f77 dsptri failed (uplo = 'L')")
    AP_in = AP
    call mfi_dsptri(AP_in, IPIV, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AP_in - AP_rf) <= sqrt(epsilon(1.0_wp)) * max(1.0_wp, maxval(abs(AP_rf)))), &
        "different results for mfi_dsptri (uplo = 'L')")

    ! Error paths
    AP_in = AP0
    call mfi_dsptri(AP_in, IPIV(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_dsptri")

    call mfi_dsptri(AP_in, IPIV, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_dsptri")

    call mfi_force_cpu()
end subroutine
subroutine test_csptri_gpu
    use f77_lapack, only: csptri, csptrf
    use mfi_blas
    use mfi_lapack, only: mfi_sptri, mfi_csptri

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NP = N*(N+1)/2
    complex(REAL32) :: A(N,N), Ainv(N,N), EYE(N,N), AP(NP), AP0(NP), AP_in(NP), AP_rf(NP)
    complex(REAL32) :: work(N)
    integer :: IPIV(N), info, info_rf, info_mfi, i, j, k

    call mfi_force_gpu()

    ! Symmetric/Hermitian indefinite matrix, packed upper
    A = 0.0_wp
    do i = 1, N
        A(i,i) = 2.0_wp + i
        if (i < N) then
            A(i,i+1) = 1.0_wp
            A(i+1,i) = 1.0_wp
        end if
    end do
    A(1,2) = cmplx(1.0_wp, 0.5_wp, wp)
    A(2,1) = conjg(A(1,2))
    k = 0
    do j = 1, N
        do i = 1, j
            k = k + 1
            AP0(k) = A(i,j)
        end do
    end do

    ! Factorize, then invert
    AP = AP0
    call csptrf('U', N, AP, IPIV, info)
    call assert(info == 0, "f77 csptrf failed")

    AP_rf = AP
    call csptri('U', N, AP_rf, IPIV, work, info_rf)
    call assert(info_rf == 0, "f77 csptri failed")

    AP_in = AP
    call mfi_csptri(AP_in, IPIV, info=info_mfi)
    AP_in = AP
    call mfi_sptri(AP_in, IPIV, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AP_in - AP_rf) <= sqrt(epsilon(1.0_wp)) * max(1.0_wp, maxval(abs(AP_rf)))), &
        "different results for mfi_csptri")

    ! The result must be the inverse of A
    Ainv = 0.0_wp
    EYE = 0.0_wp
    do i = 1, N
        EYE(i,i) = 1.0_wp
    end do
    k = 0
    do j = 1, N
        do i = 1, j
            k = k + 1
            Ainv(i,j) = AP_rf(k)
        end do
    end do
    do j = 1, N
        do i = 1, j-1
            A(j,i) = A(i,j)
            Ainv(j,i) = Ainv(i,j)
        end do
    end do
    call assert(maxval(abs(matmul(A, Ainv) - EYE)) <= &
        10.0_wp * sqrt(epsilon(1.0_wp)), "wrong inverse from csptri")

    ! Lower triangle
    k = 0
    do j = 1, N
        do i = j, N
            k = k + 1
            AP0(k) = A(i,j)
        end do
    end do
    AP = AP0
    call csptrf('L', N, AP, IPIV, info)
    call assert(info == 0, "f77 csptrf failed (uplo = 'L')")
    AP_rf = AP
    call csptri('L', N, AP_rf, IPIV, work, info_rf)
    call assert(info_rf == 0, "f77 csptri failed (uplo = 'L')")
    AP_in = AP
    call mfi_csptri(AP_in, IPIV, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AP_in - AP_rf) <= sqrt(epsilon(1.0_wp)) * max(1.0_wp, maxval(abs(AP_rf)))), &
        "different results for mfi_csptri (uplo = 'L')")

    ! Error paths
    AP_in = AP0
    call mfi_csptri(AP_in, IPIV(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_csptri")

    call mfi_csptri(AP_in, IPIV, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_csptri")

    call mfi_force_cpu()
end subroutine
subroutine test_zsptri_gpu
    use f77_lapack, only: zsptri, zsptrf
    use mfi_blas
    use mfi_lapack, only: mfi_sptri, mfi_zsptri

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NP = N*(N+1)/2
    complex(REAL64) :: A(N,N), Ainv(N,N), EYE(N,N), AP(NP), AP0(NP), AP_in(NP), AP_rf(NP)
    complex(REAL64) :: work(N)
    integer :: IPIV(N), info, info_rf, info_mfi, i, j, k

    call mfi_force_gpu()

    ! Symmetric/Hermitian indefinite matrix, packed upper
    A = 0.0_wp
    do i = 1, N
        A(i,i) = 2.0_wp + i
        if (i < N) then
            A(i,i+1) = 1.0_wp
            A(i+1,i) = 1.0_wp
        end if
    end do
    A(1,2) = cmplx(1.0_wp, 0.5_wp, wp)
    A(2,1) = conjg(A(1,2))
    k = 0
    do j = 1, N
        do i = 1, j
            k = k + 1
            AP0(k) = A(i,j)
        end do
    end do

    ! Factorize, then invert
    AP = AP0
    call zsptrf('U', N, AP, IPIV, info)
    call assert(info == 0, "f77 zsptrf failed")

    AP_rf = AP
    call zsptri('U', N, AP_rf, IPIV, work, info_rf)
    call assert(info_rf == 0, "f77 zsptri failed")

    AP_in = AP
    call mfi_zsptri(AP_in, IPIV, info=info_mfi)
    AP_in = AP
    call mfi_sptri(AP_in, IPIV, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AP_in - AP_rf) <= sqrt(epsilon(1.0_wp)) * max(1.0_wp, maxval(abs(AP_rf)))), &
        "different results for mfi_zsptri")

    ! The result must be the inverse of A
    Ainv = 0.0_wp
    EYE = 0.0_wp
    do i = 1, N
        EYE(i,i) = 1.0_wp
    end do
    k = 0
    do j = 1, N
        do i = 1, j
            k = k + 1
            Ainv(i,j) = AP_rf(k)
        end do
    end do
    do j = 1, N
        do i = 1, j-1
            A(j,i) = A(i,j)
            Ainv(j,i) = Ainv(i,j)
        end do
    end do
    call assert(maxval(abs(matmul(A, Ainv) - EYE)) <= &
        10.0_wp * sqrt(epsilon(1.0_wp)), "wrong inverse from zsptri")

    ! Lower triangle
    k = 0
    do j = 1, N
        do i = j, N
            k = k + 1
            AP0(k) = A(i,j)
        end do
    end do
    AP = AP0
    call zsptrf('L', N, AP, IPIV, info)
    call assert(info == 0, "f77 zsptrf failed (uplo = 'L')")
    AP_rf = AP
    call zsptri('L', N, AP_rf, IPIV, work, info_rf)
    call assert(info_rf == 0, "f77 zsptri failed (uplo = 'L')")
    AP_in = AP
    call mfi_zsptri(AP_in, IPIV, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AP_in - AP_rf) <= sqrt(epsilon(1.0_wp)) * max(1.0_wp, maxval(abs(AP_rf)))), &
        "different results for mfi_zsptri (uplo = 'L')")

    ! Error paths
    AP_in = AP0
    call mfi_zsptri(AP_in, IPIV(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_zsptri")

    call mfi_zsptri(AP_in, IPIV, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_zsptri")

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


