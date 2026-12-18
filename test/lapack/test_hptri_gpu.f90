  program test_hptri_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: chptri, zhptri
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
 call test_chptri_gpu 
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
        "testing [34mc[0m mfi_hptri ([32mGPU[0m) against [34mchptri[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zhptri_gpu 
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
        "testing [33mz[0m mfi_hptri ([32mGPU[0m) against [33mzhptri[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_chptri_gpu
    use f77_lapack, only: chptri, chptrf
    use mfi_blas
    use mfi_lapack, only: mfi_hptri, mfi_chptri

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
    call chptrf('U', N, AP, IPIV, info)
    call assert(info == 0, "f77 chptrf failed")

    AP_rf = AP
    call chptri('U', N, AP_rf, IPIV, work, info_rf)
    call assert(info_rf == 0, "f77 chptri failed")

    AP_in = AP
    call mfi_chptri(AP_in, IPIV, info=info_mfi)
    AP_in = AP
    call mfi_hptri(AP_in, IPIV, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AP_in - AP_rf) <= sqrt(epsilon(1.0_wp)) * max(1.0_wp, maxval(abs(AP_rf)))), &
        "different results for mfi_chptri")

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
            A(j,i) = conjg(A(i,j))
            Ainv(j,i) = conjg(Ainv(i,j))
        end do
    end do
    call assert(maxval(abs(matmul(A, Ainv) - EYE)) <= &
        10.0_wp * sqrt(epsilon(1.0_wp)), "wrong inverse from chptri")

    ! Lower triangle
    k = 0
    do j = 1, N
        do i = j, N
            k = k + 1
            AP0(k) = A(i,j)
        end do
    end do
    AP = AP0
    call chptrf('L', N, AP, IPIV, info)
    call assert(info == 0, "f77 chptrf failed (uplo = 'L')")
    AP_rf = AP
    call chptri('L', N, AP_rf, IPIV, work, info_rf)
    call assert(info_rf == 0, "f77 chptri failed (uplo = 'L')")
    AP_in = AP
    call mfi_chptri(AP_in, IPIV, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AP_in - AP_rf) <= sqrt(epsilon(1.0_wp)) * max(1.0_wp, maxval(abs(AP_rf)))), &
        "different results for mfi_chptri (uplo = 'L')")

    ! Error paths
    AP_in = AP0
    call mfi_chptri(AP_in, IPIV(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_chptri")

    call mfi_chptri(AP_in, IPIV, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_chptri")

    call mfi_force_cpu()
end subroutine
subroutine test_zhptri_gpu
    use f77_lapack, only: zhptri, zhptrf
    use mfi_blas
    use mfi_lapack, only: mfi_hptri, mfi_zhptri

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
    call zhptrf('U', N, AP, IPIV, info)
    call assert(info == 0, "f77 zhptrf failed")

    AP_rf = AP
    call zhptri('U', N, AP_rf, IPIV, work, info_rf)
    call assert(info_rf == 0, "f77 zhptri failed")

    AP_in = AP
    call mfi_zhptri(AP_in, IPIV, info=info_mfi)
    AP_in = AP
    call mfi_hptri(AP_in, IPIV, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AP_in - AP_rf) <= sqrt(epsilon(1.0_wp)) * max(1.0_wp, maxval(abs(AP_rf)))), &
        "different results for mfi_zhptri")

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
            A(j,i) = conjg(A(i,j))
            Ainv(j,i) = conjg(Ainv(i,j))
        end do
    end do
    call assert(maxval(abs(matmul(A, Ainv) - EYE)) <= &
        10.0_wp * sqrt(epsilon(1.0_wp)), "wrong inverse from zhptri")

    ! Lower triangle
    k = 0
    do j = 1, N
        do i = j, N
            k = k + 1
            AP0(k) = A(i,j)
        end do
    end do
    AP = AP0
    call zhptrf('L', N, AP, IPIV, info)
    call assert(info == 0, "f77 zhptrf failed (uplo = 'L')")
    AP_rf = AP
    call zhptri('L', N, AP_rf, IPIV, work, info_rf)
    call assert(info_rf == 0, "f77 zhptri failed (uplo = 'L')")
    AP_in = AP
    call mfi_zhptri(AP_in, IPIV, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AP_in - AP_rf) <= sqrt(epsilon(1.0_wp)) * max(1.0_wp, maxval(abs(AP_rf)))), &
        "different results for mfi_zhptri (uplo = 'L')")

    ! Error paths
    AP_in = AP0
    call mfi_zhptri(AP_in, IPIV(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_zhptri")

    call mfi_zhptri(AP_in, IPIV, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_zhptri")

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


