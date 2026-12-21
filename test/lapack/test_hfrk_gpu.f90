  program test_hfrk_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: chfrk, zhfrk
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
 call test_chfrk_gpu 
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
        "testing [34mc[0m mfi_hfrk ([32mGPU[0m) against [34mchfrk[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zhfrk_gpu 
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
        "testing [33mz[0m mfi_hfrk ([32mGPU[0m) against [33mzhfrk[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_chfrk_gpu
    use f77_lapack, only: chfrk, ctrttf, ctfttr
    use mfi_blas
    use mfi_lapack, only: mfi_hfrk

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3, K = 2, NP = N*(N+1)/2
    complex(REAL32) :: A(N,K), A2(K,N)
    complex(REAL32) :: Cfull(N,N), C_rf(NP), C_mfi(NP), C_orig(NP), C_out(N,N), Expected(N,N)
    real(REAL32) :: alpha, beta, tol
    logical :: ok
    integer :: info, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    alpha = 2.0_wp
    beta = 0.5_wp
    do j = 1, K
        do i = 1, N
            A(i,j) = real(i + j, wp) - 0.5_wp
            A2(j,i) = A(i,j) + 0.25_wp
        end do
    end do
    A(1,2) = cmplx(real(A(1,2), wp), 0.5_wp, wp)
    A2(2,1) = conjg(A(1,2))

    ! Symmetric (Hermitian) reference matrix, converted to RFP
    Cfull = 0.0_wp
    do j = 1, N
        do i = 1, j
            Cfull(i,j) = real(2*i + 3*j, wp)
            Cfull(j,i) = Cfull(i,j)
        end do
    end do
    Cfull(1,3) = cmplx(1.0_wp, -0.5_wp, wp)
    Cfull(3,1) = conjg(Cfull(1,3))
    call ctrttf('N', 'U', N, Cfull, N, C_rf, info)
    call assert(info == 0, "trttf failed")
    C_orig = C_rf

    ! trans = 'N'
    C_mfi = C_rf
    call chfrk('N', 'U', 'N', N, K, alpha, A, N, beta, C_rf)
    call mfi_hfrk(A, C_mfi, alpha, beta, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(C_mfi - C_rf) <= tol * max(1.0_wp, maxval(abs(C_rf)))), &
        "different results for mfi_hfrk")

    ! Independent check in full storage
    call ctfttr('N', 'U', N, C_mfi, C_out, N, info)
    call assert(info == 0, "tfttr failed")
    Expected = alpha * matmul(A, conjg(transpose(A))) + beta * Cfull
    ok = .true.
    do j = 1, N
        do i = 1, j
            ok = ok .and. abs(C_out(i,j) - Expected(i,j)) <= &
                tol * max(1.0_wp, maxval(abs(Expected)))
        end do
    end do
    call assert(ok, "mfi_hfrk: wrong rank-k update")

    ! trans = 'T' (real) / 'C' (complex)
    C_rf = C_orig
    C_mfi = C_orig
    call chfrk('N', 'U', 'C', N, K, alpha, A2, K, beta, C_rf)
    call mfi_hfrk(A2, C_mfi, alpha, beta, trans='C', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(C_mfi - C_rf) <= tol * max(1.0_wp, maxval(abs(C_rf)))), &
        "different results for mfi_hfrk (trans)")

    ! Defaults: alpha = beta = 1, transr = 'N', uplo = 'U', trans = 'N'
    C_rf = C_orig
    C_mfi = C_orig
    call chfrk('N', 'U', 'N', N, K, 1.0_wp, A, N, 1.0_wp, C_rf)
    call mfi_hfrk(A, C_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(C_mfi - C_rf) <= tol * max(1.0_wp, maxval(abs(C_rf)))), &
        "different results for mfi_hfrk (defaults)")

    ! Transposed RFP storage, lower triangle
    C_rf = C_orig
    C_mfi = C_orig
    call chfrk('C', 'L', 'N', N, K, alpha, A, N, beta, C_rf)
    call mfi_hfrk(A, C_mfi, alpha, beta, transr='C', uplo='L', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(C_mfi - C_rf) <= tol * max(1.0_wp, maxval(abs(C_rf)))), &
        "different results for mfi_hfrk (transr, uplo)")

    ! n = 0
    call mfi_hfrk(A(1:0,1:0), C_mfi(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_hfrk")

    ! Error paths
    call mfi_hfrk(A(1:N-1,:), C_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short a not rejected by mfi_hfrk")
    call mfi_hfrk(A, C_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_hfrk")
    call mfi_hfrk(A, C_mfi, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_hfrk")
    call mfi_hfrk(A2(1:K,1:N-1), C_mfi, trans='C', info=info_mfi)
    call assert(info_mfi == -1001, "short a (transposed) not rejected by mfi_hfrk")
    call mfi_hfrk(A, C_mfi, transr='T', info=info_mfi)
    call assert(info_mfi == -1001, "wrong-type transr not rejected by mfi_hfrk")

    call mfi_force_cpu()
end subroutine
subroutine test_zhfrk_gpu
    use f77_lapack, only: zhfrk, ztrttf, ztfttr
    use mfi_blas
    use mfi_lapack, only: mfi_hfrk

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3, K = 2, NP = N*(N+1)/2
    complex(REAL64) :: A(N,K), A2(K,N)
    complex(REAL64) :: Cfull(N,N), C_rf(NP), C_mfi(NP), C_orig(NP), C_out(N,N), Expected(N,N)
    real(REAL64) :: alpha, beta, tol
    logical :: ok
    integer :: info, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    alpha = 2.0_wp
    beta = 0.5_wp
    do j = 1, K
        do i = 1, N
            A(i,j) = real(i + j, wp) - 0.5_wp
            A2(j,i) = A(i,j) + 0.25_wp
        end do
    end do
    A(1,2) = cmplx(real(A(1,2), wp), 0.5_wp, wp)
    A2(2,1) = conjg(A(1,2))

    ! Symmetric (Hermitian) reference matrix, converted to RFP
    Cfull = 0.0_wp
    do j = 1, N
        do i = 1, j
            Cfull(i,j) = real(2*i + 3*j, wp)
            Cfull(j,i) = Cfull(i,j)
        end do
    end do
    Cfull(1,3) = cmplx(1.0_wp, -0.5_wp, wp)
    Cfull(3,1) = conjg(Cfull(1,3))
    call ztrttf('N', 'U', N, Cfull, N, C_rf, info)
    call assert(info == 0, "trttf failed")
    C_orig = C_rf

    ! trans = 'N'
    C_mfi = C_rf
    call zhfrk('N', 'U', 'N', N, K, alpha, A, N, beta, C_rf)
    call mfi_hfrk(A, C_mfi, alpha, beta, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(C_mfi - C_rf) <= tol * max(1.0_wp, maxval(abs(C_rf)))), &
        "different results for mfi_hfrk")

    ! Independent check in full storage
    call ztfttr('N', 'U', N, C_mfi, C_out, N, info)
    call assert(info == 0, "tfttr failed")
    Expected = alpha * matmul(A, conjg(transpose(A))) + beta * Cfull
    ok = .true.
    do j = 1, N
        do i = 1, j
            ok = ok .and. abs(C_out(i,j) - Expected(i,j)) <= &
                tol * max(1.0_wp, maxval(abs(Expected)))
        end do
    end do
    call assert(ok, "mfi_hfrk: wrong rank-k update")

    ! trans = 'T' (real) / 'C' (complex)
    C_rf = C_orig
    C_mfi = C_orig
    call zhfrk('N', 'U', 'C', N, K, alpha, A2, K, beta, C_rf)
    call mfi_hfrk(A2, C_mfi, alpha, beta, trans='C', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(C_mfi - C_rf) <= tol * max(1.0_wp, maxval(abs(C_rf)))), &
        "different results for mfi_hfrk (trans)")

    ! Defaults: alpha = beta = 1, transr = 'N', uplo = 'U', trans = 'N'
    C_rf = C_orig
    C_mfi = C_orig
    call zhfrk('N', 'U', 'N', N, K, 1.0_wp, A, N, 1.0_wp, C_rf)
    call mfi_hfrk(A, C_mfi, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(C_mfi - C_rf) <= tol * max(1.0_wp, maxval(abs(C_rf)))), &
        "different results for mfi_hfrk (defaults)")

    ! Transposed RFP storage, lower triangle
    C_rf = C_orig
    C_mfi = C_orig
    call zhfrk('C', 'L', 'N', N, K, alpha, A, N, beta, C_rf)
    call mfi_hfrk(A, C_mfi, alpha, beta, transr='C', uplo='L', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(C_mfi - C_rf) <= tol * max(1.0_wp, maxval(abs(C_rf)))), &
        "different results for mfi_hfrk (transr, uplo)")

    ! n = 0
    call mfi_hfrk(A(1:0,1:0), C_mfi(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_hfrk")

    ! Error paths
    call mfi_hfrk(A(1:N-1,:), C_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short a not rejected by mfi_hfrk")
    call mfi_hfrk(A, C_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_hfrk")
    call mfi_hfrk(A, C_mfi, trans='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid trans not rejected by mfi_hfrk")
    call mfi_hfrk(A2(1:K,1:N-1), C_mfi, trans='C', info=info_mfi)
    call assert(info_mfi == -1001, "short a (transposed) not rejected by mfi_hfrk")
    call mfi_hfrk(A, C_mfi, transr='T', info=info_mfi)
    call assert(info_mfi == -1001, "wrong-type transr not rejected by mfi_hfrk")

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


