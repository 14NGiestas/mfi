  program test_hpgst_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: chpgst, zhpgst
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
 call test_chpgst_gpu 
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
        "testing [34mc[0m mfi_hpgst ([32mGPU[0m) against [34mchpgst[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zhpgst_gpu 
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
        "testing [33mz[0m mfi_hpgst ([32mGPU[0m) against [33mzhpgst[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_chpgst_gpu
    use f77_lapack, only: chpgst, f77_hpgst, cpptrf
    use mfi_blas
    use mfi_lapack, only: mfi_hpgst, mfi_chpgst

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NP = N*(N+1)/2
    complex(REAL32) :: A(N,N), B(N,N), AP(NP), AP_in(NP), AP_rf(NP), BP(NP), BP_chol(NP)
    real(REAL32) :: tol
    integer :: info_rf, info_mfi, info, itype, i, j, k

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Symmetric/Hermitian A and positive definite B
    A = 0.0_wp
    B = 0.0_wp
    do i = 1, N
        A(i,i) = 10.0_wp + i
        B(i,i) = 2.0_wp + i
        if (i < N) then
            A(i,i+1) = 1.0_wp
            A(i+1,i) = 1.0_wp
            B(i,i+1) = 0.5_wp
            B(i+1,i) = 0.5_wp
        end if
    end do
    A(1,2) = cmplx(1.0_wp, 0.5_wp, wp)
    A(2,1) = conjg(A(1,2))
    ! Pack the upper triangles
    k = 0
    do j = 1, N
        do i = 1, j
            k = k + 1
            AP(k) = A(i,j)
            BP(k) = B(i,j)
        end do
    end do

    ! Upper Cholesky factor of B (packed)
    BP_chol = BP
    call cpptrf('U', N, BP_chol, info)
    call assert(info == 0, "f77 cpptrf failed")

    do itype = 1, 3
        AP_rf = AP
        call chpgst(itype, 'U', N, AP_rf, BP_chol, info_rf)
        call assert(info_rf == 0, "f77 chpgst failed")
        AP_in = AP
        call mfi_hpgst(AP_in, BP_chol, itype=itype, uplo='U', info=info_mfi)
        call assert(info_mfi == info_rf .and. &
            all(abs(AP_in - AP_rf) <= tol * max(1.0_wp, maxval(abs(AP_rf)))), &
            "different results for mfi_hpgst")
    end do

    ! mfi short form (defaults: itype = 1, uplo = 'U')
    AP_rf = AP
    call chpgst(1, 'U', N, AP_rf, BP_chol, info_rf)
    AP_in = AP
    call mfi_chpgst(AP_in, BP_chol, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AP_in - AP_rf) <= tol * max(1.0_wp, maxval(abs(AP_rf)))), &
        "different results for mfi_chpgst")

    ! Lower triangle
    k = 0
    do j = 1, N
        do i = j, N
            k = k + 1
            AP(k) = A(i,j)
            BP(k) = B(i,j)
        end do
    end do
    BP_chol = BP
    call cpptrf('L', N, BP_chol, info)
    call assert(info == 0, "f77 cpptrf failed (uplo = 'L')")
    AP_rf = AP
    call chpgst(1, 'L', N, AP_rf, BP_chol, info_rf)
    call assert(info_rf == 0, "f77 chpgst failed (uplo = 'L')")
    AP_in = AP
    call mfi_hpgst(AP_in, BP_chol, itype=1, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AP_in - AP_rf) <= tol * max(1.0_wp, maxval(abs(AP_rf)))), &
        "different results for mfi_hpgst (uplo = 'L')")

    ! Error paths
    AP_in = AP
    call mfi_hpgst(AP_in, BP_chol, itype=0, info=info_mfi)
    call assert(info_mfi == -1001, "invalid itype not rejected by mfi_hpgst")

    call mfi_hpgst(AP_in, BP_chol, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_hpgst")

    call mfi_hpgst(AP_in, BP_chol(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short bp not rejected by mfi_hpgst")

    call mfi_force_cpu()
end subroutine
subroutine test_zhpgst_gpu
    use f77_lapack, only: zhpgst, f77_hpgst, zpptrf
    use mfi_blas
    use mfi_lapack, only: mfi_hpgst, mfi_zhpgst

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NP = N*(N+1)/2
    complex(REAL64) :: A(N,N), B(N,N), AP(NP), AP_in(NP), AP_rf(NP), BP(NP), BP_chol(NP)
    real(REAL64) :: tol
    integer :: info_rf, info_mfi, info, itype, i, j, k

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))

    ! Symmetric/Hermitian A and positive definite B
    A = 0.0_wp
    B = 0.0_wp
    do i = 1, N
        A(i,i) = 10.0_wp + i
        B(i,i) = 2.0_wp + i
        if (i < N) then
            A(i,i+1) = 1.0_wp
            A(i+1,i) = 1.0_wp
            B(i,i+1) = 0.5_wp
            B(i+1,i) = 0.5_wp
        end if
    end do
    A(1,2) = cmplx(1.0_wp, 0.5_wp, wp)
    A(2,1) = conjg(A(1,2))
    ! Pack the upper triangles
    k = 0
    do j = 1, N
        do i = 1, j
            k = k + 1
            AP(k) = A(i,j)
            BP(k) = B(i,j)
        end do
    end do

    ! Upper Cholesky factor of B (packed)
    BP_chol = BP
    call zpptrf('U', N, BP_chol, info)
    call assert(info == 0, "f77 zpptrf failed")

    do itype = 1, 3
        AP_rf = AP
        call zhpgst(itype, 'U', N, AP_rf, BP_chol, info_rf)
        call assert(info_rf == 0, "f77 zhpgst failed")
        AP_in = AP
        call mfi_hpgst(AP_in, BP_chol, itype=itype, uplo='U', info=info_mfi)
        call assert(info_mfi == info_rf .and. &
            all(abs(AP_in - AP_rf) <= tol * max(1.0_wp, maxval(abs(AP_rf)))), &
            "different results for mfi_hpgst")
    end do

    ! mfi short form (defaults: itype = 1, uplo = 'U')
    AP_rf = AP
    call zhpgst(1, 'U', N, AP_rf, BP_chol, info_rf)
    AP_in = AP
    call mfi_zhpgst(AP_in, BP_chol, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AP_in - AP_rf) <= tol * max(1.0_wp, maxval(abs(AP_rf)))), &
        "different results for mfi_zhpgst")

    ! Lower triangle
    k = 0
    do j = 1, N
        do i = j, N
            k = k + 1
            AP(k) = A(i,j)
            BP(k) = B(i,j)
        end do
    end do
    BP_chol = BP
    call zpptrf('L', N, BP_chol, info)
    call assert(info == 0, "f77 zpptrf failed (uplo = 'L')")
    AP_rf = AP
    call zhpgst(1, 'L', N, AP_rf, BP_chol, info_rf)
    call assert(info_rf == 0, "f77 zhpgst failed (uplo = 'L')")
    AP_in = AP
    call mfi_hpgst(AP_in, BP_chol, itype=1, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(AP_in - AP_rf) <= tol * max(1.0_wp, maxval(abs(AP_rf)))), &
        "different results for mfi_hpgst (uplo = 'L')")

    ! Error paths
    AP_in = AP
    call mfi_hpgst(AP_in, BP_chol, itype=0, info=info_mfi)
    call assert(info_mfi == -1001, "invalid itype not rejected by mfi_hpgst")

    call mfi_hpgst(AP_in, BP_chol, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_hpgst")

    call mfi_hpgst(AP_in, BP_chol(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short bp not rejected by mfi_hpgst")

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


