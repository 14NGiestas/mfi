  program test_trttf_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: strttf, dtrttf, ctrttf, ztrttf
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
 call test_strttf_gpu 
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
        "testing [31ms[0m mfi_trttf ([32mGPU[0m) against [31mstrttf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dtrttf_gpu 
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
        "testing [32md[0m mfi_trttf ([32mGPU[0m) against [32mdtrttf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ctrttf_gpu 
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
        "testing [34mc[0m mfi_trttf ([32mGPU[0m) against [34mctrttf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ztrttf_gpu 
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
        "testing [33mz[0m mfi_trttf ([32mGPU[0m) against [33mztrttf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_strttf_gpu
    use f77_lapack, only: strttf, stfttr
    use mfi_blas
    use mfi_lapack, only: mfi_trttf

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NP = N*(N+1)/2
    real(REAL32) :: A(N,N), A_rf(N,N)
    real(REAL32) :: ARF(NP), ARF_rf(NP), ARF_mfi(NP)
    real(REAL32) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    do j = 1, N
        do i = 1, j
            A(i,j) = real(10*i + j, wp)
        end do
    end do

    ! Reference
    call strttf('N', 'U', N, A, N, ARF_rf, info_rf)
    call assert(info_rf == 0, "f77 strttf failed")

    ! mfi
    call mfi_trttf(A, ARF_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ARF_mfi - ARF_rf) <= tol * max(1.0_wp, maxval(abs(ARF_rf)))), &
        "different results for mfi_trttf")

    ! Round trip through ?tfttr: RFP -> full triangular
    A_rf = 0.0_wp
    call stfttr('N', 'U', N, ARF_mfi, A_rf, N, info)
    call assert(info == 0 .and. all(abs(A_rf - A) <= tol * max(1.0_wp, maxval(abs(A)))), &
        "mfi_trttf: RFP round trip changed the matrix")

    ! Transposed RFP storage
    call strttf('T', 'U', N, A, N, ARF_rf, info_rf)
    call mfi_trttf(A, ARF_mfi, transr='T', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ARF_mfi - ARF_rf) <= tol * max(1.0_wp, maxval(abs(ARF_rf)))), &
        "different results for mfi_trttf (transr = T)")

    ! Lower triangle
    A = 0.0_wp
    do j = 1, N
        do i = j, N
            A(i,j) = real(10*i + j, wp)
        end do
    end do
    call strttf('N', 'L', N, A, N, ARF_rf, info_rf)
    call mfi_trttf(A, ARF_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ARF_mfi - ARF_rf) <= tol * max(1.0_wp, maxval(abs(ARF_rf)))), &
        "different results for mfi_trttf (lower)")

    ! Round trip of the lower triangle
    A_rf = 0.0_wp
    call stfttr('N', 'L', N, ARF_mfi, A_rf, N, info)
    call assert(info == 0 .and. all(abs(A_rf - A) <= tol * max(1.0_wp, maxval(abs(A)))), &
        "mfi_trttf: lower RFP round trip changed the matrix")

    ! Error paths
    call mfi_trttf(A, ARF_mfi(1:NP-1), info=info_mfi)
    call assert(info_mfi == -1001, "short arf not rejected by mfi_trttf")
    call mfi_trttf(A(1:N-1,:), ARF_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short a not rejected by mfi_trttf")
    call mfi_trttf(A(1:0,1:0), ARF_mfi(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_trttf")
    call mfi_trttf(A, ARF_mfi, transr='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid transr not rejected by mfi_trttf")
    call mfi_trttf(A, ARF_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_trttf")

    call mfi_force_cpu()
end subroutine
subroutine test_dtrttf_gpu
    use f77_lapack, only: dtrttf, dtfttr
    use mfi_blas
    use mfi_lapack, only: mfi_trttf

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NP = N*(N+1)/2
    real(REAL64) :: A(N,N), A_rf(N,N)
    real(REAL64) :: ARF(NP), ARF_rf(NP), ARF_mfi(NP)
    real(REAL64) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    do j = 1, N
        do i = 1, j
            A(i,j) = real(10*i + j, wp)
        end do
    end do

    ! Reference
    call dtrttf('N', 'U', N, A, N, ARF_rf, info_rf)
    call assert(info_rf == 0, "f77 dtrttf failed")

    ! mfi
    call mfi_trttf(A, ARF_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ARF_mfi - ARF_rf) <= tol * max(1.0_wp, maxval(abs(ARF_rf)))), &
        "different results for mfi_trttf")

    ! Round trip through ?tfttr: RFP -> full triangular
    A_rf = 0.0_wp
    call dtfttr('N', 'U', N, ARF_mfi, A_rf, N, info)
    call assert(info == 0 .and. all(abs(A_rf - A) <= tol * max(1.0_wp, maxval(abs(A)))), &
        "mfi_trttf: RFP round trip changed the matrix")

    ! Transposed RFP storage
    call dtrttf('T', 'U', N, A, N, ARF_rf, info_rf)
    call mfi_trttf(A, ARF_mfi, transr='T', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ARF_mfi - ARF_rf) <= tol * max(1.0_wp, maxval(abs(ARF_rf)))), &
        "different results for mfi_trttf (transr = T)")

    ! Lower triangle
    A = 0.0_wp
    do j = 1, N
        do i = j, N
            A(i,j) = real(10*i + j, wp)
        end do
    end do
    call dtrttf('N', 'L', N, A, N, ARF_rf, info_rf)
    call mfi_trttf(A, ARF_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ARF_mfi - ARF_rf) <= tol * max(1.0_wp, maxval(abs(ARF_rf)))), &
        "different results for mfi_trttf (lower)")

    ! Round trip of the lower triangle
    A_rf = 0.0_wp
    call dtfttr('N', 'L', N, ARF_mfi, A_rf, N, info)
    call assert(info == 0 .and. all(abs(A_rf - A) <= tol * max(1.0_wp, maxval(abs(A)))), &
        "mfi_trttf: lower RFP round trip changed the matrix")

    ! Error paths
    call mfi_trttf(A, ARF_mfi(1:NP-1), info=info_mfi)
    call assert(info_mfi == -1001, "short arf not rejected by mfi_trttf")
    call mfi_trttf(A(1:N-1,:), ARF_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short a not rejected by mfi_trttf")
    call mfi_trttf(A(1:0,1:0), ARF_mfi(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_trttf")
    call mfi_trttf(A, ARF_mfi, transr='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid transr not rejected by mfi_trttf")
    call mfi_trttf(A, ARF_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_trttf")

    call mfi_force_cpu()
end subroutine
subroutine test_ctrttf_gpu
    use f77_lapack, only: ctrttf, ctfttr
    use mfi_blas
    use mfi_lapack, only: mfi_trttf

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NP = N*(N+1)/2
    complex(REAL32) :: A(N,N), A_rf(N,N)
    complex(REAL32) :: ARF(NP), ARF_rf(NP), ARF_mfi(NP)
    real(REAL32) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    do j = 1, N
        do i = 1, j
            A(i,j) = real(10*i + j, wp)
        end do
    end do
    do j = 1, N
        do i = 1, j
            A(i,j) = cmplx(real(10*i + j, wp), real(i - j, wp), wp)
        end do
    end do

    ! Reference
    call ctrttf('N', 'U', N, A, N, ARF_rf, info_rf)
    call assert(info_rf == 0, "f77 ctrttf failed")

    ! mfi
    call mfi_trttf(A, ARF_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ARF_mfi - ARF_rf) <= tol * max(1.0_wp, maxval(abs(ARF_rf)))), &
        "different results for mfi_trttf")

    ! Round trip through ?tfttr: RFP -> full triangular
    A_rf = 0.0_wp
    call ctfttr('N', 'U', N, ARF_mfi, A_rf, N, info)
    call assert(info == 0 .and. all(abs(A_rf - A) <= tol * max(1.0_wp, maxval(abs(A)))), &
        "mfi_trttf: RFP round trip changed the matrix")

    ! Transposed RFP storage
    call ctrttf('C', 'U', N, A, N, ARF_rf, info_rf)
    call mfi_trttf(A, ARF_mfi, transr='C', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ARF_mfi - ARF_rf) <= tol * max(1.0_wp, maxval(abs(ARF_rf)))), &
        "different results for mfi_trttf (transr = C)")

    ! Lower triangle
    A = 0.0_wp
    do j = 1, N
        do i = j, N
            A(i,j) = real(10*i + j, wp)
        end do
    end do
    call ctrttf('N', 'L', N, A, N, ARF_rf, info_rf)
    call mfi_trttf(A, ARF_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ARF_mfi - ARF_rf) <= tol * max(1.0_wp, maxval(abs(ARF_rf)))), &
        "different results for mfi_trttf (lower)")

    ! Round trip of the lower triangle
    A_rf = 0.0_wp
    call ctfttr('N', 'L', N, ARF_mfi, A_rf, N, info)
    call assert(info == 0 .and. all(abs(A_rf - A) <= tol * max(1.0_wp, maxval(abs(A)))), &
        "mfi_trttf: lower RFP round trip changed the matrix")

    ! Error paths
    call mfi_trttf(A, ARF_mfi(1:NP-1), info=info_mfi)
    call assert(info_mfi == -1001, "short arf not rejected by mfi_trttf")
    call mfi_trttf(A(1:N-1,:), ARF_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short a not rejected by mfi_trttf")
    call mfi_trttf(A(1:0,1:0), ARF_mfi(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_trttf")
    call mfi_trttf(A, ARF_mfi, transr='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid transr not rejected by mfi_trttf")
    call mfi_trttf(A, ARF_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_trttf")

    call mfi_force_cpu()
end subroutine
subroutine test_ztrttf_gpu
    use f77_lapack, only: ztrttf, ztfttr
    use mfi_blas
    use mfi_lapack, only: mfi_trttf

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NP = N*(N+1)/2
    complex(REAL64) :: A(N,N), A_rf(N,N)
    complex(REAL64) :: ARF(NP), ARF_rf(NP), ARF_mfi(NP)
    real(REAL64) :: tol
    integer :: info, info_rf, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    do j = 1, N
        do i = 1, j
            A(i,j) = real(10*i + j, wp)
        end do
    end do
    do j = 1, N
        do i = 1, j
            A(i,j) = cmplx(real(10*i + j, wp), real(i - j, wp), wp)
        end do
    end do

    ! Reference
    call ztrttf('N', 'U', N, A, N, ARF_rf, info_rf)
    call assert(info_rf == 0, "f77 ztrttf failed")

    ! mfi
    call mfi_trttf(A, ARF_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ARF_mfi - ARF_rf) <= tol * max(1.0_wp, maxval(abs(ARF_rf)))), &
        "different results for mfi_trttf")

    ! Round trip through ?tfttr: RFP -> full triangular
    A_rf = 0.0_wp
    call ztfttr('N', 'U', N, ARF_mfi, A_rf, N, info)
    call assert(info == 0 .and. all(abs(A_rf - A) <= tol * max(1.0_wp, maxval(abs(A)))), &
        "mfi_trttf: RFP round trip changed the matrix")

    ! Transposed RFP storage
    call ztrttf('C', 'U', N, A, N, ARF_rf, info_rf)
    call mfi_trttf(A, ARF_mfi, transr='C', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ARF_mfi - ARF_rf) <= tol * max(1.0_wp, maxval(abs(ARF_rf)))), &
        "different results for mfi_trttf (transr = C)")

    ! Lower triangle
    A = 0.0_wp
    do j = 1, N
        do i = j, N
            A(i,j) = real(10*i + j, wp)
        end do
    end do
    call ztrttf('N', 'L', N, A, N, ARF_rf, info_rf)
    call mfi_trttf(A, ARF_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ARF_mfi - ARF_rf) <= tol * max(1.0_wp, maxval(abs(ARF_rf)))), &
        "different results for mfi_trttf (lower)")

    ! Round trip of the lower triangle
    A_rf = 0.0_wp
    call ztfttr('N', 'L', N, ARF_mfi, A_rf, N, info)
    call assert(info == 0 .and. all(abs(A_rf - A) <= tol * max(1.0_wp, maxval(abs(A)))), &
        "mfi_trttf: lower RFP round trip changed the matrix")

    ! Error paths
    call mfi_trttf(A, ARF_mfi(1:NP-1), info=info_mfi)
    call assert(info_mfi == -1001, "short arf not rejected by mfi_trttf")
    call mfi_trttf(A(1:N-1,:), ARF_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short a not rejected by mfi_trttf")
    call mfi_trttf(A(1:0,1:0), ARF_mfi(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_trttf")
    call mfi_trttf(A, ARF_mfi, transr='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid transr not rejected by mfi_trttf")
    call mfi_trttf(A, ARF_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_trttf")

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


