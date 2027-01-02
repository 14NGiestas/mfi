  program test_ppcon_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sppcon, dppcon, cppcon, zppcon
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
 call test_sppcon_gpu 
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
        "testing [31ms[0m mfi_ppcon ([32mGPU[0m) against [31msppcon[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dppcon_gpu 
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
        "testing [32md[0m mfi_ppcon ([32mGPU[0m) against [32mdppcon[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cppcon_gpu 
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
        "testing [34mc[0m mfi_ppcon ([32mGPU[0m) against [34mcppcon[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zppcon_gpu 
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
        "testing [33mz[0m mfi_ppcon ([32mGPU[0m) against [33mzppcon[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sppcon_gpu
    use f77_lapack, only: sppcon, spptrf
    use mfi_blas
    use mfi_lapack, only: mfi_ppcon, mfi_sppcon

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3, NP = N*(N+1)/2
    real(REAL32) :: A(N,N), AP(NP), AP_rf(NP), AP_mfi(NP)
    real(REAL32) :: anorm, rcond, rcond_rf, rcond_mfi
    real(REAL32) :: col_sum
    integer :: info, info_rf, info_mfi, i, j, k
    real(REAL32), allocatable :: work(:)
    integer, allocatable :: iwork(:)

    call mfi_force_gpu()

    ! Positive definite Hermitian/symmetric matrix
    A = reshape([4.0_wp, 1.0_wp, 1.0_wp, &
                 1.0_wp, 4.0_wp, 1.0_wp, &
                 1.0_wp, 1.0_wp, 4.0_wp], [N,N])

    ! 1-norm of A (maximum absolute column sum)
    anorm = 0.0_wp
    do j = 1, N
        col_sum = 0.0_wp
        do i = 1, N
            col_sum = col_sum + abs(A(i,j))
        end do
        if (col_sum > anorm) anorm = col_sum
    end do

    ! Upper packed storage
    k = 0
    do j = 1, N
        do i = 1, j
            k = k + 1
            AP(k) = A(i,j)
        end do
    end do

    AP_rf = AP
    call spptrf('U', N, AP_rf, info)
    call assert(info == 0, "spptrf failed (upper)")

    allocate(work(3*N))
    allocate(iwork(N))
    call sppcon('U', N, AP_rf, anorm, rcond, work, iwork, info)
    if (allocated(work)) deallocate(work)
    if (allocated(iwork)) deallocate(iwork)
    rcond_rf = rcond
    info_rf = info
    call assert(info_rf == 0, "f77 sppcon failed (upper)")
    call assert(rcond_rf > 0.0_wp .and. rcond_rf <= 1.0_wp, "unexpected rcond from f77 sppcon")

    AP_mfi = AP
    call spptrf('U', N, AP_mfi, info)
    call mfi_sppcon(AP_mfi, anorm, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < 1e-3_wp, &
                "different results for mfi_sppcon (upper)")

    AP_mfi = AP
    call spptrf('U', N, AP_mfi, info)
    call mfi_ppcon(AP_mfi, anorm, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < 1e-3_wp, &
                "different results for mfi_ppcon (upper)")

    ! Lower packed storage
    k = 0
    do j = 1, N
        do i = j, N
            k = k + 1
            AP(k) = A(i,j)
        end do
    end do

    AP_rf = AP
    call spptrf('L', N, AP_rf, info)
    call assert(info == 0, "spptrf failed (lower)")

    allocate(work(3*N))
    allocate(iwork(N))
    call sppcon('L', N, AP_rf, anorm, rcond, work, iwork, info)
    if (allocated(work)) deallocate(work)
    if (allocated(iwork)) deallocate(iwork)
    rcond_rf = rcond
    info_rf = info
    call assert(info_rf == 0, "f77 sppcon failed (lower)")

    AP_mfi = AP
    call spptrf('L', N, AP_mfi, info)
    call mfi_sppcon(AP_mfi, anorm, rcond_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < 1e-3_wp, &
                "different results for mfi_sppcon (lower)")

    ! n=0 and invalid uplo
    block
        real(REAL32) :: AP0(0)
        integer :: info0
        real(REAL32) :: rcond0
        call mfi_sppcon(AP0, 0.0_wp, rcond0, info=info0)
        call assert(info0 == 0 .and. abs(rcond0 - 1.0_wp) < 1e-6_wp, "n=0 should succeed for mfi_sppcon")
        AP_mfi = AP
        call mfi_sppcon(AP_mfi, anorm, rcond_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_sppcon")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dppcon_gpu
    use f77_lapack, only: dppcon, dpptrf
    use mfi_blas
    use mfi_lapack, only: mfi_ppcon, mfi_dppcon

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3, NP = N*(N+1)/2
    real(REAL64) :: A(N,N), AP(NP), AP_rf(NP), AP_mfi(NP)
    real(REAL64) :: anorm, rcond, rcond_rf, rcond_mfi
    real(REAL64) :: col_sum
    integer :: info, info_rf, info_mfi, i, j, k
    real(REAL64), allocatable :: work(:)
    integer, allocatable :: iwork(:)

    call mfi_force_gpu()

    ! Positive definite Hermitian/symmetric matrix
    A = reshape([4.0_wp, 1.0_wp, 1.0_wp, &
                 1.0_wp, 4.0_wp, 1.0_wp, &
                 1.0_wp, 1.0_wp, 4.0_wp], [N,N])

    ! 1-norm of A (maximum absolute column sum)
    anorm = 0.0_wp
    do j = 1, N
        col_sum = 0.0_wp
        do i = 1, N
            col_sum = col_sum + abs(A(i,j))
        end do
        if (col_sum > anorm) anorm = col_sum
    end do

    ! Upper packed storage
    k = 0
    do j = 1, N
        do i = 1, j
            k = k + 1
            AP(k) = A(i,j)
        end do
    end do

    AP_rf = AP
    call dpptrf('U', N, AP_rf, info)
    call assert(info == 0, "dpptrf failed (upper)")

    allocate(work(3*N))
    allocate(iwork(N))
    call dppcon('U', N, AP_rf, anorm, rcond, work, iwork, info)
    if (allocated(work)) deallocate(work)
    if (allocated(iwork)) deallocate(iwork)
    rcond_rf = rcond
    info_rf = info
    call assert(info_rf == 0, "f77 dppcon failed (upper)")
    call assert(rcond_rf > 0.0_wp .and. rcond_rf <= 1.0_wp, "unexpected rcond from f77 dppcon")

    AP_mfi = AP
    call dpptrf('U', N, AP_mfi, info)
    call mfi_dppcon(AP_mfi, anorm, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < 1e-3_wp, &
                "different results for mfi_dppcon (upper)")

    AP_mfi = AP
    call dpptrf('U', N, AP_mfi, info)
    call mfi_ppcon(AP_mfi, anorm, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < 1e-3_wp, &
                "different results for mfi_ppcon (upper)")

    ! Lower packed storage
    k = 0
    do j = 1, N
        do i = j, N
            k = k + 1
            AP(k) = A(i,j)
        end do
    end do

    AP_rf = AP
    call dpptrf('L', N, AP_rf, info)
    call assert(info == 0, "dpptrf failed (lower)")

    allocate(work(3*N))
    allocate(iwork(N))
    call dppcon('L', N, AP_rf, anorm, rcond, work, iwork, info)
    if (allocated(work)) deallocate(work)
    if (allocated(iwork)) deallocate(iwork)
    rcond_rf = rcond
    info_rf = info
    call assert(info_rf == 0, "f77 dppcon failed (lower)")

    AP_mfi = AP
    call dpptrf('L', N, AP_mfi, info)
    call mfi_dppcon(AP_mfi, anorm, rcond_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < 1e-3_wp, &
                "different results for mfi_dppcon (lower)")

    ! n=0 and invalid uplo
    block
        real(REAL64) :: AP0(0)
        integer :: info0
        real(REAL64) :: rcond0
        call mfi_dppcon(AP0, 0.0_wp, rcond0, info=info0)
        call assert(info0 == 0 .and. abs(rcond0 - 1.0_wp) < 1e-6_wp, "n=0 should succeed for mfi_dppcon")
        AP_mfi = AP
        call mfi_dppcon(AP_mfi, anorm, rcond_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_dppcon")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_cppcon_gpu
    use f77_lapack, only: cppcon, cpptrf
    use mfi_blas
    use mfi_lapack, only: mfi_ppcon, mfi_cppcon

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3, NP = N*(N+1)/2
    complex(REAL32) :: A(N,N), AP(NP), AP_rf(NP), AP_mfi(NP)
    real(REAL32) :: anorm, rcond, rcond_rf, rcond_mfi
    real(REAL32) :: col_sum
    integer :: info, info_rf, info_mfi, i, j, k
    complex(REAL32), allocatable :: work(:)
    real(REAL32), allocatable :: rwork(:)

    call mfi_force_gpu()

    ! Positive definite Hermitian/symmetric matrix
    A = reshape([4.0_wp, 1.0_wp, 1.0_wp, &
                 1.0_wp, 4.0_wp, 1.0_wp, &
                 1.0_wp, 1.0_wp, 4.0_wp], [N,N])
    A(1,2) = cmplx(1.0_wp, 0.5_wp, wp)
    A(2,1) = cmplx(1.0_wp,-0.5_wp, wp)
    A(1,3) = cmplx(1.0_wp,-0.2_wp, wp)
    A(3,1) = cmplx(1.0_wp, 0.2_wp, wp)
    A(2,3) = cmplx(0.5_wp, 0.3_wp, wp)
    A(3,2) = cmplx(0.5_wp,-0.3_wp, wp)

    ! 1-norm of A (maximum absolute column sum)
    anorm = 0.0_wp
    do j = 1, N
        col_sum = 0.0_wp
        do i = 1, N
            col_sum = col_sum + abs(A(i,j))
        end do
        if (col_sum > anorm) anorm = col_sum
    end do

    ! Upper packed storage
    k = 0
    do j = 1, N
        do i = 1, j
            k = k + 1
            AP(k) = A(i,j)
        end do
    end do

    AP_rf = AP
    call cpptrf('U', N, AP_rf, info)
    call assert(info == 0, "cpptrf failed (upper)")

    allocate(work(2*N))
    allocate(rwork(N))
    call cppcon('U', N, AP_rf, anorm, rcond, work, rwork, info)
    if (allocated(work)) deallocate(work)
    if (allocated(rwork)) deallocate(rwork)
    rcond_rf = rcond
    info_rf = info
    call assert(info_rf == 0, "f77 cppcon failed (upper)")
    call assert(rcond_rf > 0.0_wp .and. rcond_rf <= 1.0_wp, "unexpected rcond from f77 cppcon")

    AP_mfi = AP
    call cpptrf('U', N, AP_mfi, info)
    call mfi_cppcon(AP_mfi, anorm, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < 1e-3_wp, &
                "different results for mfi_cppcon (upper)")

    AP_mfi = AP
    call cpptrf('U', N, AP_mfi, info)
    call mfi_ppcon(AP_mfi, anorm, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < 1e-3_wp, &
                "different results for mfi_ppcon (upper)")

    ! Lower packed storage
    k = 0
    do j = 1, N
        do i = j, N
            k = k + 1
            AP(k) = A(i,j)
        end do
    end do

    AP_rf = AP
    call cpptrf('L', N, AP_rf, info)
    call assert(info == 0, "cpptrf failed (lower)")

    allocate(work(2*N))
    allocate(rwork(N))
    call cppcon('L', N, AP_rf, anorm, rcond, work, rwork, info)
    if (allocated(work)) deallocate(work)
    if (allocated(rwork)) deallocate(rwork)
    rcond_rf = rcond
    info_rf = info
    call assert(info_rf == 0, "f77 cppcon failed (lower)")

    AP_mfi = AP
    call cpptrf('L', N, AP_mfi, info)
    call mfi_cppcon(AP_mfi, anorm, rcond_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < 1e-3_wp, &
                "different results for mfi_cppcon (lower)")

    ! n=0 and invalid uplo
    block
        complex(REAL32) :: AP0(0)
        integer :: info0
        real(REAL32) :: rcond0
        call mfi_cppcon(AP0, 0.0_wp, rcond0, info=info0)
        call assert(info0 == 0 .and. abs(rcond0 - 1.0_wp) < 1e-6_wp, "n=0 should succeed for mfi_cppcon")
        AP_mfi = AP
        call mfi_cppcon(AP_mfi, anorm, rcond_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_cppcon")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zppcon_gpu
    use f77_lapack, only: zppcon, zpptrf
    use mfi_blas
    use mfi_lapack, only: mfi_ppcon, mfi_zppcon

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3, NP = N*(N+1)/2
    complex(REAL64) :: A(N,N), AP(NP), AP_rf(NP), AP_mfi(NP)
    real(REAL64) :: anorm, rcond, rcond_rf, rcond_mfi
    real(REAL64) :: col_sum
    integer :: info, info_rf, info_mfi, i, j, k
    complex(REAL64), allocatable :: work(:)
    real(REAL64), allocatable :: rwork(:)

    call mfi_force_gpu()

    ! Positive definite Hermitian/symmetric matrix
    A = reshape([4.0_wp, 1.0_wp, 1.0_wp, &
                 1.0_wp, 4.0_wp, 1.0_wp, &
                 1.0_wp, 1.0_wp, 4.0_wp], [N,N])
    A(1,2) = cmplx(1.0_wp, 0.5_wp, wp)
    A(2,1) = cmplx(1.0_wp,-0.5_wp, wp)
    A(1,3) = cmplx(1.0_wp,-0.2_wp, wp)
    A(3,1) = cmplx(1.0_wp, 0.2_wp, wp)
    A(2,3) = cmplx(0.5_wp, 0.3_wp, wp)
    A(3,2) = cmplx(0.5_wp,-0.3_wp, wp)

    ! 1-norm of A (maximum absolute column sum)
    anorm = 0.0_wp
    do j = 1, N
        col_sum = 0.0_wp
        do i = 1, N
            col_sum = col_sum + abs(A(i,j))
        end do
        if (col_sum > anorm) anorm = col_sum
    end do

    ! Upper packed storage
    k = 0
    do j = 1, N
        do i = 1, j
            k = k + 1
            AP(k) = A(i,j)
        end do
    end do

    AP_rf = AP
    call zpptrf('U', N, AP_rf, info)
    call assert(info == 0, "zpptrf failed (upper)")

    allocate(work(2*N))
    allocate(rwork(N))
    call zppcon('U', N, AP_rf, anorm, rcond, work, rwork, info)
    if (allocated(work)) deallocate(work)
    if (allocated(rwork)) deallocate(rwork)
    rcond_rf = rcond
    info_rf = info
    call assert(info_rf == 0, "f77 zppcon failed (upper)")
    call assert(rcond_rf > 0.0_wp .and. rcond_rf <= 1.0_wp, "unexpected rcond from f77 zppcon")

    AP_mfi = AP
    call zpptrf('U', N, AP_mfi, info)
    call mfi_zppcon(AP_mfi, anorm, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < 1e-3_wp, &
                "different results for mfi_zppcon (upper)")

    AP_mfi = AP
    call zpptrf('U', N, AP_mfi, info)
    call mfi_ppcon(AP_mfi, anorm, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < 1e-3_wp, &
                "different results for mfi_ppcon (upper)")

    ! Lower packed storage
    k = 0
    do j = 1, N
        do i = j, N
            k = k + 1
            AP(k) = A(i,j)
        end do
    end do

    AP_rf = AP
    call zpptrf('L', N, AP_rf, info)
    call assert(info == 0, "zpptrf failed (lower)")

    allocate(work(2*N))
    allocate(rwork(N))
    call zppcon('L', N, AP_rf, anorm, rcond, work, rwork, info)
    if (allocated(work)) deallocate(work)
    if (allocated(rwork)) deallocate(rwork)
    rcond_rf = rcond
    info_rf = info
    call assert(info_rf == 0, "f77 zppcon failed (lower)")

    AP_mfi = AP
    call zpptrf('L', N, AP_mfi, info)
    call mfi_zppcon(AP_mfi, anorm, rcond_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < 1e-3_wp, &
                "different results for mfi_zppcon (lower)")

    ! n=0 and invalid uplo
    block
        complex(REAL64) :: AP0(0)
        integer :: info0
        real(REAL64) :: rcond0
        call mfi_zppcon(AP0, 0.0_wp, rcond0, info=info0)
        call assert(info0 == 0 .and. abs(rcond0 - 1.0_wp) < 1e-6_wp, "n=0 should succeed for mfi_zppcon")
        AP_mfi = AP
        call mfi_zppcon(AP_mfi, anorm, rcond_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_zppcon")
    end block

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


