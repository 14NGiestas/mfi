  program test_tpcon_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: stpcon, dtpcon, ctpcon, ztpcon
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
 call test_stpcon_gpu 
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
        "testing [31ms[0m mfi_tpcon ([32mGPU[0m) against [31mstpcon[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dtpcon_gpu 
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
        "testing [32md[0m mfi_tpcon ([32mGPU[0m) against [32mdtpcon[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ctpcon_gpu 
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
        "testing [34mc[0m mfi_tpcon ([32mGPU[0m) against [34mctpcon[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ztpcon_gpu 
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
        "testing [33mz[0m mfi_tpcon ([32mGPU[0m) against [33mztpcon[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_stpcon_gpu
    use f77_lapack, only: stpcon, f77_tpcon
    use mfi_blas
    use mfi_lapack, only: mfi_tpcon, mfi_stpcon

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    real(REAL32) :: A(N,N), AP(N*(N+1)/2)
    real(REAL32) :: work(3*N)
    real(REAL32) :: rcond_rf, rcond_mfi
    integer :: iwork(N)
    integer :: info_rf, info_mfi, i, j, k

    call mfi_force_gpu()

    ! Non-symmetric upper triangular matrix
    A = 0.0_wp
    A(1,1) = 2.0_wp; A(2,2) = 3.0_wp; A(3,3) = 6.0_wp
    A(1,2) = 1.0_wp; A(1,3) = 4.0_wp; A(2,3) = 5.0_wp

    ! Pack upper triangle columnwise
    k = 0
    do j = 1, N
        do i = 1, j
            k = k + 1
            AP(k) = A(i,j)
        end do
    end do

    ! 1-norm (specific entry points)
    call stpcon('1', 'U', 'N', N, AP, rcond_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 stpcon failed")
    call mfi_stpcon(AP, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_stpcon")

    ! Infinity-norm (generic entry points)
    call f77_tpcon('I', 'U', 'N', N, AP, rcond_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 stpcon failed for infinity norm")
    call mfi_tpcon(AP, rcond_mfi, norm='I', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for infinity norm mfi_stpcon")

    ! 'O' is the 1-norm
    call stpcon('O', 'U', 'N', N, AP, rcond_rf, work, iwork, info_rf)
    call mfi_tpcon(AP, rcond_mfi, norm='O', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "norm='O' results differ for mfi_stpcon")

    ! Lower triangle with unit diagonal: the diagonal is NOT referenced, so a
    ! non-unit one must still match the reference
    block
        real(REAL32) :: A_L(N,N), AP_L(N*(N+1)/2)
        A_L = transpose(A)
        k = 0
        do j = 1, N
            do i = j, N
                k = k + 1
                AP_L(k) = A_L(i,j)
            end do
        end do
        call stpcon('1', 'L', 'U', N, AP_L, rcond_rf, work, iwork, info_rf)
        call assert(info_rf == 0, "f77 stpcon failed for uplo='L', diag='U'")
        call mfi_stpcon(AP_L, rcond_mfi, uplo='L', diag='U', info=info_mfi)
        call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                    "different results for uplo='L', diag='U' mfi_stpcon")
    end block

    ! Invalid arguments are forwarded
    call mfi_tpcon(AP, rcond_mfi, norm='X', info=info_mfi)
    call assert(info_mfi == -1, "invalid norm not reported by mfi_stpcon")
    call mfi_tpcon(AP, rcond_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -2, "invalid uplo not reported by mfi_stpcon")
    call mfi_tpcon(AP, rcond_mfi, diag='X', info=info_mfi)
    call assert(info_mfi == -3, "invalid diag not reported by mfi_stpcon")

    ! n=0 and n=1
    block
        real(REAL32) :: AP0(0), AP1(1)
        integer :: info0
        call mfi_tpcon(AP0, rcond_mfi, info=info0)
        call assert(info0 == 0 .and. abs(rcond_mfi - 1.0_wp) < sqrt(epsilon(1.0_wp)), &
                    "n=0 should succeed for mfi_stpcon")
        AP1 = 4.0_wp
        call mfi_tpcon(AP1, rcond_mfi, info=info0)
        call assert(info0 == 0 .and. abs(rcond_mfi - 1.0_wp) < sqrt(epsilon(1.0_wp)), &
                    "n=1 results differ for mfi_stpcon")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dtpcon_gpu
    use f77_lapack, only: dtpcon, f77_tpcon
    use mfi_blas
    use mfi_lapack, only: mfi_tpcon, mfi_dtpcon

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    real(REAL64) :: A(N,N), AP(N*(N+1)/2)
    real(REAL64) :: work(3*N)
    real(REAL64) :: rcond_rf, rcond_mfi
    integer :: iwork(N)
    integer :: info_rf, info_mfi, i, j, k

    call mfi_force_gpu()

    ! Non-symmetric upper triangular matrix
    A = 0.0_wp
    A(1,1) = 2.0_wp; A(2,2) = 3.0_wp; A(3,3) = 6.0_wp
    A(1,2) = 1.0_wp; A(1,3) = 4.0_wp; A(2,3) = 5.0_wp

    ! Pack upper triangle columnwise
    k = 0
    do j = 1, N
        do i = 1, j
            k = k + 1
            AP(k) = A(i,j)
        end do
    end do

    ! 1-norm (specific entry points)
    call dtpcon('1', 'U', 'N', N, AP, rcond_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 dtpcon failed")
    call mfi_dtpcon(AP, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_dtpcon")

    ! Infinity-norm (generic entry points)
    call f77_tpcon('I', 'U', 'N', N, AP, rcond_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 dtpcon failed for infinity norm")
    call mfi_tpcon(AP, rcond_mfi, norm='I', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for infinity norm mfi_dtpcon")

    ! 'O' is the 1-norm
    call dtpcon('O', 'U', 'N', N, AP, rcond_rf, work, iwork, info_rf)
    call mfi_tpcon(AP, rcond_mfi, norm='O', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "norm='O' results differ for mfi_dtpcon")

    ! Lower triangle with unit diagonal: the diagonal is NOT referenced, so a
    ! non-unit one must still match the reference
    block
        real(REAL64) :: A_L(N,N), AP_L(N*(N+1)/2)
        A_L = transpose(A)
        k = 0
        do j = 1, N
            do i = j, N
                k = k + 1
                AP_L(k) = A_L(i,j)
            end do
        end do
        call dtpcon('1', 'L', 'U', N, AP_L, rcond_rf, work, iwork, info_rf)
        call assert(info_rf == 0, "f77 dtpcon failed for uplo='L', diag='U'")
        call mfi_dtpcon(AP_L, rcond_mfi, uplo='L', diag='U', info=info_mfi)
        call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                    "different results for uplo='L', diag='U' mfi_dtpcon")
    end block

    ! Invalid arguments are forwarded
    call mfi_tpcon(AP, rcond_mfi, norm='X', info=info_mfi)
    call assert(info_mfi == -1, "invalid norm not reported by mfi_dtpcon")
    call mfi_tpcon(AP, rcond_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -2, "invalid uplo not reported by mfi_dtpcon")
    call mfi_tpcon(AP, rcond_mfi, diag='X', info=info_mfi)
    call assert(info_mfi == -3, "invalid diag not reported by mfi_dtpcon")

    ! n=0 and n=1
    block
        real(REAL64) :: AP0(0), AP1(1)
        integer :: info0
        call mfi_tpcon(AP0, rcond_mfi, info=info0)
        call assert(info0 == 0 .and. abs(rcond_mfi - 1.0_wp) < sqrt(epsilon(1.0_wp)), &
                    "n=0 should succeed for mfi_dtpcon")
        AP1 = 4.0_wp
        call mfi_tpcon(AP1, rcond_mfi, info=info0)
        call assert(info0 == 0 .and. abs(rcond_mfi - 1.0_wp) < sqrt(epsilon(1.0_wp)), &
                    "n=1 results differ for mfi_dtpcon")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_ctpcon_gpu
    use f77_lapack, only: ctpcon, f77_tpcon
    use mfi_blas
    use mfi_lapack, only: mfi_tpcon, mfi_ctpcon

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    complex(REAL32) :: A(N,N), AP(N*(N+1)/2)
    complex(REAL32) :: work(3*N)
    real(REAL32) :: rcond_rf, rcond_mfi
    real(REAL32) :: rwork(N)
    integer :: info_rf, info_mfi, i, j, k

    call mfi_force_gpu()

    ! Non-symmetric upper triangular matrix
    A = 0.0_wp
    A(1,1) = 2.0_wp; A(2,2) = 3.0_wp; A(3,3) = 6.0_wp
    A(1,2) = 1.0_wp; A(1,3) = 4.0_wp; A(2,3) = 5.0_wp

    ! Pack upper triangle columnwise
    k = 0
    do j = 1, N
        do i = 1, j
            k = k + 1
            AP(k) = A(i,j)
        end do
    end do

    ! 1-norm (specific entry points)
    call ctpcon('1', 'U', 'N', N, AP, rcond_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 ctpcon failed")
    call mfi_ctpcon(AP, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_ctpcon")

    ! Infinity-norm (generic entry points)
    call f77_tpcon('I', 'U', 'N', N, AP, rcond_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 ctpcon failed for infinity norm")
    call mfi_tpcon(AP, rcond_mfi, norm='I', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for infinity norm mfi_ctpcon")

    ! 'O' is the 1-norm
    call ctpcon('O', 'U', 'N', N, AP, rcond_rf, work, rwork, info_rf)
    call mfi_tpcon(AP, rcond_mfi, norm='O', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "norm='O' results differ for mfi_ctpcon")

    ! Lower triangle with unit diagonal: the diagonal is NOT referenced, so a
    ! non-unit one must still match the reference
    block
        complex(REAL32) :: A_L(N,N), AP_L(N*(N+1)/2)
        A_L = transpose(A)
        k = 0
        do j = 1, N
            do i = j, N
                k = k + 1
                AP_L(k) = A_L(i,j)
            end do
        end do
        call ctpcon('1', 'L', 'U', N, AP_L, rcond_rf, work, rwork, info_rf)
        call assert(info_rf == 0, "f77 ctpcon failed for uplo='L', diag='U'")
        call mfi_ctpcon(AP_L, rcond_mfi, uplo='L', diag='U', info=info_mfi)
        call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                    "different results for uplo='L', diag='U' mfi_ctpcon")
    end block

    ! Invalid arguments are forwarded
    call mfi_tpcon(AP, rcond_mfi, norm='X', info=info_mfi)
    call assert(info_mfi == -1, "invalid norm not reported by mfi_ctpcon")
    call mfi_tpcon(AP, rcond_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -2, "invalid uplo not reported by mfi_ctpcon")
    call mfi_tpcon(AP, rcond_mfi, diag='X', info=info_mfi)
    call assert(info_mfi == -3, "invalid diag not reported by mfi_ctpcon")

    ! n=0 and n=1
    block
        complex(REAL32) :: AP0(0), AP1(1)
        integer :: info0
        call mfi_tpcon(AP0, rcond_mfi, info=info0)
        call assert(info0 == 0 .and. abs(rcond_mfi - 1.0_wp) < sqrt(epsilon(1.0_wp)), &
                    "n=0 should succeed for mfi_ctpcon")
        AP1 = 4.0_wp
        call mfi_tpcon(AP1, rcond_mfi, info=info0)
        call assert(info0 == 0 .and. abs(rcond_mfi - 1.0_wp) < sqrt(epsilon(1.0_wp)), &
                    "n=1 results differ for mfi_ctpcon")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_ztpcon_gpu
    use f77_lapack, only: ztpcon, f77_tpcon
    use mfi_blas
    use mfi_lapack, only: mfi_tpcon, mfi_ztpcon

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    complex(REAL64) :: A(N,N), AP(N*(N+1)/2)
    complex(REAL64) :: work(3*N)
    real(REAL64) :: rcond_rf, rcond_mfi
    real(REAL64) :: rwork(N)
    integer :: info_rf, info_mfi, i, j, k

    call mfi_force_gpu()

    ! Non-symmetric upper triangular matrix
    A = 0.0_wp
    A(1,1) = 2.0_wp; A(2,2) = 3.0_wp; A(3,3) = 6.0_wp
    A(1,2) = 1.0_wp; A(1,3) = 4.0_wp; A(2,3) = 5.0_wp

    ! Pack upper triangle columnwise
    k = 0
    do j = 1, N
        do i = 1, j
            k = k + 1
            AP(k) = A(i,j)
        end do
    end do

    ! 1-norm (specific entry points)
    call ztpcon('1', 'U', 'N', N, AP, rcond_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 ztpcon failed")
    call mfi_ztpcon(AP, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_ztpcon")

    ! Infinity-norm (generic entry points)
    call f77_tpcon('I', 'U', 'N', N, AP, rcond_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 ztpcon failed for infinity norm")
    call mfi_tpcon(AP, rcond_mfi, norm='I', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for infinity norm mfi_ztpcon")

    ! 'O' is the 1-norm
    call ztpcon('O', 'U', 'N', N, AP, rcond_rf, work, rwork, info_rf)
    call mfi_tpcon(AP, rcond_mfi, norm='O', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "norm='O' results differ for mfi_ztpcon")

    ! Lower triangle with unit diagonal: the diagonal is NOT referenced, so a
    ! non-unit one must still match the reference
    block
        complex(REAL64) :: A_L(N,N), AP_L(N*(N+1)/2)
        A_L = transpose(A)
        k = 0
        do j = 1, N
            do i = j, N
                k = k + 1
                AP_L(k) = A_L(i,j)
            end do
        end do
        call ztpcon('1', 'L', 'U', N, AP_L, rcond_rf, work, rwork, info_rf)
        call assert(info_rf == 0, "f77 ztpcon failed for uplo='L', diag='U'")
        call mfi_ztpcon(AP_L, rcond_mfi, uplo='L', diag='U', info=info_mfi)
        call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                    "different results for uplo='L', diag='U' mfi_ztpcon")
    end block

    ! Invalid arguments are forwarded
    call mfi_tpcon(AP, rcond_mfi, norm='X', info=info_mfi)
    call assert(info_mfi == -1, "invalid norm not reported by mfi_ztpcon")
    call mfi_tpcon(AP, rcond_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -2, "invalid uplo not reported by mfi_ztpcon")
    call mfi_tpcon(AP, rcond_mfi, diag='X', info=info_mfi)
    call assert(info_mfi == -3, "invalid diag not reported by mfi_ztpcon")

    ! n=0 and n=1
    block
        complex(REAL64) :: AP0(0), AP1(1)
        integer :: info0
        call mfi_tpcon(AP0, rcond_mfi, info=info0)
        call assert(info0 == 0 .and. abs(rcond_mfi - 1.0_wp) < sqrt(epsilon(1.0_wp)), &
                    "n=0 should succeed for mfi_ztpcon")
        AP1 = 4.0_wp
        call mfi_tpcon(AP1, rcond_mfi, info=info0)
        call assert(info0 == 0 .and. abs(rcond_mfi - 1.0_wp) < sqrt(epsilon(1.0_wp)), &
                    "n=1 results differ for mfi_ztpcon")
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


