  program test_trcon_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: strcon, dtrcon, ctrcon, ztrcon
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
 call test_strcon_gpu 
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
        "testing [31ms[0m mfi_trcon ([32mGPU[0m) against [31mstrcon[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dtrcon_gpu 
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
        "testing [32md[0m mfi_trcon ([32mGPU[0m) against [32mdtrcon[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ctrcon_gpu 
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
        "testing [34mc[0m mfi_trcon ([32mGPU[0m) against [34mctrcon[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ztrcon_gpu 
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
        "testing [33mz[0m mfi_trcon ([32mGPU[0m) against [33mztrcon[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_strcon_gpu
    use f77_lapack, only: strcon, f77_trcon
    use mfi_blas
    use mfi_lapack, only: mfi_trcon, mfi_strcon

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    real(REAL32) :: A(N,N)
    real(REAL32) :: work(3*N)
    real(REAL32) :: rcond_rf, rcond_mfi
    integer :: iwork(N)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Non-symmetric upper triangular matrix
    A = 0.0_wp
    A(1,1) = 2.0_wp; A(2,2) = 3.0_wp; A(3,3) = 6.0_wp
    A(1,2) = 1.0_wp; A(1,3) = 4.0_wp; A(2,3) = 5.0_wp

    ! 1-norm (specific entry points)
    call strcon('1', 'U', 'N', N, A, N, rcond_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 strcon failed")
    call mfi_strcon(A, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_strcon")

    ! Infinity-norm (generic entry points)
    call f77_trcon('I', 'U', 'N', N, A, N, rcond_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 strcon failed for infinity norm")
    call mfi_trcon(A, rcond_mfi, norm='I', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for infinity norm mfi_strcon")

    ! 'O' is the 1-norm
    call strcon('O', 'U', 'N', N, A, N, rcond_rf, work, iwork, info_rf)
    call mfi_trcon(A, rcond_mfi, norm='O', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "norm='O' results differ for mfi_strcon")

    ! Lower triangle with unit diagonal: the diagonal is NOT referenced, so a
    ! non-unit one must still match the reference
    block
        real(REAL32) :: A_L(N,N)
        A_L = transpose(A)
        call strcon('1', 'L', 'U', N, A_L, N, rcond_rf, work, iwork, info_rf)
        call assert(info_rf == 0, "f77 strcon failed for uplo='L', diag='U'")
        call mfi_strcon(A_L, rcond_mfi, uplo='L', diag='U', info=info_mfi)
        call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                    "different results for uplo='L', diag='U' mfi_strcon")
    end block

    ! Invalid arguments are forwarded
    call mfi_trcon(A, rcond_mfi, norm='X', info=info_mfi)
    call assert(info_mfi == -1, "invalid norm not reported by mfi_strcon")
    call mfi_trcon(A, rcond_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -2, "invalid uplo not reported by mfi_strcon")
    call mfi_trcon(A, rcond_mfi, diag='X', info=info_mfi)
    call assert(info_mfi == -3, "invalid diag not reported by mfi_strcon")

    ! n=0 and n=1
    block
        real(REAL32) :: A0(0,0), A1(1,1)
        integer :: info0
        call mfi_trcon(A0, rcond_mfi, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_strcon")
        A1 = 4.0_wp
        call mfi_trcon(A1, rcond_mfi, info=info0)
        call assert(info0 == 0 .and. abs(rcond_mfi - 1.0_wp) < sqrt(epsilon(1.0_wp)), &
                    "n=1 results differ for mfi_strcon")
    end block

    ! Undersized A must be rejected
    block
        real(REAL32) :: A_bad(N-1,N)
        A_bad = 1.0_wp
        call mfi_trcon(A_bad, rcond_mfi, info=info_mfi)
        call assert(info_mfi == -1001, "undersized a not rejected by mfi_strcon")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dtrcon_gpu
    use f77_lapack, only: dtrcon, f77_trcon
    use mfi_blas
    use mfi_lapack, only: mfi_trcon, mfi_dtrcon

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    real(REAL64) :: A(N,N)
    real(REAL64) :: work(3*N)
    real(REAL64) :: rcond_rf, rcond_mfi
    integer :: iwork(N)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Non-symmetric upper triangular matrix
    A = 0.0_wp
    A(1,1) = 2.0_wp; A(2,2) = 3.0_wp; A(3,3) = 6.0_wp
    A(1,2) = 1.0_wp; A(1,3) = 4.0_wp; A(2,3) = 5.0_wp

    ! 1-norm (specific entry points)
    call dtrcon('1', 'U', 'N', N, A, N, rcond_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 dtrcon failed")
    call mfi_dtrcon(A, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_dtrcon")

    ! Infinity-norm (generic entry points)
    call f77_trcon('I', 'U', 'N', N, A, N, rcond_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 dtrcon failed for infinity norm")
    call mfi_trcon(A, rcond_mfi, norm='I', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for infinity norm mfi_dtrcon")

    ! 'O' is the 1-norm
    call dtrcon('O', 'U', 'N', N, A, N, rcond_rf, work, iwork, info_rf)
    call mfi_trcon(A, rcond_mfi, norm='O', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "norm='O' results differ for mfi_dtrcon")

    ! Lower triangle with unit diagonal: the diagonal is NOT referenced, so a
    ! non-unit one must still match the reference
    block
        real(REAL64) :: A_L(N,N)
        A_L = transpose(A)
        call dtrcon('1', 'L', 'U', N, A_L, N, rcond_rf, work, iwork, info_rf)
        call assert(info_rf == 0, "f77 dtrcon failed for uplo='L', diag='U'")
        call mfi_dtrcon(A_L, rcond_mfi, uplo='L', diag='U', info=info_mfi)
        call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                    "different results for uplo='L', diag='U' mfi_dtrcon")
    end block

    ! Invalid arguments are forwarded
    call mfi_trcon(A, rcond_mfi, norm='X', info=info_mfi)
    call assert(info_mfi == -1, "invalid norm not reported by mfi_dtrcon")
    call mfi_trcon(A, rcond_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -2, "invalid uplo not reported by mfi_dtrcon")
    call mfi_trcon(A, rcond_mfi, diag='X', info=info_mfi)
    call assert(info_mfi == -3, "invalid diag not reported by mfi_dtrcon")

    ! n=0 and n=1
    block
        real(REAL64) :: A0(0,0), A1(1,1)
        integer :: info0
        call mfi_trcon(A0, rcond_mfi, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_dtrcon")
        A1 = 4.0_wp
        call mfi_trcon(A1, rcond_mfi, info=info0)
        call assert(info0 == 0 .and. abs(rcond_mfi - 1.0_wp) < sqrt(epsilon(1.0_wp)), &
                    "n=1 results differ for mfi_dtrcon")
    end block

    ! Undersized A must be rejected
    block
        real(REAL64) :: A_bad(N-1,N)
        A_bad = 1.0_wp
        call mfi_trcon(A_bad, rcond_mfi, info=info_mfi)
        call assert(info_mfi == -1001, "undersized a not rejected by mfi_dtrcon")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_ctrcon_gpu
    use f77_lapack, only: ctrcon, f77_trcon
    use mfi_blas
    use mfi_lapack, only: mfi_trcon, mfi_ctrcon

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    complex(REAL32) :: A(N,N)
    complex(REAL32) :: work(3*N)
    real(REAL32) :: rcond_rf, rcond_mfi
    real(REAL32) :: rwork(N)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Non-symmetric upper triangular matrix
    A = 0.0_wp
    A(1,1) = 2.0_wp; A(2,2) = 3.0_wp; A(3,3) = 6.0_wp
    A(1,2) = 1.0_wp; A(1,3) = 4.0_wp; A(2,3) = 5.0_wp

    ! 1-norm (specific entry points)
    call ctrcon('1', 'U', 'N', N, A, N, rcond_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 ctrcon failed")
    call mfi_ctrcon(A, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_ctrcon")

    ! Infinity-norm (generic entry points)
    call f77_trcon('I', 'U', 'N', N, A, N, rcond_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 ctrcon failed for infinity norm")
    call mfi_trcon(A, rcond_mfi, norm='I', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for infinity norm mfi_ctrcon")

    ! 'O' is the 1-norm
    call ctrcon('O', 'U', 'N', N, A, N, rcond_rf, work, rwork, info_rf)
    call mfi_trcon(A, rcond_mfi, norm='O', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "norm='O' results differ for mfi_ctrcon")

    ! Lower triangle with unit diagonal: the diagonal is NOT referenced, so a
    ! non-unit one must still match the reference
    block
        complex(REAL32) :: A_L(N,N)
        A_L = transpose(A)
        call ctrcon('1', 'L', 'U', N, A_L, N, rcond_rf, work, rwork, info_rf)
        call assert(info_rf == 0, "f77 ctrcon failed for uplo='L', diag='U'")
        call mfi_ctrcon(A_L, rcond_mfi, uplo='L', diag='U', info=info_mfi)
        call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                    "different results for uplo='L', diag='U' mfi_ctrcon")
    end block

    ! Invalid arguments are forwarded
    call mfi_trcon(A, rcond_mfi, norm='X', info=info_mfi)
    call assert(info_mfi == -1, "invalid norm not reported by mfi_ctrcon")
    call mfi_trcon(A, rcond_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -2, "invalid uplo not reported by mfi_ctrcon")
    call mfi_trcon(A, rcond_mfi, diag='X', info=info_mfi)
    call assert(info_mfi == -3, "invalid diag not reported by mfi_ctrcon")

    ! n=0 and n=1
    block
        complex(REAL32) :: A0(0,0), A1(1,1)
        integer :: info0
        call mfi_trcon(A0, rcond_mfi, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_ctrcon")
        A1 = 4.0_wp
        call mfi_trcon(A1, rcond_mfi, info=info0)
        call assert(info0 == 0 .and. abs(rcond_mfi - 1.0_wp) < sqrt(epsilon(1.0_wp)), &
                    "n=1 results differ for mfi_ctrcon")
    end block

    ! Undersized A must be rejected
    block
        complex(REAL32) :: A_bad(N-1,N)
        A_bad = 1.0_wp
        call mfi_trcon(A_bad, rcond_mfi, info=info_mfi)
        call assert(info_mfi == -1001, "undersized a not rejected by mfi_ctrcon")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_ztrcon_gpu
    use f77_lapack, only: ztrcon, f77_trcon
    use mfi_blas
    use mfi_lapack, only: mfi_trcon, mfi_ztrcon

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    complex(REAL64) :: A(N,N)
    complex(REAL64) :: work(3*N)
    real(REAL64) :: rcond_rf, rcond_mfi
    real(REAL64) :: rwork(N)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Non-symmetric upper triangular matrix
    A = 0.0_wp
    A(1,1) = 2.0_wp; A(2,2) = 3.0_wp; A(3,3) = 6.0_wp
    A(1,2) = 1.0_wp; A(1,3) = 4.0_wp; A(2,3) = 5.0_wp

    ! 1-norm (specific entry points)
    call ztrcon('1', 'U', 'N', N, A, N, rcond_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 ztrcon failed")
    call mfi_ztrcon(A, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_ztrcon")

    ! Infinity-norm (generic entry points)
    call f77_trcon('I', 'U', 'N', N, A, N, rcond_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 ztrcon failed for infinity norm")
    call mfi_trcon(A, rcond_mfi, norm='I', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for infinity norm mfi_ztrcon")

    ! 'O' is the 1-norm
    call ztrcon('O', 'U', 'N', N, A, N, rcond_rf, work, rwork, info_rf)
    call mfi_trcon(A, rcond_mfi, norm='O', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "norm='O' results differ for mfi_ztrcon")

    ! Lower triangle with unit diagonal: the diagonal is NOT referenced, so a
    ! non-unit one must still match the reference
    block
        complex(REAL64) :: A_L(N,N)
        A_L = transpose(A)
        call ztrcon('1', 'L', 'U', N, A_L, N, rcond_rf, work, rwork, info_rf)
        call assert(info_rf == 0, "f77 ztrcon failed for uplo='L', diag='U'")
        call mfi_ztrcon(A_L, rcond_mfi, uplo='L', diag='U', info=info_mfi)
        call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                    "different results for uplo='L', diag='U' mfi_ztrcon")
    end block

    ! Invalid arguments are forwarded
    call mfi_trcon(A, rcond_mfi, norm='X', info=info_mfi)
    call assert(info_mfi == -1, "invalid norm not reported by mfi_ztrcon")
    call mfi_trcon(A, rcond_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -2, "invalid uplo not reported by mfi_ztrcon")
    call mfi_trcon(A, rcond_mfi, diag='X', info=info_mfi)
    call assert(info_mfi == -3, "invalid diag not reported by mfi_ztrcon")

    ! n=0 and n=1
    block
        complex(REAL64) :: A0(0,0), A1(1,1)
        integer :: info0
        call mfi_trcon(A0, rcond_mfi, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_ztrcon")
        A1 = 4.0_wp
        call mfi_trcon(A1, rcond_mfi, info=info0)
        call assert(info0 == 0 .and. abs(rcond_mfi - 1.0_wp) < sqrt(epsilon(1.0_wp)), &
                    "n=1 results differ for mfi_ztrcon")
    end block

    ! Undersized A must be rejected
    block
        complex(REAL64) :: A_bad(N-1,N)
        A_bad = 1.0_wp
        call mfi_trcon(A_bad, rcond_mfi, info=info_mfi)
        call assert(info_mfi == -1001, "undersized a not rejected by mfi_ztrcon")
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


