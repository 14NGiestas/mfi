  program test_tbcon_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: stbcon, dtbcon, ctbcon, ztbcon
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
 call test_stbcon_gpu 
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
        "testing [31ms[0m mfi_tbcon ([32mGPU[0m) against [31mstbcon[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dtbcon_gpu 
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
        "testing [32md[0m mfi_tbcon ([32mGPU[0m) against [32mdtbcon[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ctbcon_gpu 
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
        "testing [34mc[0m mfi_tbcon ([32mGPU[0m) against [34mctbcon[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ztbcon_gpu 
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
        "testing [33mz[0m mfi_tbcon ([32mGPU[0m) against [33mztbcon[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_stbcon_gpu
    use f77_lapack, only: stbcon, f77_tbcon
    use mfi_blas
    use mfi_lapack, only: mfi_tbcon, mfi_stbcon

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, KD = 1
    real(REAL32) :: AB(KD+1,N)
    real(REAL32) :: work(3*N)
    real(REAL32) :: rcond_rf, rcond_mfi
    integer :: iwork(N)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Upper triangular banded matrix (kd=1): diagonal 4, superdiagonal -1
    AB = 0.0_wp
    AB(1,2:N) = -1.0_wp   ! superdiagonal
    AB(2,:)   =  4.0_wp   ! diagonal

    ! 1-norm (specific entry points)
    call stbcon('1', 'U', 'N', N, KD, AB, KD+1, rcond_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 stbcon failed")
    call mfi_stbcon(AB, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_stbcon")

    ! Infinity-norm (generic entry points)
    call f77_tbcon('I', 'U', 'N', N, KD, AB, KD+1, rcond_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 stbcon failed for infinity norm")
    call mfi_tbcon(AB, rcond_mfi, norm='I', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for infinity norm mfi_stbcon")

    ! 'O' is the 1-norm
    call stbcon('O', 'U', 'N', N, KD, AB, KD+1, rcond_rf, work, iwork, info_rf)
    call mfi_tbcon(AB, rcond_mfi, norm='O', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "norm='O' results differ for mfi_stbcon")

    ! Lower triangle with unit diagonal: the diagonal is NOT referenced, so a
    ! non-unit one must still match the reference
    block
        real(REAL32) :: AB_L(KD+1,N)
        AB_L = 0.0_wp
        AB_L(1,:)     = 4.0_wp   ! diagonal
        AB_L(2,1:N-1) = -0.5_wp  ! subdiagonal
        call stbcon('1', 'L', 'U', N, KD, AB_L, KD+1, rcond_rf, work, iwork, info_rf)
        call assert(info_rf == 0, "f77 stbcon failed for uplo='L', diag='U'")
        call mfi_stbcon(AB_L, rcond_mfi, uplo='L', diag='U', info=info_mfi)
        call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                    "different results for uplo='L', diag='U' mfi_stbcon")
    end block

    ! Invalid arguments are forwarded
    call mfi_tbcon(AB, rcond_mfi, norm='X', info=info_mfi)
    call assert(info_mfi == -1, "invalid norm not reported by mfi_stbcon")
    call mfi_tbcon(AB, rcond_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -2, "invalid uplo not reported by mfi_stbcon")
    call mfi_tbcon(AB, rcond_mfi, diag='X', info=info_mfi)
    call assert(info_mfi == -3, "invalid diag not reported by mfi_stbcon")

    ! n=0 and n=1
    block
        real(REAL32) :: AB0(0,0), AB1(1,1)
        integer :: info0
        call mfi_tbcon(AB0, rcond_mfi, info=info0)
        call assert(info0 == 0 .and. abs(rcond_mfi - 1.0_wp) < sqrt(epsilon(1.0_wp)), &
                    "n=0 should succeed for mfi_stbcon")
        AB1 = 4.0_wp
        call mfi_tbcon(AB1, rcond_mfi, info=info0)
        call assert(info0 == 0 .and. abs(rcond_mfi - 1.0_wp) < sqrt(epsilon(1.0_wp)), &
                    "n=1 results differ for mfi_stbcon")
    end block

    ! Empty band with n>0 must be rejected
    block
        real(REAL32) :: AB_bad(0,N)
        integer :: info_bad
        call mfi_tbcon(AB_bad, rcond_mfi, info=info_bad)
        call assert(info_bad == -1001, "empty band with n>0 not rejected by mfi_stbcon")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dtbcon_gpu
    use f77_lapack, only: dtbcon, f77_tbcon
    use mfi_blas
    use mfi_lapack, only: mfi_tbcon, mfi_dtbcon

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, KD = 1
    real(REAL64) :: AB(KD+1,N)
    real(REAL64) :: work(3*N)
    real(REAL64) :: rcond_rf, rcond_mfi
    integer :: iwork(N)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Upper triangular banded matrix (kd=1): diagonal 4, superdiagonal -1
    AB = 0.0_wp
    AB(1,2:N) = -1.0_wp   ! superdiagonal
    AB(2,:)   =  4.0_wp   ! diagonal

    ! 1-norm (specific entry points)
    call dtbcon('1', 'U', 'N', N, KD, AB, KD+1, rcond_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 dtbcon failed")
    call mfi_dtbcon(AB, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_dtbcon")

    ! Infinity-norm (generic entry points)
    call f77_tbcon('I', 'U', 'N', N, KD, AB, KD+1, rcond_rf, work, iwork, info_rf)
    call assert(info_rf == 0, "f77 dtbcon failed for infinity norm")
    call mfi_tbcon(AB, rcond_mfi, norm='I', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for infinity norm mfi_dtbcon")

    ! 'O' is the 1-norm
    call dtbcon('O', 'U', 'N', N, KD, AB, KD+1, rcond_rf, work, iwork, info_rf)
    call mfi_tbcon(AB, rcond_mfi, norm='O', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "norm='O' results differ for mfi_dtbcon")

    ! Lower triangle with unit diagonal: the diagonal is NOT referenced, so a
    ! non-unit one must still match the reference
    block
        real(REAL64) :: AB_L(KD+1,N)
        AB_L = 0.0_wp
        AB_L(1,:)     = 4.0_wp   ! diagonal
        AB_L(2,1:N-1) = -0.5_wp  ! subdiagonal
        call dtbcon('1', 'L', 'U', N, KD, AB_L, KD+1, rcond_rf, work, iwork, info_rf)
        call assert(info_rf == 0, "f77 dtbcon failed for uplo='L', diag='U'")
        call mfi_dtbcon(AB_L, rcond_mfi, uplo='L', diag='U', info=info_mfi)
        call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                    "different results for uplo='L', diag='U' mfi_dtbcon")
    end block

    ! Invalid arguments are forwarded
    call mfi_tbcon(AB, rcond_mfi, norm='X', info=info_mfi)
    call assert(info_mfi == -1, "invalid norm not reported by mfi_dtbcon")
    call mfi_tbcon(AB, rcond_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -2, "invalid uplo not reported by mfi_dtbcon")
    call mfi_tbcon(AB, rcond_mfi, diag='X', info=info_mfi)
    call assert(info_mfi == -3, "invalid diag not reported by mfi_dtbcon")

    ! n=0 and n=1
    block
        real(REAL64) :: AB0(0,0), AB1(1,1)
        integer :: info0
        call mfi_tbcon(AB0, rcond_mfi, info=info0)
        call assert(info0 == 0 .and. abs(rcond_mfi - 1.0_wp) < sqrt(epsilon(1.0_wp)), &
                    "n=0 should succeed for mfi_dtbcon")
        AB1 = 4.0_wp
        call mfi_tbcon(AB1, rcond_mfi, info=info0)
        call assert(info0 == 0 .and. abs(rcond_mfi - 1.0_wp) < sqrt(epsilon(1.0_wp)), &
                    "n=1 results differ for mfi_dtbcon")
    end block

    ! Empty band with n>0 must be rejected
    block
        real(REAL64) :: AB_bad(0,N)
        integer :: info_bad
        call mfi_tbcon(AB_bad, rcond_mfi, info=info_bad)
        call assert(info_bad == -1001, "empty band with n>0 not rejected by mfi_dtbcon")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_ctbcon_gpu
    use f77_lapack, only: ctbcon, f77_tbcon
    use mfi_blas
    use mfi_lapack, only: mfi_tbcon, mfi_ctbcon

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, KD = 1
    complex(REAL32) :: AB(KD+1,N)
    complex(REAL32) :: work(3*N)
    real(REAL32) :: rcond_rf, rcond_mfi
    real(REAL32) :: rwork(N)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Upper triangular banded matrix (kd=1): diagonal 4, superdiagonal -1
    AB = 0.0_wp
    AB(1,2:N) = -1.0_wp   ! superdiagonal
    AB(2,:)   =  4.0_wp   ! diagonal

    ! 1-norm (specific entry points)
    call ctbcon('1', 'U', 'N', N, KD, AB, KD+1, rcond_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 ctbcon failed")
    call mfi_ctbcon(AB, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_ctbcon")

    ! Infinity-norm (generic entry points)
    call f77_tbcon('I', 'U', 'N', N, KD, AB, KD+1, rcond_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 ctbcon failed for infinity norm")
    call mfi_tbcon(AB, rcond_mfi, norm='I', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for infinity norm mfi_ctbcon")

    ! 'O' is the 1-norm
    call ctbcon('O', 'U', 'N', N, KD, AB, KD+1, rcond_rf, work, rwork, info_rf)
    call mfi_tbcon(AB, rcond_mfi, norm='O', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "norm='O' results differ for mfi_ctbcon")

    ! Lower triangle with unit diagonal: the diagonal is NOT referenced, so a
    ! non-unit one must still match the reference
    block
        complex(REAL32) :: AB_L(KD+1,N)
        AB_L = 0.0_wp
        AB_L(1,:)     = 4.0_wp   ! diagonal
        AB_L(2,1:N-1) = -0.5_wp  ! subdiagonal
        call ctbcon('1', 'L', 'U', N, KD, AB_L, KD+1, rcond_rf, work, rwork, info_rf)
        call assert(info_rf == 0, "f77 ctbcon failed for uplo='L', diag='U'")
        call mfi_ctbcon(AB_L, rcond_mfi, uplo='L', diag='U', info=info_mfi)
        call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                    "different results for uplo='L', diag='U' mfi_ctbcon")
    end block

    ! Invalid arguments are forwarded
    call mfi_tbcon(AB, rcond_mfi, norm='X', info=info_mfi)
    call assert(info_mfi == -1, "invalid norm not reported by mfi_ctbcon")
    call mfi_tbcon(AB, rcond_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -2, "invalid uplo not reported by mfi_ctbcon")
    call mfi_tbcon(AB, rcond_mfi, diag='X', info=info_mfi)
    call assert(info_mfi == -3, "invalid diag not reported by mfi_ctbcon")

    ! n=0 and n=1
    block
        complex(REAL32) :: AB0(0,0), AB1(1,1)
        integer :: info0
        call mfi_tbcon(AB0, rcond_mfi, info=info0)
        call assert(info0 == 0 .and. abs(rcond_mfi - 1.0_wp) < sqrt(epsilon(1.0_wp)), &
                    "n=0 should succeed for mfi_ctbcon")
        AB1 = 4.0_wp
        call mfi_tbcon(AB1, rcond_mfi, info=info0)
        call assert(info0 == 0 .and. abs(rcond_mfi - 1.0_wp) < sqrt(epsilon(1.0_wp)), &
                    "n=1 results differ for mfi_ctbcon")
    end block

    ! Empty band with n>0 must be rejected
    block
        complex(REAL32) :: AB_bad(0,N)
        integer :: info_bad
        call mfi_tbcon(AB_bad, rcond_mfi, info=info_bad)
        call assert(info_bad == -1001, "empty band with n>0 not rejected by mfi_ctbcon")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_ztbcon_gpu
    use f77_lapack, only: ztbcon, f77_tbcon
    use mfi_blas
    use mfi_lapack, only: mfi_tbcon, mfi_ztbcon

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, KD = 1
    complex(REAL64) :: AB(KD+1,N)
    complex(REAL64) :: work(3*N)
    real(REAL64) :: rcond_rf, rcond_mfi
    real(REAL64) :: rwork(N)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Upper triangular banded matrix (kd=1): diagonal 4, superdiagonal -1
    AB = 0.0_wp
    AB(1,2:N) = -1.0_wp   ! superdiagonal
    AB(2,:)   =  4.0_wp   ! diagonal

    ! 1-norm (specific entry points)
    call ztbcon('1', 'U', 'N', N, KD, AB, KD+1, rcond_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 ztbcon failed")
    call mfi_ztbcon(AB, rcond_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for mfi_ztbcon")

    ! Infinity-norm (generic entry points)
    call f77_tbcon('I', 'U', 'N', N, KD, AB, KD+1, rcond_rf, work, rwork, info_rf)
    call assert(info_rf == 0, "f77 ztbcon failed for infinity norm")
    call mfi_tbcon(AB, rcond_mfi, norm='I', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "different results for infinity norm mfi_ztbcon")

    ! 'O' is the 1-norm
    call ztbcon('O', 'U', 'N', N, KD, AB, KD+1, rcond_rf, work, rwork, info_rf)
    call mfi_tbcon(AB, rcond_mfi, norm='O', info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                "norm='O' results differ for mfi_ztbcon")

    ! Lower triangle with unit diagonal: the diagonal is NOT referenced, so a
    ! non-unit one must still match the reference
    block
        complex(REAL64) :: AB_L(KD+1,N)
        AB_L = 0.0_wp
        AB_L(1,:)     = 4.0_wp   ! diagonal
        AB_L(2,1:N-1) = -0.5_wp  ! subdiagonal
        call ztbcon('1', 'L', 'U', N, KD, AB_L, KD+1, rcond_rf, work, rwork, info_rf)
        call assert(info_rf == 0, "f77 ztbcon failed for uplo='L', diag='U'")
        call mfi_ztbcon(AB_L, rcond_mfi, uplo='L', diag='U', info=info_mfi)
        call assert(info_mfi == info_rf .and. abs(rcond_mfi - rcond_rf) < sqrt(epsilon(1.0_wp)), &
                    "different results for uplo='L', diag='U' mfi_ztbcon")
    end block

    ! Invalid arguments are forwarded
    call mfi_tbcon(AB, rcond_mfi, norm='X', info=info_mfi)
    call assert(info_mfi == -1, "invalid norm not reported by mfi_ztbcon")
    call mfi_tbcon(AB, rcond_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -2, "invalid uplo not reported by mfi_ztbcon")
    call mfi_tbcon(AB, rcond_mfi, diag='X', info=info_mfi)
    call assert(info_mfi == -3, "invalid diag not reported by mfi_ztbcon")

    ! n=0 and n=1
    block
        complex(REAL64) :: AB0(0,0), AB1(1,1)
        integer :: info0
        call mfi_tbcon(AB0, rcond_mfi, info=info0)
        call assert(info0 == 0 .and. abs(rcond_mfi - 1.0_wp) < sqrt(epsilon(1.0_wp)), &
                    "n=0 should succeed for mfi_ztbcon")
        AB1 = 4.0_wp
        call mfi_tbcon(AB1, rcond_mfi, info=info0)
        call assert(info0 == 0 .and. abs(rcond_mfi - 1.0_wp) < sqrt(epsilon(1.0_wp)), &
                    "n=1 results differ for mfi_ztbcon")
    end block

    ! Empty band with n>0 must be rejected
    block
        complex(REAL64) :: AB_bad(0,N)
        integer :: info_bad
        call mfi_tbcon(AB_bad, rcond_mfi, info=info_bad)
        call assert(info_bad == -1001, "empty band with n>0 not rejected by mfi_ztbcon")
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


