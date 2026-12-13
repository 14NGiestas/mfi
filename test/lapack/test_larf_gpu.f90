  program test_larf_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: slarf, dlarf, clarf, zlarf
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
 call test_slarf_gpu 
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
        "testing [31ms[0m mfi_larf ([32mGPU[0m) against [31mslarf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dlarf_gpu 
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
        "testing [32md[0m mfi_larf ([32mGPU[0m) against [32mdlarf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_clarf_gpu 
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
        "testing [34mc[0m mfi_larf ([32mGPU[0m) against [34mclarf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zlarf_gpu 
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
        "testing [33mz[0m mfi_larf ([32mGPU[0m) against [33mzlarf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_slarf_gpu
    use f77_lapack, only: slarf
    use mfi_blas
    use mfi_lapack, only: mfi_larf, mfi_slarf

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 3, NRHS = 2
    real(REAL32) :: V(M), C(M,NRHS), C_rf(M,NRHS), C_mfi(M,NRHS)
    real(REAL32) :: TAU
    real(REAL32) :: work(max(M,NRHS))
    integer :: j, k

    call mfi_force_gpu()

    V = [1.0_wp, 0.5_wp, 2.0_wp]
    TAU = 1.5_wp
    C = 0.0_wp
    do j = 1, NRHS
        do k = 1, M
            C(k,j) = real(k+j, wp)
        end do
    end do

    ! side='L'
    C_rf = C
    call slarf('L', M, NRHS, V, 1, TAU, C_rf, M, work)
    C_mfi = C
    call mfi_slarf(V, TAU, C_mfi)
    call assert(all(abs(C_mfi - C_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_slarf (side='L')")

    ! side='R' via the generic entry
    C_rf = C
    call slarf('R', M, NRHS, V, 1, TAU, C_rf, M, work)
    C_mfi = C
    call mfi_larf(V, TAU, C_mfi, side='R')
    call assert(all(abs(C_mfi - C_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_larf (side='R')")

    ! Invalid side / short v are reported (and C is untouched)
    C_mfi = C
    call mfi_slarf(V, TAU, C_mfi, side='X', info=k)
    call assert(k == -1001 .and. all(C_mfi == C), "invalid side not reported by mfi_slarf")
    C_mfi = C
    call mfi_slarf(V(1:1), TAU, C_mfi, info=k)
    call assert(k == -1001 .and. all(C_mfi == C), "short v not reported by mfi_slarf")
    ! side='R' needs n=NRHS elements only
    C_mfi = C
    call mfi_slarf(V(1:NRHS), TAU, C_mfi, side='R', info=k)
    call assert(k == 0, "side='R' should accept v of length n")
    ! side='R' rejects a v shorter than n
    C_mfi = C
    call mfi_slarf(V(1:1), TAU, C_mfi, side='R', info=k)
    call assert(k == -1001 .and. all(C_mfi == C), "short v (side='R') not reported by mfi_slarf")
    ! empty C is a no-op
    block
        real(REAL32) :: C0(0,0)
        call mfi_slarf(V, TAU, C0, info=k)
        call assert(k == 0, "empty C should succeed for mfi_slarf")
    end block
    ! tau = 0 leaves C unchanged
    C_mfi = C
    call mfi_slarf(V, 0.0_wp, C_mfi, info=k)
    call assert(k == 0 .and. all(abs(C_mfi - C) < sqrt(epsilon(1.0_wp))), &
        "tau=0 should leave C unchanged for mfi_slarf")

    call mfi_force_cpu()
end subroutine
subroutine test_dlarf_gpu
    use f77_lapack, only: dlarf
    use mfi_blas
    use mfi_lapack, only: mfi_larf, mfi_dlarf

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 3, NRHS = 2
    real(REAL64) :: V(M), C(M,NRHS), C_rf(M,NRHS), C_mfi(M,NRHS)
    real(REAL64) :: TAU
    real(REAL64) :: work(max(M,NRHS))
    integer :: j, k

    call mfi_force_gpu()

    V = [1.0_wp, 0.5_wp, 2.0_wp]
    TAU = 1.5_wp
    C = 0.0_wp
    do j = 1, NRHS
        do k = 1, M
            C(k,j) = real(k+j, wp)
        end do
    end do

    ! side='L'
    C_rf = C
    call dlarf('L', M, NRHS, V, 1, TAU, C_rf, M, work)
    C_mfi = C
    call mfi_dlarf(V, TAU, C_mfi)
    call assert(all(abs(C_mfi - C_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dlarf (side='L')")

    ! side='R' via the generic entry
    C_rf = C
    call dlarf('R', M, NRHS, V, 1, TAU, C_rf, M, work)
    C_mfi = C
    call mfi_larf(V, TAU, C_mfi, side='R')
    call assert(all(abs(C_mfi - C_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_larf (side='R')")

    ! Invalid side / short v are reported (and C is untouched)
    C_mfi = C
    call mfi_dlarf(V, TAU, C_mfi, side='X', info=k)
    call assert(k == -1001 .and. all(C_mfi == C), "invalid side not reported by mfi_dlarf")
    C_mfi = C
    call mfi_dlarf(V(1:1), TAU, C_mfi, info=k)
    call assert(k == -1001 .and. all(C_mfi == C), "short v not reported by mfi_dlarf")
    ! side='R' needs n=NRHS elements only
    C_mfi = C
    call mfi_dlarf(V(1:NRHS), TAU, C_mfi, side='R', info=k)
    call assert(k == 0, "side='R' should accept v of length n")
    ! side='R' rejects a v shorter than n
    C_mfi = C
    call mfi_dlarf(V(1:1), TAU, C_mfi, side='R', info=k)
    call assert(k == -1001 .and. all(C_mfi == C), "short v (side='R') not reported by mfi_dlarf")
    ! empty C is a no-op
    block
        real(REAL64) :: C0(0,0)
        call mfi_dlarf(V, TAU, C0, info=k)
        call assert(k == 0, "empty C should succeed for mfi_dlarf")
    end block
    ! tau = 0 leaves C unchanged
    C_mfi = C
    call mfi_dlarf(V, 0.0_wp, C_mfi, info=k)
    call assert(k == 0 .and. all(abs(C_mfi - C) < sqrt(epsilon(1.0_wp))), &
        "tau=0 should leave C unchanged for mfi_dlarf")

    call mfi_force_cpu()
end subroutine
subroutine test_clarf_gpu
    use f77_lapack, only: clarf
    use mfi_blas
    use mfi_lapack, only: mfi_larf, mfi_clarf

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 3, NRHS = 2
    complex(REAL32) :: V(M), C(M,NRHS), C_rf(M,NRHS), C_mfi(M,NRHS)
    complex(REAL32) :: TAU
    complex(REAL32) :: work(max(M,NRHS))
    integer :: j, k

    call mfi_force_gpu()

    V = [cmplx(1.0_wp, 0.5_wp, wp), cmplx(0.5_wp, -1.0_wp, wp), cmplx(2.0_wp, 0.0_wp, wp)]
    TAU = cmplx(1.5_wp, -0.5_wp, wp)
    C = 0.0_wp
    do j = 1, NRHS
        do k = 1, M
            C(k,j) = cmplx(real(k+j, wp), -real(k-j, wp), wp)
        end do
    end do

    ! side='L'
    C_rf = C
    call clarf('L', M, NRHS, V, 1, TAU, C_rf, M, work)
    C_mfi = C
    call mfi_clarf(V, TAU, C_mfi)
    call assert(all(abs(C_mfi - C_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_clarf (side='L')")

    ! side='R' via the generic entry
    C_rf = C
    call clarf('R', M, NRHS, V, 1, TAU, C_rf, M, work)
    C_mfi = C
    call mfi_larf(V, TAU, C_mfi, side='R')
    call assert(all(abs(C_mfi - C_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_larf (side='R')")

    ! Invalid side / short v are reported (and C is untouched)
    C_mfi = C
    call mfi_clarf(V, TAU, C_mfi, side='X', info=k)
    call assert(k == -1001 .and. all(C_mfi == C), "invalid side not reported by mfi_clarf")
    C_mfi = C
    call mfi_clarf(V(1:1), TAU, C_mfi, info=k)
    call assert(k == -1001 .and. all(C_mfi == C), "short v not reported by mfi_clarf")
    ! side='R' needs n=NRHS elements only
    C_mfi = C
    call mfi_clarf(V(1:NRHS), TAU, C_mfi, side='R', info=k)
    call assert(k == 0, "side='R' should accept v of length n")
    ! side='R' rejects a v shorter than n
    C_mfi = C
    call mfi_clarf(V(1:1), TAU, C_mfi, side='R', info=k)
    call assert(k == -1001 .and. all(C_mfi == C), "short v (side='R') not reported by mfi_clarf")
    ! empty C is a no-op
    block
        complex(REAL32) :: C0(0,0)
        call mfi_clarf(V, TAU, C0, info=k)
        call assert(k == 0, "empty C should succeed for mfi_clarf")
    end block
    ! tau = 0 leaves C unchanged
    C_mfi = C
    call mfi_clarf(V, cmplx(0.0_wp, 0.0_wp, wp), C_mfi, info=k)
    call assert(k == 0 .and. all(abs(C_mfi - C) < sqrt(epsilon(1.0_wp))), &
        "tau=0 should leave C unchanged for mfi_clarf")

    call mfi_force_cpu()
end subroutine
subroutine test_zlarf_gpu
    use f77_lapack, only: zlarf
    use mfi_blas
    use mfi_lapack, only: mfi_larf, mfi_zlarf

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 3, NRHS = 2
    complex(REAL64) :: V(M), C(M,NRHS), C_rf(M,NRHS), C_mfi(M,NRHS)
    complex(REAL64) :: TAU
    complex(REAL64) :: work(max(M,NRHS))
    integer :: j, k

    call mfi_force_gpu()

    V = [cmplx(1.0_wp, 0.5_wp, wp), cmplx(0.5_wp, -1.0_wp, wp), cmplx(2.0_wp, 0.0_wp, wp)]
    TAU = cmplx(1.5_wp, -0.5_wp, wp)
    C = 0.0_wp
    do j = 1, NRHS
        do k = 1, M
            C(k,j) = cmplx(real(k+j, wp), -real(k-j, wp), wp)
        end do
    end do

    ! side='L'
    C_rf = C
    call zlarf('L', M, NRHS, V, 1, TAU, C_rf, M, work)
    C_mfi = C
    call mfi_zlarf(V, TAU, C_mfi)
    call assert(all(abs(C_mfi - C_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_zlarf (side='L')")

    ! side='R' via the generic entry
    C_rf = C
    call zlarf('R', M, NRHS, V, 1, TAU, C_rf, M, work)
    C_mfi = C
    call mfi_larf(V, TAU, C_mfi, side='R')
    call assert(all(abs(C_mfi - C_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_larf (side='R')")

    ! Invalid side / short v are reported (and C is untouched)
    C_mfi = C
    call mfi_zlarf(V, TAU, C_mfi, side='X', info=k)
    call assert(k == -1001 .and. all(C_mfi == C), "invalid side not reported by mfi_zlarf")
    C_mfi = C
    call mfi_zlarf(V(1:1), TAU, C_mfi, info=k)
    call assert(k == -1001 .and. all(C_mfi == C), "short v not reported by mfi_zlarf")
    ! side='R' needs n=NRHS elements only
    C_mfi = C
    call mfi_zlarf(V(1:NRHS), TAU, C_mfi, side='R', info=k)
    call assert(k == 0, "side='R' should accept v of length n")
    ! side='R' rejects a v shorter than n
    C_mfi = C
    call mfi_zlarf(V(1:1), TAU, C_mfi, side='R', info=k)
    call assert(k == -1001 .and. all(C_mfi == C), "short v (side='R') not reported by mfi_zlarf")
    ! empty C is a no-op
    block
        complex(REAL64) :: C0(0,0)
        call mfi_zlarf(V, TAU, C0, info=k)
        call assert(k == 0, "empty C should succeed for mfi_zlarf")
    end block
    ! tau = 0 leaves C unchanged
    C_mfi = C
    call mfi_zlarf(V, cmplx(0.0_wp, 0.0_wp, wp), C_mfi, info=k)
    call assert(k == 0 .and. all(abs(C_mfi - C) < sqrt(epsilon(1.0_wp))), &
        "tau=0 should leave C unchanged for mfi_zlarf")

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


