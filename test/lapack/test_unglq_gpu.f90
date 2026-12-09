  program test_unglq_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: cunglq, zunglq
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
 call test_cunglq_gpu 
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
        "testing [34mc[0m mfi_unglq ([32mGPU[0m) against [34mcunglq[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zunglq_gpu 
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
        "testing [33mz[0m mfi_unglq ([32mGPU[0m) against [33mzunglq[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_cunglq_gpu
    use f77_lapack, only: cunglq, f77_unglq
    use mfi_blas
    use mfi_lapack, only: mfi_unglq, mfi_cunglq, mfi_geqrf, mfi_gerqf, mfi_gelqf, mfi_geqlf


    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    complex(REAL32) :: A(N,N), A_in(N,N), A_rf(N,N)
    complex(REAL32) :: tau_in(N)
    integer :: info, info_rf, info_mfi
    complex(REAL32), allocatable :: work(:)
    integer :: lwork

    call mfi_force_gpu()

    ! Create a test matrix
    A = reshape([3.0_wp, 1.0_wp, 1.0_wp, &
                 1.0_wp, 3.0_wp, 1.0_wp, &
                 1.0_wp, 1.0_wp, 3.0_wp], [N,N])

    ! Determine which factorization to use based on routine name
    ! Compute LQ factorization first for LQ routines
    A_in = A
    call mfi_gelqf(A_in, tau_in, info=info)
    if (info /= 0) return
    A_rf = A_in  ! Store factorized matrix

    ! Test f77 interface for cunglq
    allocate(work(1))
    lwork = -1
    call cunglq(N, N, N, A_in, N, tau_in, work, lwork, info)
    if (info == 0) then
        lwork = int(real(work(1), wp))
        if (lwork <= 0) lwork = N*N
        deallocate(work)
        allocate(work(max(1, lwork)))

        A_in = A_rf
        call cunglq(N, N, N, A_in, N, tau_in, work, lwork, info)
        A_rf = A_in
        info_rf = info
        deallocate(work)
    else
        if (allocated(work)) deallocate(work)
        return
    end if

    if (info /= 0) return

    ! Test mfi interface (short form)
    A_in = A
    call mfi_gelqf(A_in, tau_in, info=info)
    if (info /= 0) return
    call mfi_cunglq(A_in, tau_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_cunglq")

    ! Test mfi interface (full form)
    A_in = A
    call mfi_gelqf(A_in, tau_in, info=info)
    if (info /= 0) return
    call mfi_unglq(A_in, tau_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_unglq")

    ! Rectangular case: k = min(m,n) < max(m,n)
    block
        integer, parameter :: R1 = 2, R2 = 4
        integer, parameter :: RK = min(R1,R2)
        complex(REAL32) :: Ar(R1,R2), Ar_rf(R1,R2), tau_r(RK)
        complex(REAL32), allocatable :: work_r(:)
        integer :: lw, ir, ir_rf
        Ar = 0.0_wp
        Ar(1,1) = 3.0_wp; Ar(1,2) = 1.0_wp
        if (R1 > 1) then; Ar(2,1) = 1.0_wp; Ar(2,2) = 4.0_wp; end if
        if (R1 > 2) then; Ar(3,1) = 2.0_wp; Ar(3,2) = 1.0_wp; end if
        if (R1 > 3) then; Ar(4,1) = 1.0_wp; Ar(4,2) = 2.0_wp; end if
        if (R2 > 2) then; Ar(1,3) = 2.0_wp; if (R1 > 1) Ar(2,3) = 1.0_wp; end if
        if (R2 > 3) then; Ar(1,4) = 1.0_wp; if (R1 > 1) Ar(2,4) = 3.0_wp; end if
        call mfi_gelqf(Ar, tau_r, info=ir)
        if (ir /= 0) return
        Ar_rf = Ar
        allocate(work_r(1))
        lw = -1
        call cunglq(R1, R2, RK, Ar_rf, R1, tau_r, work_r, lw, ir)
        call assert(ir == 0, "rectangular workspace query failed for cunglq")
        lw = int(real(work_r(1), wp))
        deallocate(work_r)
        allocate(work_r(max(1, lw)))
        Ar_rf = Ar
        call cunglq(R1, R2, RK, Ar_rf, R1, tau_r, work_r, lw, ir_rf)
        call assert(ir_rf == 0, "rectangular reference call failed for cunglq")
        deallocate(work_r)
        call mfi_cunglq(Ar, tau_r, k=RK, info=ir)
        call assert(ir == ir_rf .and. all(abs(Ar - Ar_rf) < sqrt(epsilon(1.0_wp))), &
            "rectangular results differ for mfi_cunglq")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zunglq_gpu
    use f77_lapack, only: zunglq, f77_unglq
    use mfi_blas
    use mfi_lapack, only: mfi_unglq, mfi_zunglq, mfi_geqrf, mfi_gerqf, mfi_gelqf, mfi_geqlf


    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    complex(REAL64) :: A(N,N), A_in(N,N), A_rf(N,N)
    complex(REAL64) :: tau_in(N)
    integer :: info, info_rf, info_mfi
    complex(REAL64), allocatable :: work(:)
    integer :: lwork

    call mfi_force_gpu()

    ! Create a test matrix
    A = reshape([3.0_wp, 1.0_wp, 1.0_wp, &
                 1.0_wp, 3.0_wp, 1.0_wp, &
                 1.0_wp, 1.0_wp, 3.0_wp], [N,N])

    ! Determine which factorization to use based on routine name
    ! Compute LQ factorization first for LQ routines
    A_in = A
    call mfi_gelqf(A_in, tau_in, info=info)
    if (info /= 0) return
    A_rf = A_in  ! Store factorized matrix

    ! Test f77 interface for zunglq
    allocate(work(1))
    lwork = -1
    call zunglq(N, N, N, A_in, N, tau_in, work, lwork, info)
    if (info == 0) then
        lwork = int(real(work(1), wp))
        if (lwork <= 0) lwork = N*N
        deallocate(work)
        allocate(work(max(1, lwork)))

        A_in = A_rf
        call zunglq(N, N, N, A_in, N, tau_in, work, lwork, info)
        A_rf = A_in
        info_rf = info
        deallocate(work)
    else
        if (allocated(work)) deallocate(work)
        return
    end if

    if (info /= 0) return

    ! Test mfi interface (short form)
    A_in = A
    call mfi_gelqf(A_in, tau_in, info=info)
    if (info /= 0) return
    call mfi_zunglq(A_in, tau_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_zunglq")

    ! Test mfi interface (full form)
    A_in = A
    call mfi_gelqf(A_in, tau_in, info=info)
    if (info /= 0) return
    call mfi_unglq(A_in, tau_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_unglq")

    ! Rectangular case: k = min(m,n) < max(m,n)
    block
        integer, parameter :: R1 = 2, R2 = 4
        integer, parameter :: RK = min(R1,R2)
        complex(REAL64) :: Ar(R1,R2), Ar_rf(R1,R2), tau_r(RK)
        complex(REAL64), allocatable :: work_r(:)
        integer :: lw, ir, ir_rf
        Ar = 0.0_wp
        Ar(1,1) = 3.0_wp; Ar(1,2) = 1.0_wp
        if (R1 > 1) then; Ar(2,1) = 1.0_wp; Ar(2,2) = 4.0_wp; end if
        if (R1 > 2) then; Ar(3,1) = 2.0_wp; Ar(3,2) = 1.0_wp; end if
        if (R1 > 3) then; Ar(4,1) = 1.0_wp; Ar(4,2) = 2.0_wp; end if
        if (R2 > 2) then; Ar(1,3) = 2.0_wp; if (R1 > 1) Ar(2,3) = 1.0_wp; end if
        if (R2 > 3) then; Ar(1,4) = 1.0_wp; if (R1 > 1) Ar(2,4) = 3.0_wp; end if
        call mfi_gelqf(Ar, tau_r, info=ir)
        if (ir /= 0) return
        Ar_rf = Ar
        allocate(work_r(1))
        lw = -1
        call zunglq(R1, R2, RK, Ar_rf, R1, tau_r, work_r, lw, ir)
        call assert(ir == 0, "rectangular workspace query failed for zunglq")
        lw = int(real(work_r(1), wp))
        deallocate(work_r)
        allocate(work_r(max(1, lw)))
        Ar_rf = Ar
        call zunglq(R1, R2, RK, Ar_rf, R1, tau_r, work_r, lw, ir_rf)
        call assert(ir_rf == 0, "rectangular reference call failed for zunglq")
        deallocate(work_r)
        call mfi_zunglq(Ar, tau_r, k=RK, info=ir)
        call assert(ir == ir_rf .and. all(abs(Ar - Ar_rf) < sqrt(epsilon(1.0_wp))), &
            "rectangular results differ for mfi_zunglq")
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


