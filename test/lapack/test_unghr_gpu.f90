  program test_unghr_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: cunghr, zunghr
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
 call test_cunghr_gpu 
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
        "testing [34mc[0m mfi_unghr ([32mGPU[0m) against [34mcunghr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zunghr_gpu 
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
        "testing [33mz[0m mfi_unghr ([32mGPU[0m) against [33mzunghr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_cunghr_gpu
    use f77_lapack, only: cunghr, f77_unghr
    use mfi_blas
    use mfi_lapack, only: mfi_unghr, mfi_cunghr, mfi_gehrd

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    complex(REAL32) :: A(N,N), A_in(N,N), A_rf(N,N), A_mfi(N,N)
    complex(REAL32) :: TAU(N-1)
    complex(REAL32), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    ! General matrix
    A = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(3.0_wp, -1.0_wp, wp), cmplx(2.0_wp, 0.5_wp, wp), cmplx(0.5_wp, 0.0_wp, wp), &
                 cmplx(4.0_wp, 0.5_wp, wp), cmplx(2.0_wp, -2.0_wp, wp), cmplx(1.0_wp, 1.0_wp, wp), cmplx(-1.0_wp, 0.0_wp, wp), &
                 cmplx(2.0_wp, -1.0_wp, wp), cmplx(5.0_wp, 0.0_wp, wp), cmplx(3.0_wp, 1.5_wp, wp), cmplx(1.0_wp, -0.5_wp, wp), &
                 cmplx(-1.0_wp, 0.0_wp, wp), cmplx(1.0_wp, 0.5_wp, wp), cmplx(0.0_wp, 0.0_wp, wp), cmplx(2.0_wp, 1.0_wp, wp)],&
                     & [N,N])

    ! Reduce to Hessenberg form (gives the reflectors and tau)
    A_in = A
    TAU = 0.0_wp
    call mfi_gehrd(A_in, tau=TAU, info=info)
    call assert(info == 0, "mfi_gehrd failed")

    ! Test f77 interface - workspace query and actual call
    A_rf = A_in
    allocate(work(1))
    lwork = -1
    call cunghr(N, 1, N, A_rf, N, TAU, work, lwork, info)
    call assert(info == 0, "workspace query failed for cunghr")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_rf = A_in
    call cunghr(N, 1, N, A_rf, N, TAU, work, lwork, info_rf)
    call assert(info_rf == 0, "f77 cunghr failed")
    deallocate(work)

    ! Test mfi interface
    A_mfi = A_in
    call mfi_cunghr(A_mfi, TAU, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_cunghr")

    ! Generic entry
    A_mfi = A_in
    call mfi_unghr(A_mfi, TAU, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_unghr")

    ! Partial range
    block
        complex(REAL32) :: A_p(N,N), A_p_rf(N,N)
        complex(REAL32), allocatable :: work_p(:)
        integer :: lw, info_p
        A_p = A_in
        allocate(work_p(1))
        lw = -1
        call cunghr(N, 2, N, A_p, N, TAU, work_p, lw, info)
        call assert(info == 0, "workspace query failed for cunghr (ilo=2)")
        lw = int(real(work_p(1), wp))
        deallocate(work_p)
        allocate(work_p(max(1, lw)))
        A_p = A_in
        call cunghr(N, 2, N, A_p, N, TAU, work_p, lw, info_p)
        A_p_rf = A_p
        call assert(info_p == 0, "f77 cunghr failed (ilo=2)")
        deallocate(work_p)
        A_p = A_in
        call mfi_cunghr(A_p, TAU, ilo=2, ihi=N, info=info_p)
        call assert(info_p == 0 .and. all(abs(A_p - A_p_rf) < sqrt(epsilon(1.0_wp))), &
                    "partial-range results differ for mfi_cunghr")
    end block

    ! n=0 is a valid empty problem
    block
        complex(REAL32) :: A0(0,0), TAU0(0)
        integer :: info0
        call mfi_cunghr(A0, TAU0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_cunghr")
    end block

    ! Invalid ranges must be rejected
    block
        integer :: info0
        A_mfi = A
        call mfi_cunghr(A_mfi, TAU, ilo=0, info=info0)
        call assert(info0 == -1001, "ilo=0 not rejected by mfi_cunghr")
        A_mfi = A
        call mfi_cunghr(A_mfi, TAU, ihi=N+1, info=info0)
        call assert(info0 == -1001, "ihi>n not rejected by mfi_cunghr")
        A_mfi = A
        call mfi_cunghr(A_mfi, TAU, ilo=3, ihi=1, info=info0)
        call assert(info0 == -1001, "ilo>ihi not rejected by mfi_cunghr")
    end block

    ! Short tau must be rejected
    block
        complex(REAL32) :: TAU_short(0)
        integer :: info0
        A_mfi = A
        call mfi_cunghr(A_mfi, TAU_short, info=info0)
        call assert(info0 == -1001 .and. all(A_mfi == A), "short tau not rejected by mfi_cunghr")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zunghr_gpu
    use f77_lapack, only: zunghr, f77_unghr
    use mfi_blas
    use mfi_lapack, only: mfi_unghr, mfi_zunghr, mfi_gehrd

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    complex(REAL64) :: A(N,N), A_in(N,N), A_rf(N,N), A_mfi(N,N)
    complex(REAL64) :: TAU(N-1)
    complex(REAL64), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    ! General matrix
    A = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(3.0_wp, -1.0_wp, wp), cmplx(2.0_wp, 0.5_wp, wp), cmplx(0.5_wp, 0.0_wp, wp), &
                 cmplx(4.0_wp, 0.5_wp, wp), cmplx(2.0_wp, -2.0_wp, wp), cmplx(1.0_wp, 1.0_wp, wp), cmplx(-1.0_wp, 0.0_wp, wp), &
                 cmplx(2.0_wp, -1.0_wp, wp), cmplx(5.0_wp, 0.0_wp, wp), cmplx(3.0_wp, 1.5_wp, wp), cmplx(1.0_wp, -0.5_wp, wp), &
                 cmplx(-1.0_wp, 0.0_wp, wp), cmplx(1.0_wp, 0.5_wp, wp), cmplx(0.0_wp, 0.0_wp, wp), cmplx(2.0_wp, 1.0_wp, wp)],&
                     & [N,N])

    ! Reduce to Hessenberg form (gives the reflectors and tau)
    A_in = A
    TAU = 0.0_wp
    call mfi_gehrd(A_in, tau=TAU, info=info)
    call assert(info == 0, "mfi_gehrd failed")

    ! Test f77 interface - workspace query and actual call
    A_rf = A_in
    allocate(work(1))
    lwork = -1
    call zunghr(N, 1, N, A_rf, N, TAU, work, lwork, info)
    call assert(info == 0, "workspace query failed for zunghr")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_rf = A_in
    call zunghr(N, 1, N, A_rf, N, TAU, work, lwork, info_rf)
    call assert(info_rf == 0, "f77 zunghr failed")
    deallocate(work)

    ! Test mfi interface
    A_mfi = A_in
    call mfi_zunghr(A_mfi, TAU, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_zunghr")

    ! Generic entry
    A_mfi = A_in
    call mfi_unghr(A_mfi, TAU, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_unghr")

    ! Partial range
    block
        complex(REAL64) :: A_p(N,N), A_p_rf(N,N)
        complex(REAL64), allocatable :: work_p(:)
        integer :: lw, info_p
        A_p = A_in
        allocate(work_p(1))
        lw = -1
        call zunghr(N, 2, N, A_p, N, TAU, work_p, lw, info)
        call assert(info == 0, "workspace query failed for zunghr (ilo=2)")
        lw = int(real(work_p(1), wp))
        deallocate(work_p)
        allocate(work_p(max(1, lw)))
        A_p = A_in
        call zunghr(N, 2, N, A_p, N, TAU, work_p, lw, info_p)
        A_p_rf = A_p
        call assert(info_p == 0, "f77 zunghr failed (ilo=2)")
        deallocate(work_p)
        A_p = A_in
        call mfi_zunghr(A_p, TAU, ilo=2, ihi=N, info=info_p)
        call assert(info_p == 0 .and. all(abs(A_p - A_p_rf) < sqrt(epsilon(1.0_wp))), &
                    "partial-range results differ for mfi_zunghr")
    end block

    ! n=0 is a valid empty problem
    block
        complex(REAL64) :: A0(0,0), TAU0(0)
        integer :: info0
        call mfi_zunghr(A0, TAU0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_zunghr")
    end block

    ! Invalid ranges must be rejected
    block
        integer :: info0
        A_mfi = A
        call mfi_zunghr(A_mfi, TAU, ilo=0, info=info0)
        call assert(info0 == -1001, "ilo=0 not rejected by mfi_zunghr")
        A_mfi = A
        call mfi_zunghr(A_mfi, TAU, ihi=N+1, info=info0)
        call assert(info0 == -1001, "ihi>n not rejected by mfi_zunghr")
        A_mfi = A
        call mfi_zunghr(A_mfi, TAU, ilo=3, ihi=1, info=info0)
        call assert(info0 == -1001, "ilo>ihi not rejected by mfi_zunghr")
    end block

    ! Short tau must be rejected
    block
        complex(REAL64) :: TAU_short(0)
        integer :: info0
        A_mfi = A
        call mfi_zunghr(A_mfi, TAU_short, info=info0)
        call assert(info0 == -1001 .and. all(A_mfi == A), "short tau not rejected by mfi_zunghr")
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


