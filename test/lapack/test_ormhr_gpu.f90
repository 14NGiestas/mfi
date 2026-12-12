  program test_ormhr_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sormhr, dormhr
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
 call test_sormhr_gpu 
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
        "testing [31ms[0m mfi_ormhr ([32mGPU[0m) against [31msormhr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dormhr_gpu 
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
        "testing [32md[0m mfi_ormhr ([32mGPU[0m) against [32mdormhr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sormhr_gpu
    use f77_lapack, only: sormhr, f77_ormhr
    use mfi_blas
    use mfi_lapack, only: mfi_ormhr, mfi_sormhr, mfi_gehrd

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2
    real(REAL32) :: A(N,N), C(N,NRHS), C_rf(N,NRHS), C_mfi(N,NRHS), C_orig(N,NRHS)
    real(REAL32) :: TAU(N-1)
    real(REAL32), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork, i

    call mfi_force_gpu()

    ! General matrix to reduce, and a general C
    A = reshape([1.0_wp, 3.0_wp, 2.0_wp, 0.5_wp, &
                 4.0_wp, 2.0_wp, 1.0_wp, -1.0_wp, &
                 2.0_wp, 5.0_wp, 3.0_wp, 1.0_wp, &
                 -1.0_wp, 1.0_wp, 0.0_wp, 2.0_wp], [N,N])
    C_orig = reshape([1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp, &
                      -1.0_wp, 0.5_wp, 2.0_wp, 1.0_wp], [N,NRHS])

    ! Reduce to Hessenberg form (reflectors and tau)
    TAU = 0.0_wp
    call mfi_gehrd(A, tau=TAU, info=info)
    call assert(info == 0, "mfi_gehrd failed")

    ! Reference: Q*C
    C_rf = C_orig
    allocate(work(1))
    lwork = -1
    call sormhr('L', 'N', N, NRHS, 1, N, A, N, TAU, C_rf, N, work, lwork, info)
    call assert(info == 0, "workspace query failed for sormhr")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    C_rf = C_orig
    call sormhr('L', 'N', N, NRHS, 1, N, A, N, TAU, C_rf, N, work, lwork, info_rf)
    call assert(info_rf == 0, "f77 sormhr failed")

    ! MFI: Q*C
    C_mfi = C_orig
    call mfi_sormhr(A, TAU, C_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(C_mfi - C_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_sormhr")

    ! side='R' with a non-square C (Q's order is n, so tau needs n-1)
    block
        real(REAL32) :: CR(NRHS,N), CR_rf(NRHS,N), CR_mfi(NRHS,N), CR_orig(NRHS,N)
        integer :: lw, info_r
        CR_orig = 0.0_wp
        do i = 1, NRHS
            CR_orig(i,i) = real(i, wp)
        end do
        if (allocated(work)) deallocate(work)
        allocate(work(1))
        lw = -1
        CR_rf = CR_orig
        call sormhr('R', 'T', NRHS, N, 1, N, A, N, TAU, CR_rf, NRHS, work, lw, info)
        call assert(info == 0, "workspace query failed for sormhr (side='R')")
        lw = int(real(work(1), wp))
        deallocate(work)
        allocate(work(max(1, lw)))
        CR_rf = CR_orig
        call sormhr('R', 'T', NRHS, N, 1, N, A, N, TAU, CR_rf, NRHS, work, lw, info_r)
        call assert(info_r == 0, "f77 sormhr failed (side='R')")
        CR_mfi = CR_orig
        call mfi_ormhr(A, TAU, CR_mfi, side='R', trans='T', info=info_mfi)
        call assert(info_mfi == info_r .and. all(abs(CR_mfi - CR_rf) < sqrt(epsilon(1.0_wp))), &
                    "side='R' results differ for mfi_ormhr")
        ! side='R' needs tau(n-1) = 3, so a short tau is rejected
        CR_mfi = CR_orig
        call mfi_ormhr(A, [TAU(1)], CR_mfi, side='R', info=info_mfi)
        call assert(info_mfi == -1001, "short tau not rejected for side='R' by mfi_ormhr")
        deallocate(work)
    end block

    ! Empty problem
    block
        real(REAL32) :: A0(0,0), C0(0,0), TAU0(0)
        integer :: info0
        call mfi_sormhr(A0, TAU0, C0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_sormhr")
    end block

    ! Invalid arguments must be rejected
    block
        real(REAL32) :: TAU_empty(0), A_bad(N-1,N)
        integer :: info0
        A_bad = 1.0_wp
        C_mfi = C_orig
        call mfi_sormhr(A, TAU, C_mfi, side='X', info=info0)
        call assert(info0 == -1001, "invalid side not rejected by mfi_sormhr")
        call mfi_sormhr(A, TAU, C_mfi, ilo=0, info=info0)
        call assert(info0 == -1001, "ilo=0 not rejected by mfi_sormhr")
        call mfi_sormhr(A, TAU, C_mfi, ihi=N+1, info=info0)
        call assert(info0 == -1001, "ihi>nq not rejected by mfi_sormhr")
        call mfi_sormhr(A, TAU, C_mfi, ilo=3, ihi=1, info=info0)
        call assert(info0 == -1001, "ilo>ihi not rejected by mfi_sormhr")
        call mfi_sormhr(A, TAU, C_mfi, trans='C', info=info0)
        call assert(info0 == -1001, "unsupported trans not rejected by mfi_sormhr")
        call mfi_sormhr(A_bad, TAU, C_mfi, info=info0)
        call assert(info0 == -1001, "short a not rejected by mfi_sormhr")
        call mfi_sormhr(A, TAU_empty, C_mfi, info=info0)
        call assert(info0 == -1001, "short tau not rejected by mfi_sormhr")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dormhr_gpu
    use f77_lapack, only: dormhr, f77_ormhr
    use mfi_blas
    use mfi_lapack, only: mfi_ormhr, mfi_dormhr, mfi_gehrd

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2
    real(REAL64) :: A(N,N), C(N,NRHS), C_rf(N,NRHS), C_mfi(N,NRHS), C_orig(N,NRHS)
    real(REAL64) :: TAU(N-1)
    real(REAL64), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork, i

    call mfi_force_gpu()

    ! General matrix to reduce, and a general C
    A = reshape([1.0_wp, 3.0_wp, 2.0_wp, 0.5_wp, &
                 4.0_wp, 2.0_wp, 1.0_wp, -1.0_wp, &
                 2.0_wp, 5.0_wp, 3.0_wp, 1.0_wp, &
                 -1.0_wp, 1.0_wp, 0.0_wp, 2.0_wp], [N,N])
    C_orig = reshape([1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp, &
                      -1.0_wp, 0.5_wp, 2.0_wp, 1.0_wp], [N,NRHS])

    ! Reduce to Hessenberg form (reflectors and tau)
    TAU = 0.0_wp
    call mfi_gehrd(A, tau=TAU, info=info)
    call assert(info == 0, "mfi_gehrd failed")

    ! Reference: Q*C
    C_rf = C_orig
    allocate(work(1))
    lwork = -1
    call dormhr('L', 'N', N, NRHS, 1, N, A, N, TAU, C_rf, N, work, lwork, info)
    call assert(info == 0, "workspace query failed for dormhr")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    C_rf = C_orig
    call dormhr('L', 'N', N, NRHS, 1, N, A, N, TAU, C_rf, N, work, lwork, info_rf)
    call assert(info_rf == 0, "f77 dormhr failed")

    ! MFI: Q*C
    C_mfi = C_orig
    call mfi_dormhr(A, TAU, C_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(C_mfi - C_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dormhr")

    ! side='R' with a non-square C (Q's order is n, so tau needs n-1)
    block
        real(REAL64) :: CR(NRHS,N), CR_rf(NRHS,N), CR_mfi(NRHS,N), CR_orig(NRHS,N)
        integer :: lw, info_r
        CR_orig = 0.0_wp
        do i = 1, NRHS
            CR_orig(i,i) = real(i, wp)
        end do
        if (allocated(work)) deallocate(work)
        allocate(work(1))
        lw = -1
        CR_rf = CR_orig
        call dormhr('R', 'T', NRHS, N, 1, N, A, N, TAU, CR_rf, NRHS, work, lw, info)
        call assert(info == 0, "workspace query failed for dormhr (side='R')")
        lw = int(real(work(1), wp))
        deallocate(work)
        allocate(work(max(1, lw)))
        CR_rf = CR_orig
        call dormhr('R', 'T', NRHS, N, 1, N, A, N, TAU, CR_rf, NRHS, work, lw, info_r)
        call assert(info_r == 0, "f77 dormhr failed (side='R')")
        CR_mfi = CR_orig
        call mfi_ormhr(A, TAU, CR_mfi, side='R', trans='T', info=info_mfi)
        call assert(info_mfi == info_r .and. all(abs(CR_mfi - CR_rf) < sqrt(epsilon(1.0_wp))), &
                    "side='R' results differ for mfi_ormhr")
        ! side='R' needs tau(n-1) = 3, so a short tau is rejected
        CR_mfi = CR_orig
        call mfi_ormhr(A, [TAU(1)], CR_mfi, side='R', info=info_mfi)
        call assert(info_mfi == -1001, "short tau not rejected for side='R' by mfi_ormhr")
        deallocate(work)
    end block

    ! Empty problem
    block
        real(REAL64) :: A0(0,0), C0(0,0), TAU0(0)
        integer :: info0
        call mfi_dormhr(A0, TAU0, C0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_dormhr")
    end block

    ! Invalid arguments must be rejected
    block
        real(REAL64) :: TAU_empty(0), A_bad(N-1,N)
        integer :: info0
        A_bad = 1.0_wp
        C_mfi = C_orig
        call mfi_dormhr(A, TAU, C_mfi, side='X', info=info0)
        call assert(info0 == -1001, "invalid side not rejected by mfi_dormhr")
        call mfi_dormhr(A, TAU, C_mfi, ilo=0, info=info0)
        call assert(info0 == -1001, "ilo=0 not rejected by mfi_dormhr")
        call mfi_dormhr(A, TAU, C_mfi, ihi=N+1, info=info0)
        call assert(info0 == -1001, "ihi>nq not rejected by mfi_dormhr")
        call mfi_dormhr(A, TAU, C_mfi, ilo=3, ihi=1, info=info0)
        call assert(info0 == -1001, "ilo>ihi not rejected by mfi_dormhr")
        call mfi_dormhr(A, TAU, C_mfi, trans='C', info=info0)
        call assert(info0 == -1001, "unsupported trans not rejected by mfi_dormhr")
        call mfi_dormhr(A_bad, TAU, C_mfi, info=info0)
        call assert(info0 == -1001, "short a not rejected by mfi_dormhr")
        call mfi_dormhr(A, TAU_empty, C_mfi, info=info0)
        call assert(info0 == -1001, "short tau not rejected by mfi_dormhr")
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


