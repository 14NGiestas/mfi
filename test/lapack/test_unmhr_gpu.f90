  program test_unmhr_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: cunmhr, zunmhr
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
 call test_cunmhr_gpu 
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
        "testing [34mc[0m mfi_unmhr ([32mGPU[0m) against [34mcunmhr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zunmhr_gpu 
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
        "testing [33mz[0m mfi_unmhr ([32mGPU[0m) against [33mzunmhr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_cunmhr_gpu
    use f77_lapack, only: cunmhr, f77_unmhr
    use mfi_blas
    use mfi_lapack, only: mfi_unmhr, mfi_cunmhr, mfi_gehrd

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NRHS = 2
    complex(REAL32) :: A(N,N), C(N,NRHS), C_rf(N,NRHS), C_mfi(N,NRHS), C_orig(N,NRHS)
    complex(REAL32) :: TAU(N-1)
    complex(REAL32), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork, i

    call mfi_force_gpu()

    ! General matrix to reduce, and a general C
    A = reshape([1.0_wp, 3.0_wp, 2.0_wp, 0.5_wp, &
                 4.0_wp, 2.0_wp, 1.0_wp, -1.0_wp, &
                 2.0_wp, 5.0_wp, 3.0_wp, 1.0_wp, &
                 -1.0_wp, 1.0_wp, 0.0_wp, 2.0_wp], [N,N])
    C_orig = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                      cmplx(3.0_wp, 0.5_wp, wp), cmplx(4.0_wp, 0.0_wp, wp), &
                      cmplx(-1.0_wp, 0.0_wp, wp), cmplx(0.5_wp, 1.0_wp, wp), &
                      cmplx(2.0_wp, -0.5_wp, wp), cmplx(1.0_wp, 0.0_wp, wp)], [N,NRHS])

    ! Reduce to Hessenberg form (reflectors and tau)
    TAU = 0.0_wp
    call mfi_gehrd(A, tau=TAU, info=info)
    call assert(info == 0, "mfi_gehrd failed")

    ! Reference: Q*C
    C_rf = C_orig
    allocate(work(1))
    lwork = -1
    call cunmhr('L', 'N', N, NRHS, 1, N, A, N, TAU, C_rf, N, work, lwork, info)
    call assert(info == 0, "workspace query failed for cunmhr")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    C_rf = C_orig
    call cunmhr('L', 'N', N, NRHS, 1, N, A, N, TAU, C_rf, N, work, lwork, info_rf)
    call assert(info_rf == 0, "f77 cunmhr failed")

    ! MFI: Q*C
    C_mfi = C_orig
    call mfi_cunmhr(A, TAU, C_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(C_mfi - C_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_cunmhr")

    ! side='R' with a non-square C (Q's order is n, so tau needs n-1)
    block
        complex(REAL32) :: CR(NRHS,N), CR_rf(NRHS,N), CR_mfi(NRHS,N), CR_orig(NRHS,N)
        integer :: lw, info_r
        CR_orig = 0.0_wp
        do i = 1, NRHS
            CR_orig(i,i) = real(i, wp)
        end do
        if (allocated(work)) deallocate(work)
        allocate(work(1))
        lw = -1
        CR_rf = CR_orig
        call cunmhr('R', 'C', NRHS, N, 1, N, A, N, TAU, CR_rf, NRHS, work, lw, info)
        call assert(info == 0, "workspace query failed for cunmhr (side='R')")
        lw = int(real(work(1), wp))
        deallocate(work)
        allocate(work(max(1, lw)))
        CR_rf = CR_orig
        call cunmhr('R', 'C', NRHS, N, 1, N, A, N, TAU, CR_rf, NRHS, work, lw, info_r)
        call assert(info_r == 0, "f77 cunmhr failed (side='R')")
        CR_mfi = CR_orig
        call mfi_unmhr(A, TAU, CR_mfi, side='R', trans='C', info=info_mfi)
        call assert(info_mfi == info_r .and. all(abs(CR_mfi - CR_rf) < sqrt(epsilon(1.0_wp))), &
                    "side='R' results differ for mfi_unmhr")
        ! side='R' needs tau(n-1) = 3, so a short tau is rejected
        CR_mfi = CR_orig
        call mfi_unmhr(A, [TAU(1)], CR_mfi, side='R', info=info_mfi)
        call assert(info_mfi == -1001, "short tau not rejected for side='R' by mfi_unmhr")
        deallocate(work)
    end block

    ! Empty problem
    block
        complex(REAL32) :: A0(0,0), C0(0,0), TAU0(0)
        integer :: info0
        call mfi_cunmhr(A0, TAU0, C0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_cunmhr")
    end block

    ! Invalid arguments must be rejected
    block
        complex(REAL32) :: TAU_empty(0), A_bad(N-1,N)
        integer :: info0
        A_bad = 1.0_wp
        C_mfi = C_orig
        call mfi_cunmhr(A, TAU, C_mfi, side='X', info=info0)
        call assert(info0 == -1001, "invalid side not rejected by mfi_cunmhr")
        call mfi_cunmhr(A, TAU, C_mfi, ilo=0, info=info0)
        call assert(info0 == -1001, "ilo=0 not rejected by mfi_cunmhr")
        call mfi_cunmhr(A, TAU, C_mfi, ihi=N+1, info=info0)
        call assert(info0 == -1001, "ihi>nq not rejected by mfi_cunmhr")
        call mfi_cunmhr(A, TAU, C_mfi, ilo=3, ihi=1, info=info0)
        call assert(info0 == -1001, "ilo>ihi not rejected by mfi_cunmhr")
        call mfi_cunmhr(A, TAU, C_mfi, trans='T', info=info0)
        call assert(info0 == -1001, "unsupported trans not rejected by mfi_cunmhr")
        call mfi_cunmhr(A_bad, TAU, C_mfi, info=info0)
        call assert(info0 == -1001, "short a not rejected by mfi_cunmhr")
        call mfi_cunmhr(A, TAU_empty, C_mfi, info=info0)
        call assert(info0 == -1001, "short tau not rejected by mfi_cunmhr")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zunmhr_gpu
    use f77_lapack, only: zunmhr, f77_unmhr
    use mfi_blas
    use mfi_lapack, only: mfi_unmhr, mfi_zunmhr, mfi_gehrd

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NRHS = 2
    complex(REAL64) :: A(N,N), C(N,NRHS), C_rf(N,NRHS), C_mfi(N,NRHS), C_orig(N,NRHS)
    complex(REAL64) :: TAU(N-1)
    complex(REAL64), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork, i

    call mfi_force_gpu()

    ! General matrix to reduce, and a general C
    A = reshape([1.0_wp, 3.0_wp, 2.0_wp, 0.5_wp, &
                 4.0_wp, 2.0_wp, 1.0_wp, -1.0_wp, &
                 2.0_wp, 5.0_wp, 3.0_wp, 1.0_wp, &
                 -1.0_wp, 1.0_wp, 0.0_wp, 2.0_wp], [N,N])
    C_orig = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                      cmplx(3.0_wp, 0.5_wp, wp), cmplx(4.0_wp, 0.0_wp, wp), &
                      cmplx(-1.0_wp, 0.0_wp, wp), cmplx(0.5_wp, 1.0_wp, wp), &
                      cmplx(2.0_wp, -0.5_wp, wp), cmplx(1.0_wp, 0.0_wp, wp)], [N,NRHS])

    ! Reduce to Hessenberg form (reflectors and tau)
    TAU = 0.0_wp
    call mfi_gehrd(A, tau=TAU, info=info)
    call assert(info == 0, "mfi_gehrd failed")

    ! Reference: Q*C
    C_rf = C_orig
    allocate(work(1))
    lwork = -1
    call zunmhr('L', 'N', N, NRHS, 1, N, A, N, TAU, C_rf, N, work, lwork, info)
    call assert(info == 0, "workspace query failed for zunmhr")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    C_rf = C_orig
    call zunmhr('L', 'N', N, NRHS, 1, N, A, N, TAU, C_rf, N, work, lwork, info_rf)
    call assert(info_rf == 0, "f77 zunmhr failed")

    ! MFI: Q*C
    C_mfi = C_orig
    call mfi_zunmhr(A, TAU, C_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(C_mfi - C_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_zunmhr")

    ! side='R' with a non-square C (Q's order is n, so tau needs n-1)
    block
        complex(REAL64) :: CR(NRHS,N), CR_rf(NRHS,N), CR_mfi(NRHS,N), CR_orig(NRHS,N)
        integer :: lw, info_r
        CR_orig = 0.0_wp
        do i = 1, NRHS
            CR_orig(i,i) = real(i, wp)
        end do
        if (allocated(work)) deallocate(work)
        allocate(work(1))
        lw = -1
        CR_rf = CR_orig
        call zunmhr('R', 'C', NRHS, N, 1, N, A, N, TAU, CR_rf, NRHS, work, lw, info)
        call assert(info == 0, "workspace query failed for zunmhr (side='R')")
        lw = int(real(work(1), wp))
        deallocate(work)
        allocate(work(max(1, lw)))
        CR_rf = CR_orig
        call zunmhr('R', 'C', NRHS, N, 1, N, A, N, TAU, CR_rf, NRHS, work, lw, info_r)
        call assert(info_r == 0, "f77 zunmhr failed (side='R')")
        CR_mfi = CR_orig
        call mfi_unmhr(A, TAU, CR_mfi, side='R', trans='C', info=info_mfi)
        call assert(info_mfi == info_r .and. all(abs(CR_mfi - CR_rf) < sqrt(epsilon(1.0_wp))), &
                    "side='R' results differ for mfi_unmhr")
        ! side='R' needs tau(n-1) = 3, so a short tau is rejected
        CR_mfi = CR_orig
        call mfi_unmhr(A, [TAU(1)], CR_mfi, side='R', info=info_mfi)
        call assert(info_mfi == -1001, "short tau not rejected for side='R' by mfi_unmhr")
        deallocate(work)
    end block

    ! Empty problem
    block
        complex(REAL64) :: A0(0,0), C0(0,0), TAU0(0)
        integer :: info0
        call mfi_zunmhr(A0, TAU0, C0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_zunmhr")
    end block

    ! Invalid arguments must be rejected
    block
        complex(REAL64) :: TAU_empty(0), A_bad(N-1,N)
        integer :: info0
        A_bad = 1.0_wp
        C_mfi = C_orig
        call mfi_zunmhr(A, TAU, C_mfi, side='X', info=info0)
        call assert(info0 == -1001, "invalid side not rejected by mfi_zunmhr")
        call mfi_zunmhr(A, TAU, C_mfi, ilo=0, info=info0)
        call assert(info0 == -1001, "ilo=0 not rejected by mfi_zunmhr")
        call mfi_zunmhr(A, TAU, C_mfi, ihi=N+1, info=info0)
        call assert(info0 == -1001, "ihi>nq not rejected by mfi_zunmhr")
        call mfi_zunmhr(A, TAU, C_mfi, ilo=3, ihi=1, info=info0)
        call assert(info0 == -1001, "ilo>ihi not rejected by mfi_zunmhr")
        call mfi_zunmhr(A, TAU, C_mfi, trans='T', info=info0)
        call assert(info0 == -1001, "unsupported trans not rejected by mfi_zunmhr")
        call mfi_zunmhr(A_bad, TAU, C_mfi, info=info0)
        call assert(info0 == -1001, "short a not rejected by mfi_zunmhr")
        call mfi_zunmhr(A, TAU_empty, C_mfi, info=info0)
        call assert(info0 == -1001, "short tau not rejected by mfi_zunmhr")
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


