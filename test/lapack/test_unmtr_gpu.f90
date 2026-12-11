  program test_unmtr_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: cunmtr, zunmtr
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
 call test_cunmtr_gpu 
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
        "testing [34mc[0m mfi_unmtr ([32mGPU[0m) against [34mcunmtr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zunmtr_gpu 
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
        "testing [33mz[0m mfi_unmtr ([32mGPU[0m) against [33mzunmtr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_cunmtr_gpu
    use f77_lapack, only: cunmtr
    use mfi_blas
    use mfi_lapack, only: mfi_unmtr, mfi_cunmtr, mfi_chetrd

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3, NRHS = 2
    complex(REAL32) :: A(N,N), A_in(N,N)
    complex(REAL32) :: C(N,NRHS), C_rf(N,NRHS), C_mfi(N,NRHS), C_orig(N,NRHS)
    complex(REAL32) :: TAU(N)
    real(REAL32) :: D(N), E(N-1)
    complex(REAL32), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    ! Symmetric/Hermitian matrix and a general C
    A = 0.0_wp
    A(1,1) = 4.0_wp; A(2,2) = 3.0_wp; A(3,3) = 5.0_wp
    A(1,2) = cmplx(1.0_wp, -1.0_wp, wp); A(2,1) = cmplx(1.0_wp, 1.0_wp, wp)
    A(2,3) = cmplx(2.0_wp, 0.5_wp, wp); A(3,2) = cmplx(2.0_wp, -0.5_wp, wp)
    A(1,3) = cmplx(1.0_wp, 0.0_wp, wp); A(3,1) = cmplx(1.0_wp, 0.0_wp, wp)
    C_orig = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                      cmplx(3.0_wp, 0.5_wp, wp), cmplx(-1.0_wp, 0.0_wp, wp), &
                      cmplx(0.5_wp, 1.0_wp, wp), cmplx(2.0_wp, -0.5_wp, wp)], [N,NRHS])

    ! Reduce to tridiagonal form (gives the reflectors and tau)
    A_in = A
    TAU = 0.0_wp
    call mfi_chetrd(A_in, D, E, tau=TAU, info=info)
    call assert(info == 0, "mfi_chetrd failed")

    ! Reference: Q*C
    C_rf = C_orig
    allocate(work(1))
    lwork = -1
    call cunmtr('L', 'U', 'N', N, NRHS, A_in, N, TAU, C_rf, N, work, lwork, info)
    call assert(info == 0, "workspace query failed for cunmtr")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    C_rf = C_orig
    call cunmtr('L', 'U', 'N', N, NRHS, A_in, N, TAU, C_rf, N, work, lwork, info_rf)
    call assert(info_rf == 0, "f77 cunmtr failed")

    ! MFI: Q*C
    C_mfi = C_orig
    call mfi_cunmtr(A_in, TAU, C_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(C_mfi - C_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_cunmtr")

    ! Reference and MFI: C*Q^T via the generic entry point
    deallocate(work)
    allocate(work(1))
    lwork = -1
    C_rf = C_orig
    call cunmtr('R', 'U', 'C', N, NRHS, A_in, N, TAU(1:N-1), C_rf, N, work, lwork, info)
    call assert(info == 0, "workspace query failed for cunmtr (side='R')")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    C_rf = C_orig
    call cunmtr('R', 'U', 'C', N, NRHS, A_in, N, TAU, C_rf, N, work, lwork, info_rf)
    call assert(info_rf == 0, "f77 cunmtr failed (side='R')")
    C_mfi = C_orig
    call mfi_unmtr(A_in, TAU(1:1), C_mfi, side='R', trans='C', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(C_mfi - C_rf) < sqrt(epsilon(1.0_wp))), &
                "side='R' results differ for mfi_unmtr")
    deallocate(work)

    ! Invalid side and short tau must be rejected
    block
        complex(REAL32) :: TAU_short(1), TAU_empty(0)
        integer :: info0
        TAU_short = 0.0_wp
        C_mfi = C_orig
        call mfi_cunmtr(A_in, TAU, C_mfi, side='X', info=info0)
        call assert(info0 == -1001, "invalid side not rejected by mfi_cunmtr")
        call mfi_cunmtr(A_in, TAU_short, C_mfi, info=info0)
        call assert(info0 == -1001, "short tau not rejected by mfi_cunmtr")
        call mfi_cunmtr(A_in, TAU_empty, C_mfi, side='R', info=info0)
        call assert(info0 == -1001, "short tau not rejected by mfi_cunmtr (side='R')")
        block
            complex(REAL32) :: C_big(2,5)
            C_big = 0.0_wp
            call mfi_cunmtr(A_in, TAU(1:2), C_big, side='R', info=info0)
            call assert(info0 == -1001, &
                "tau shorter than nq-1 not rejected by mfi_cunmtr (side='R')")
        end block
        call mfi_cunmtr(A_in, TAU, C_mfi, trans='T', info=info0)
        call assert(info0 == -1001, "unsupported trans not rejected by mfi_cunmtr")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zunmtr_gpu
    use f77_lapack, only: zunmtr
    use mfi_blas
    use mfi_lapack, only: mfi_unmtr, mfi_zunmtr, mfi_zhetrd

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3, NRHS = 2
    complex(REAL64) :: A(N,N), A_in(N,N)
    complex(REAL64) :: C(N,NRHS), C_rf(N,NRHS), C_mfi(N,NRHS), C_orig(N,NRHS)
    complex(REAL64) :: TAU(N)
    real(REAL64) :: D(N), E(N-1)
    complex(REAL64), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    ! Symmetric/Hermitian matrix and a general C
    A = 0.0_wp
    A(1,1) = 4.0_wp; A(2,2) = 3.0_wp; A(3,3) = 5.0_wp
    A(1,2) = cmplx(1.0_wp, -1.0_wp, wp); A(2,1) = cmplx(1.0_wp, 1.0_wp, wp)
    A(2,3) = cmplx(2.0_wp, 0.5_wp, wp); A(3,2) = cmplx(2.0_wp, -0.5_wp, wp)
    A(1,3) = cmplx(1.0_wp, 0.0_wp, wp); A(3,1) = cmplx(1.0_wp, 0.0_wp, wp)
    C_orig = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                      cmplx(3.0_wp, 0.5_wp, wp), cmplx(-1.0_wp, 0.0_wp, wp), &
                      cmplx(0.5_wp, 1.0_wp, wp), cmplx(2.0_wp, -0.5_wp, wp)], [N,NRHS])

    ! Reduce to tridiagonal form (gives the reflectors and tau)
    A_in = A
    TAU = 0.0_wp
    call mfi_zhetrd(A_in, D, E, tau=TAU, info=info)
    call assert(info == 0, "mfi_zhetrd failed")

    ! Reference: Q*C
    C_rf = C_orig
    allocate(work(1))
    lwork = -1
    call zunmtr('L', 'U', 'N', N, NRHS, A_in, N, TAU, C_rf, N, work, lwork, info)
    call assert(info == 0, "workspace query failed for zunmtr")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    C_rf = C_orig
    call zunmtr('L', 'U', 'N', N, NRHS, A_in, N, TAU, C_rf, N, work, lwork, info_rf)
    call assert(info_rf == 0, "f77 zunmtr failed")

    ! MFI: Q*C
    C_mfi = C_orig
    call mfi_zunmtr(A_in, TAU, C_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(C_mfi - C_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_zunmtr")

    ! Reference and MFI: C*Q^T via the generic entry point
    deallocate(work)
    allocate(work(1))
    lwork = -1
    C_rf = C_orig
    call zunmtr('R', 'U', 'C', N, NRHS, A_in, N, TAU(1:N-1), C_rf, N, work, lwork, info)
    call assert(info == 0, "workspace query failed for zunmtr (side='R')")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    C_rf = C_orig
    call zunmtr('R', 'U', 'C', N, NRHS, A_in, N, TAU, C_rf, N, work, lwork, info_rf)
    call assert(info_rf == 0, "f77 zunmtr failed (side='R')")
    C_mfi = C_orig
    call mfi_unmtr(A_in, TAU(1:1), C_mfi, side='R', trans='C', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(C_mfi - C_rf) < sqrt(epsilon(1.0_wp))), &
                "side='R' results differ for mfi_unmtr")
    deallocate(work)

    ! Invalid side and short tau must be rejected
    block
        complex(REAL64) :: TAU_short(1), TAU_empty(0)
        integer :: info0
        TAU_short = 0.0_wp
        C_mfi = C_orig
        call mfi_zunmtr(A_in, TAU, C_mfi, side='X', info=info0)
        call assert(info0 == -1001, "invalid side not rejected by mfi_zunmtr")
        call mfi_zunmtr(A_in, TAU_short, C_mfi, info=info0)
        call assert(info0 == -1001, "short tau not rejected by mfi_zunmtr")
        call mfi_zunmtr(A_in, TAU_empty, C_mfi, side='R', info=info0)
        call assert(info0 == -1001, "short tau not rejected by mfi_zunmtr (side='R')")
        block
            complex(REAL64) :: C_big(2,5)
            C_big = 0.0_wp
            call mfi_zunmtr(A_in, TAU(1:2), C_big, side='R', info=info0)
            call assert(info0 == -1001, &
                "tau shorter than nq-1 not rejected by mfi_zunmtr (side='R')")
        end block
        call mfi_zunmtr(A_in, TAU, C_mfi, trans='T', info=info0)
        call assert(info0 == -1001, "unsupported trans not rejected by mfi_zunmtr")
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


