  program test_hetrd_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: chetrd, zhetrd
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
 call test_chetrd_gpu 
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
        "testing [34mc[0m mfi_hetrd ([32mGPU[0m) against [34mchetrd[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zhetrd_gpu 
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
        "testing [33mz[0m mfi_hetrd ([32mGPU[0m) against [33mzhetrd[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_chetrd_gpu
    use f77_lapack, only: chetrd, f77_hetrd
    use mfi_blas
    use mfi_lapack, only: mfi_hetrd, mfi_chetrd

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    complex(REAL32) :: A(N,N), A_rf(N,N), A_in(N,N)
    complex(REAL32) :: TAU(N), TAU_rf(N), TAU_mfi(N)
    real(REAL32) :: D(N), D_rf(N), D_mfi(N), E(N-1), E_rf(N-1), E_mfi(N-1)
    complex(REAL32), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    ! Symmetric/Hermitian matrix
    A = reshape([4.0_wp, 1.0_wp, 1.0_wp, &
                 1.0_wp, 3.0_wp, 2.0_wp, &
                 1.0_wp, 2.0_wp, 5.0_wp], [N,N])

    ! Test f77 interface - workspace query and actual call
    A_in = A
    allocate(work(1))
    lwork = -1
    call chetrd('U', N, A_in, N, D, E, TAU, work, lwork, info)
    call assert(info == 0, "workspace query failed for chetrd")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    TAU_rf = 0.0_wp
    call chetrd('U', N, A_in, N, D_rf, E_rf, TAU_rf, work, lwork, info_rf)
    A_rf = A_in
    call assert(info_rf == 0, "f77 chetrd failed")
    deallocate(work)

    ! Test mfi interface (tau present)
    A_in = A
    TAU_mfi = 0.0_wp
    call mfi_chetrd(A_in, D_mfi, E_mfi, tau=TAU_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(E_mfi - E_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(TAU_mfi - TAU_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_chetrd")

    ! Generic entry, tau omitted
    A_in = A
    call mfi_hetrd(A_in, D_mfi, E_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(E_mfi - E_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_hetrd without tau")

    ! Lower triangle
    block
        real(REAL32) :: D_L(N), E_L(N-1)
        complex(REAL32) :: A_L_ref(N,N)
        integer :: info_L
        A_in = A
        allocate(work(max(1, lwork)))
        call chetrd('L', N, A_in, N, D_L, E_L, TAU_rf, work, lwork, info_L)
        deallocate(work)
        call assert(info_L == 0, "f77 chetrd failed (uplo='L')")
        A_L_ref = A_in
        A_in = A
        call mfi_chetrd(A_in, D_mfi, E_mfi, uplo='L', info=info_mfi)
        call assert(info_mfi == info_L .and. &
                    all(abs(D_mfi - D_L) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(E_mfi - E_L) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(A_in - A_L_ref) < sqrt(epsilon(1.0_wp))), &
                    "uplo='L' results differ for mfi_chetrd")
    end block

    ! n=0 is a valid empty problem
    block
        complex(REAL32) :: A0(0,0)
        real(REAL32) :: D0(0), E0(0)
        integer :: info0
        call mfi_chetrd(A0, D0, E0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_chetrd")
    end block

    ! Short d, e and tau must be rejected
    block
        real(REAL32) :: D_short(1), E_short(0), E_full(N-1)
        complex(REAL32) :: TAU_short(1)
        integer :: info0
        D_short = 0.0_wp
        E_short = 0.0_wp
        E_full = 0.0_wp
        TAU_short = 0.0_wp
        A_in = A
        call mfi_chetrd(A_in, D_short, E_full, info=info0)
        call assert(info0 == -1001, "short d not rejected by mfi_chetrd")
        A_in = A
        call mfi_chetrd(A_in, D_mfi, E_short, info=info0)
        call assert(info0 == -1001, "short e not rejected by mfi_chetrd")
        A_in = A
        call mfi_chetrd(A_in, D_mfi, E_mfi, tau=TAU_short, info=info0)
        call assert(info0 == -1001, "short tau not rejected by mfi_chetrd")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zhetrd_gpu
    use f77_lapack, only: zhetrd, f77_hetrd
    use mfi_blas
    use mfi_lapack, only: mfi_hetrd, mfi_zhetrd

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    complex(REAL64) :: A(N,N), A_rf(N,N), A_in(N,N)
    complex(REAL64) :: TAU(N), TAU_rf(N), TAU_mfi(N)
    real(REAL64) :: D(N), D_rf(N), D_mfi(N), E(N-1), E_rf(N-1), E_mfi(N-1)
    complex(REAL64), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    ! Symmetric/Hermitian matrix
    A = reshape([4.0_wp, 1.0_wp, 1.0_wp, &
                 1.0_wp, 3.0_wp, 2.0_wp, &
                 1.0_wp, 2.0_wp, 5.0_wp], [N,N])

    ! Test f77 interface - workspace query and actual call
    A_in = A
    allocate(work(1))
    lwork = -1
    call zhetrd('U', N, A_in, N, D, E, TAU, work, lwork, info)
    call assert(info == 0, "workspace query failed for zhetrd")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    TAU_rf = 0.0_wp
    call zhetrd('U', N, A_in, N, D_rf, E_rf, TAU_rf, work, lwork, info_rf)
    A_rf = A_in
    call assert(info_rf == 0, "f77 zhetrd failed")
    deallocate(work)

    ! Test mfi interface (tau present)
    A_in = A
    TAU_mfi = 0.0_wp
    call mfi_zhetrd(A_in, D_mfi, E_mfi, tau=TAU_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(E_mfi - E_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(TAU_mfi - TAU_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_zhetrd")

    ! Generic entry, tau omitted
    A_in = A
    call mfi_hetrd(A_in, D_mfi, E_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(D_mfi - D_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(E_mfi - E_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(A_in - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_hetrd without tau")

    ! Lower triangle
    block
        real(REAL64) :: D_L(N), E_L(N-1)
        complex(REAL64) :: A_L_ref(N,N)
        integer :: info_L
        A_in = A
        allocate(work(max(1, lwork)))
        call zhetrd('L', N, A_in, N, D_L, E_L, TAU_rf, work, lwork, info_L)
        deallocate(work)
        call assert(info_L == 0, "f77 zhetrd failed (uplo='L')")
        A_L_ref = A_in
        A_in = A
        call mfi_zhetrd(A_in, D_mfi, E_mfi, uplo='L', info=info_mfi)
        call assert(info_mfi == info_L .and. &
                    all(abs(D_mfi - D_L) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(E_mfi - E_L) < sqrt(epsilon(1.0_wp))) .and. &
                    all(abs(A_in - A_L_ref) < sqrt(epsilon(1.0_wp))), &
                    "uplo='L' results differ for mfi_zhetrd")
    end block

    ! n=0 is a valid empty problem
    block
        complex(REAL64) :: A0(0,0)
        real(REAL64) :: D0(0), E0(0)
        integer :: info0
        call mfi_zhetrd(A0, D0, E0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_zhetrd")
    end block

    ! Short d, e and tau must be rejected
    block
        real(REAL64) :: D_short(1), E_short(0), E_full(N-1)
        complex(REAL64) :: TAU_short(1)
        integer :: info0
        D_short = 0.0_wp
        E_short = 0.0_wp
        E_full = 0.0_wp
        TAU_short = 0.0_wp
        A_in = A
        call mfi_zhetrd(A_in, D_short, E_full, info=info0)
        call assert(info0 == -1001, "short d not rejected by mfi_zhetrd")
        A_in = A
        call mfi_zhetrd(A_in, D_mfi, E_short, info=info0)
        call assert(info0 == -1001, "short e not rejected by mfi_zhetrd")
        A_in = A
        call mfi_zhetrd(A_in, D_mfi, E_mfi, tau=TAU_short, info=info0)
        call assert(info0 == -1001, "short tau not rejected by mfi_zhetrd")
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


