  program test_orgtr_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sorgtr, dorgtr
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
 call test_sorgtr_gpu 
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
        "testing [31ms[0m mfi_orgtr ([32mGPU[0m) against [31msorgtr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dorgtr_gpu 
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
        "testing [32md[0m mfi_orgtr ([32mGPU[0m) against [32mdorgtr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sorgtr_gpu
    use f77_lapack, only: sorgtr, f77_orgtr
    use mfi_blas
    use mfi_lapack, only: mfi_orgtr, mfi_sorgtr, mfi_ssytrd

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    real(REAL32) :: A(N,N), A_in(N,N), A_rf(N,N), A_mfi(N,N)
    real(REAL32) :: TAU(N)
    real(REAL32) :: D(N), E(N-1)
    real(REAL32), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    ! Symmetric/Hermitian matrix
    A = 0.0_wp
    A(1,1) = 4.0_wp; A(2,2) = 3.0_wp; A(3,3) = 5.0_wp
    A(1,2) = 1.0_wp; A(2,1) = 1.0_wp
    A(1,3) = 1.0_wp; A(3,1) = 1.0_wp
    A(2,3) = 2.0_wp; A(3,2) = 2.0_wp

    ! Reduce to tridiagonal form (gives the reflectors and tau)
    A_in = A
    TAU = 0.0_wp
    call mfi_ssytrd(A_in, D, E, tau=TAU, info=info)
    call assert(info == 0, "mfi_ssytrd failed")

    ! Test f77 interface - workspace query and actual call
    A_rf = A_in
    allocate(work(1))
    lwork = -1
    call sorgtr('U', N, A_rf, N, TAU, work, lwork, info)
    call assert(info == 0, "workspace query failed for sorgtr")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_rf = A_in
    call sorgtr('U', N, A_rf, N, TAU, work, lwork, info_rf)
    call assert(info_rf == 0, "f77 sorgtr failed")
    deallocate(work)

    ! Test mfi interface
    A_mfi = A_in
    call mfi_sorgtr(A_mfi, TAU, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_sorgtr")

    ! Lower triangle: reduce with 'L' and generate Q accordingly
    A_in = A
    TAU = 0.0_wp
    call mfi_ssytrd(A_in, D, E, uplo='L', tau=TAU, info=info)
    call assert(info == 0, "mfi_ssytrd failed (uplo='L')")
    allocate(work(1))
    lwork = -1
    call sorgtr('L', N, A_rf, N, TAU, work, lwork, info)
    call assert(info == 0, "workspace query failed for sorgtr (uplo='L')")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_rf = A_in
    call sorgtr('L', N, A_rf, N, TAU, work, lwork, info_rf)
    deallocate(work)
    call assert(info_rf == 0, "f77 sorgtr failed (uplo='L')")
    A_mfi = A_in
    call mfi_orgtr(A_mfi, TAU, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                "uplo='L' results differ for mfi_orgtr")

    ! n=0 is a valid empty problem
    block
        real(REAL32) :: A0(0,0), TAU0(0)
        integer :: info0
        call mfi_sorgtr(A0, TAU0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_sorgtr")
    end block

    ! Invalid uplo must be rejected
    block
        integer :: info1
        A_mfi = A
        call mfi_sorgtr(A_mfi, TAU, uplo='X', info=info1)
        call assert(info1 == -1001, "invalid uplo not rejected by mfi_sorgtr")
    end block

    ! Short tau must be rejected
    block
        real(REAL32) :: TAU_short(1)
        integer :: info0
        TAU_short = 0.0_wp
        A_mfi = A
        call mfi_sorgtr(A_mfi, TAU_short, info=info0)
        call assert(info0 == -1001, "short tau not rejected by mfi_sorgtr")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dorgtr_gpu
    use f77_lapack, only: dorgtr, f77_orgtr
    use mfi_blas
    use mfi_lapack, only: mfi_orgtr, mfi_dorgtr, mfi_dsytrd

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    real(REAL64) :: A(N,N), A_in(N,N), A_rf(N,N), A_mfi(N,N)
    real(REAL64) :: TAU(N)
    real(REAL64) :: D(N), E(N-1)
    real(REAL64), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    ! Symmetric/Hermitian matrix
    A = 0.0_wp
    A(1,1) = 4.0_wp; A(2,2) = 3.0_wp; A(3,3) = 5.0_wp
    A(1,2) = 1.0_wp; A(2,1) = 1.0_wp
    A(1,3) = 1.0_wp; A(3,1) = 1.0_wp
    A(2,3) = 2.0_wp; A(3,2) = 2.0_wp

    ! Reduce to tridiagonal form (gives the reflectors and tau)
    A_in = A
    TAU = 0.0_wp
    call mfi_dsytrd(A_in, D, E, tau=TAU, info=info)
    call assert(info == 0, "mfi_dsytrd failed")

    ! Test f77 interface - workspace query and actual call
    A_rf = A_in
    allocate(work(1))
    lwork = -1
    call dorgtr('U', N, A_rf, N, TAU, work, lwork, info)
    call assert(info == 0, "workspace query failed for dorgtr")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_rf = A_in
    call dorgtr('U', N, A_rf, N, TAU, work, lwork, info_rf)
    call assert(info_rf == 0, "f77 dorgtr failed")
    deallocate(work)

    ! Test mfi interface
    A_mfi = A_in
    call mfi_dorgtr(A_mfi, TAU, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dorgtr")

    ! Lower triangle: reduce with 'L' and generate Q accordingly
    A_in = A
    TAU = 0.0_wp
    call mfi_dsytrd(A_in, D, E, uplo='L', tau=TAU, info=info)
    call assert(info == 0, "mfi_dsytrd failed (uplo='L')")
    allocate(work(1))
    lwork = -1
    call dorgtr('L', N, A_rf, N, TAU, work, lwork, info)
    call assert(info == 0, "workspace query failed for dorgtr (uplo='L')")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_rf = A_in
    call dorgtr('L', N, A_rf, N, TAU, work, lwork, info_rf)
    deallocate(work)
    call assert(info_rf == 0, "f77 dorgtr failed (uplo='L')")
    A_mfi = A_in
    call mfi_orgtr(A_mfi, TAU, uplo='L', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                "uplo='L' results differ for mfi_orgtr")

    ! n=0 is a valid empty problem
    block
        real(REAL64) :: A0(0,0), TAU0(0)
        integer :: info0
        call mfi_dorgtr(A0, TAU0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_dorgtr")
    end block

    ! Invalid uplo must be rejected
    block
        integer :: info1
        A_mfi = A
        call mfi_dorgtr(A_mfi, TAU, uplo='X', info=info1)
        call assert(info1 == -1001, "invalid uplo not rejected by mfi_dorgtr")
    end block

    ! Short tau must be rejected
    block
        real(REAL64) :: TAU_short(1)
        integer :: info0
        TAU_short = 0.0_wp
        A_mfi = A
        call mfi_dorgtr(A_mfi, TAU_short, info=info0)
        call assert(info0 == -1001, "short tau not rejected by mfi_dorgtr")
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


