  program test_heev_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: cheev, zheev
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
 call test_cheev_gpu 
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
        "testing [34mc[0m mfi_heev ([32mGPU[0m) against [34mcheev[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zheev_gpu 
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
        "testing [33mz[0m mfi_heev ([32mGPU[0m) against [33mzheev[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_cheev_gpu
    use f77_lapack, only: cheev, f77_heev
    use mfi_blas
    use mfi_lapack, only: mfi_heev, mfi_cheev

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    complex(REAL32) :: A(N,N), A_in(N,N)
    real(REAL32) :: W(N), W_rf(N), W_mfi(N)
    real(REAL32) :: ident(N,N)
    integer :: i
    real(REAL32) :: W_short(1)
    real(REAL32), allocatable :: rwork(:)
    complex(REAL32), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    ident = 0.0_wp
    do i = 1, N
        ident(i,i) = 1.0_wp
    end do

    ! Hermitian (symmetric for real types) matrix
    A = 0.0_wp
    A(1,1) = cmplx(3.0_wp, 0.0_wp); A(2,2) = cmplx(3.0_wp, 0.0_wp); A(3,3) = cmplx(3.0_wp, 0.0_wp)
    A(1,2) = cmplx(1.0_wp, 1.0_wp); A(2,1) = cmplx(1.0_wp, -1.0_wp)
    A(1,3) = cmplx(1.0_wp, 0.0_wp); A(3,1) = cmplx(1.0_wp, 0.0_wp)
    A(2,3) = cmplx(1.0_wp, 1.0_wp); A(3,2) = cmplx(1.0_wp, -1.0_wp)

    ! Test f77 interface - workspace query and actual call
    A_in = A
    allocate(rwork(3*N-2))
    allocate(work(1))
    lwork = -1
    call cheev('N', 'U', N, A_in, N, W, work, lwork, rwork, info)
    call assert(info == 0, "workspace query failed for cheev")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    call cheev('N', 'U', N, A_in, N, W, work, lwork, rwork, info)
    W_rf = W
    info_rf = info
    deallocate(work)
    deallocate(rwork)
    call assert(info_rf == 0, "f77 cheev failed")

    ! Test mfi interface (short form)
    A_in = A
    W_mfi = 0.0_wp
    call mfi_cheev(A_in, W_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_cheev")

    ! Test mfi interface (full form)
    A_in = A
    W_mfi = 0.0_wp
    call mfi_heev(A_in, W_mfi, jobz='N', uplo='U', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_heev")

    ! Wrapper paths: jobz='V' and the short-W guard
    A_in = A
    W_mfi = 0.0_wp
    call mfi_cheev(A_in, W_mfi, jobz='V', uplo='U', info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))), &
        "jobz='V' results differ for mfi_cheev")
    call assert(all(abs(matmul(conjg(transpose(A_in)), A_in) - ident) < sqrt(epsilon(1.0_wp))), &
        "eigenvectors not orthonormal for mfi_cheev")

    A_in = A
    W_mfi = 0.0_wp
    call mfi_cheev(A_in, W_mfi, jobz='N', uplo='L', info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))), &
        "uplo='L' results differ for mfi_cheev")

    A_in = A
    call mfi_cheev(A_in, W_short, info=info_mfi)
    call assert(info_mfi == -1001, "short w not rejected by mfi_cheev")

    call mfi_force_cpu()
end subroutine
subroutine test_zheev_gpu
    use f77_lapack, only: zheev, f77_heev
    use mfi_blas
    use mfi_lapack, only: mfi_heev, mfi_zheev

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    complex(REAL64) :: A(N,N), A_in(N,N)
    real(REAL64) :: W(N), W_rf(N), W_mfi(N)
    real(REAL64) :: ident(N,N)
    integer :: i
    real(REAL64) :: W_short(1)
    real(REAL64), allocatable :: rwork(:)
    complex(REAL64), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    ident = 0.0_wp
    do i = 1, N
        ident(i,i) = 1.0_wp
    end do

    ! Hermitian (symmetric for real types) matrix
    A = 0.0_wp
    A(1,1) = cmplx(3.0_wp, 0.0_wp); A(2,2) = cmplx(3.0_wp, 0.0_wp); A(3,3) = cmplx(3.0_wp, 0.0_wp)
    A(1,2) = cmplx(1.0_wp, 1.0_wp); A(2,1) = cmplx(1.0_wp, -1.0_wp)
    A(1,3) = cmplx(1.0_wp, 0.0_wp); A(3,1) = cmplx(1.0_wp, 0.0_wp)
    A(2,3) = cmplx(1.0_wp, 1.0_wp); A(3,2) = cmplx(1.0_wp, -1.0_wp)

    ! Test f77 interface - workspace query and actual call
    A_in = A
    allocate(rwork(3*N-2))
    allocate(work(1))
    lwork = -1
    call zheev('N', 'U', N, A_in, N, W, work, lwork, rwork, info)
    call assert(info == 0, "workspace query failed for zheev")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    call zheev('N', 'U', N, A_in, N, W, work, lwork, rwork, info)
    W_rf = W
    info_rf = info
    deallocate(work)
    deallocate(rwork)
    call assert(info_rf == 0, "f77 zheev failed")

    ! Test mfi interface (short form)
    A_in = A
    W_mfi = 0.0_wp
    call mfi_zheev(A_in, W_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_zheev")

    ! Test mfi interface (full form)
    A_in = A
    W_mfi = 0.0_wp
    call mfi_heev(A_in, W_mfi, jobz='N', uplo='U', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_heev")

    ! Wrapper paths: jobz='V' and the short-W guard
    A_in = A
    W_mfi = 0.0_wp
    call mfi_zheev(A_in, W_mfi, jobz='V', uplo='U', info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))), &
        "jobz='V' results differ for mfi_zheev")
    call assert(all(abs(matmul(conjg(transpose(A_in)), A_in) - ident) < sqrt(epsilon(1.0_wp))), &
        "eigenvectors not orthonormal for mfi_zheev")

    A_in = A
    W_mfi = 0.0_wp
    call mfi_zheev(A_in, W_mfi, jobz='N', uplo='L', info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))), &
        "uplo='L' results differ for mfi_zheev")

    A_in = A
    call mfi_zheev(A_in, W_short, info=info_mfi)
    call assert(info_mfi == -1001, "short w not rejected by mfi_zheev")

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


