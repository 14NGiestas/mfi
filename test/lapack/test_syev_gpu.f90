  program test_syev_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: ssyev, dsyev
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
 call test_ssyev_gpu 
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
        "testing [31ms[0m mfi_syev ([32mGPU[0m) against [31mssyev[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dsyev_gpu 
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
        "testing [32md[0m mfi_syev ([32mGPU[0m) against [32mdsyev[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_ssyev_gpu
    use f77_lapack, only: ssyev, f77_syev
    use mfi_blas
    use mfi_lapack, only: mfi_syev, mfi_ssyev

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    real(REAL32) :: A(N,N), A_in(N,N)
    real(REAL32) :: W(N), W_rf(N), W_mfi(N)
    real(REAL32) :: ident(N,N)
    integer :: i
    real(REAL32) :: W_short(1)
    real(REAL32), allocatable :: rwork(:)
    real(REAL32), allocatable :: work(:)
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
    allocate(work(1))
    lwork = -1
    call ssyev('N', 'U', N, A_in, N, W, work, lwork, info)
    call assert(info == 0, "workspace query failed for ssyev")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    call ssyev('N', 'U', N, A_in, N, W, work, lwork, info)
    W_rf = W
    info_rf = info
    deallocate(work)
    call assert(info_rf == 0, "f77 ssyev failed")

    ! Test mfi interface (short form)
    A_in = A
    W_mfi = 0.0_wp
    call mfi_ssyev(A_in, W_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_ssyev")

    ! Test mfi interface (full form)
    A_in = A
    W_mfi = 0.0_wp
    call mfi_syev(A_in, W_mfi, jobz='N', uplo='U', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_syev")

    ! Wrapper paths: jobz='V' and the short-W guard
    A_in = A
    W_mfi = 0.0_wp
    call mfi_ssyev(A_in, W_mfi, jobz='V', uplo='U', info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))), &
        "jobz='V' results differ for mfi_ssyev")
    call assert(all(abs(matmul(transpose(A_in), A_in) - ident) < sqrt(epsilon(1.0_wp))), &
        "eigenvectors not orthonormal for mfi_ssyev")

    A_in = A
    W_mfi = 0.0_wp
    call mfi_ssyev(A_in, W_mfi, jobz='N', uplo='L', info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))), &
        "uplo='L' results differ for mfi_ssyev")

    A_in = A
    call mfi_ssyev(A_in, W_short, info=info_mfi)
    call assert(info_mfi == -1001, "short w not rejected by mfi_ssyev")

    call mfi_force_cpu()
end subroutine
subroutine test_dsyev_gpu
    use f77_lapack, only: dsyev, f77_syev
    use mfi_blas
    use mfi_lapack, only: mfi_syev, mfi_dsyev

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    real(REAL64) :: A(N,N), A_in(N,N)
    real(REAL64) :: W(N), W_rf(N), W_mfi(N)
    real(REAL64) :: ident(N,N)
    integer :: i
    real(REAL64) :: W_short(1)
    real(REAL64), allocatable :: rwork(:)
    real(REAL64), allocatable :: work(:)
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
    allocate(work(1))
    lwork = -1
    call dsyev('N', 'U', N, A_in, N, W, work, lwork, info)
    call assert(info == 0, "workspace query failed for dsyev")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    call dsyev('N', 'U', N, A_in, N, W, work, lwork, info)
    W_rf = W
    info_rf = info
    deallocate(work)
    call assert(info_rf == 0, "f77 dsyev failed")

    ! Test mfi interface (short form)
    A_in = A
    W_mfi = 0.0_wp
    call mfi_dsyev(A_in, W_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dsyev")

    ! Test mfi interface (full form)
    A_in = A
    W_mfi = 0.0_wp
    call mfi_syev(A_in, W_mfi, jobz='N', uplo='U', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_syev")

    ! Wrapper paths: jobz='V' and the short-W guard
    A_in = A
    W_mfi = 0.0_wp
    call mfi_dsyev(A_in, W_mfi, jobz='V', uplo='U', info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))), &
        "jobz='V' results differ for mfi_dsyev")
    call assert(all(abs(matmul(transpose(A_in), A_in) - ident) < sqrt(epsilon(1.0_wp))), &
        "eigenvectors not orthonormal for mfi_dsyev")

    A_in = A
    W_mfi = 0.0_wp
    call mfi_dsyev(A_in, W_mfi, jobz='N', uplo='L', info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))), &
        "uplo='L' results differ for mfi_dsyev")

    A_in = A
    call mfi_dsyev(A_in, W_short, info=info_mfi)
    call assert(info_mfi == -1001, "short w not rejected by mfi_dsyev")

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


