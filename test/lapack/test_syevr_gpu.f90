  program test_syevr_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: ssyevr, dsyevr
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
 call test_ssyevr_gpu 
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
        "testing [31ms[0m mfi_syevr ([32mGPU[0m) against [31mssyevr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dsyevr_gpu 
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
        "testing [32md[0m mfi_syevr ([32mGPU[0m) against [32mdsyevr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_ssyevr_gpu
    use f77_lapack, only: ssyevr, f77_syevr
    use mfi_blas
    use mfi_lapack, only: mfi_syevr, mfi_ssyevr


    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    real(REAL32) :: A(N,N), A_copy(N,N), Z(N,N), Z_rf(N,N)
    real(REAL32) :: W(N), W_rf(N)
    real(REAL32), allocatable :: work(:)
    integer, allocatable :: iwork(:), isuppz(:)
    integer :: info, info_rf, info_mfi, M, M_rf
    character :: jobz = 'V', uplo = 'U', range = 'A'
    real(REAL32) :: vl = 0.0_wp, vu = 0.0_wp
    integer :: il = 1, iu = N
    real(REAL32) :: abstol = 0.0_wp

    ! Create a symmetric/Hermitian test matrix
    A = 0.0_wp
    A(1,1) = 3.0_wp; A(1,2) = 1.0_wp; A(1,3) = 1.0_wp
    A(2,1) = 1.0_wp; A(2,2) = 2.0_wp; A(2,3) = 0.5_wp
    A(3,1) = 1.0_wp; A(3,2) = 0.5_wp; A(3,3) = 4.0_wp
    
    A_copy = A

    call mfi_force_gpu()

    ! Test f77 interface
    allocate(work(26*N), iwork(10*N), isuppz(N*2))
    call ssyevr(jobz, range, uplo, N, A_copy, N, vl, vu, il, iu, abstol, &
                 M_rf, W_rf, Z_rf, N, isuppz, work, size(work), iwork, size(iwork), info_rf)

    if (info_rf /= 0) then
        deallocate(work, iwork, isuppz)
        return
    end if

    ! Test mfi interface (short form)
    A_copy = A  ! Reset to original
    call mfi_ssyevr(A_copy, W, jobz=jobz, uplo=uplo, range=range, &
                     m=M, z=Z, isuppz=isuppz, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(W - W_rf) < sqrt(epsilon(1.0_wp))), &
                "different eigenvalues for mfi_ssyevr")

    ! Test mfi interface (full form)
    A_copy = A  ! Reset to original
    call mfi_syevr(A_copy, W, jobz=jobz, uplo=uplo, range=range, &
                 m=M, z=Z, isuppz=isuppz, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(W - W_rf) < sqrt(epsilon(1.0_wp))), &
                "different eigenvalues for mfi_syevr")

    ! Clean up
    deallocate(work, iwork, isuppz)

    call mfi_force_cpu()
end subroutine
subroutine test_dsyevr_gpu
    use f77_lapack, only: dsyevr, f77_syevr
    use mfi_blas
    use mfi_lapack, only: mfi_syevr, mfi_dsyevr


    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    real(REAL64) :: A(N,N), A_copy(N,N), Z(N,N), Z_rf(N,N)
    real(REAL64) :: W(N), W_rf(N)
    real(REAL64), allocatable :: work(:)
    integer, allocatable :: iwork(:), isuppz(:)
    integer :: info, info_rf, info_mfi, M, M_rf
    character :: jobz = 'V', uplo = 'U', range = 'A'
    real(REAL64) :: vl = 0.0_wp, vu = 0.0_wp
    integer :: il = 1, iu = N
    real(REAL64) :: abstol = 0.0_wp

    ! Create a symmetric/Hermitian test matrix
    A = 0.0_wp
    A(1,1) = 3.0_wp; A(1,2) = 1.0_wp; A(1,3) = 1.0_wp
    A(2,1) = 1.0_wp; A(2,2) = 2.0_wp; A(2,3) = 0.5_wp
    A(3,1) = 1.0_wp; A(3,2) = 0.5_wp; A(3,3) = 4.0_wp
    
    A_copy = A

    call mfi_force_gpu()

    ! Test f77 interface
    allocate(work(26*N), iwork(10*N), isuppz(N*2))
    call dsyevr(jobz, range, uplo, N, A_copy, N, vl, vu, il, iu, abstol, &
                 M_rf, W_rf, Z_rf, N, isuppz, work, size(work), iwork, size(iwork), info_rf)

    if (info_rf /= 0) then
        deallocate(work, iwork, isuppz)
        return
    end if

    ! Test mfi interface (short form)
    A_copy = A  ! Reset to original
    call mfi_dsyevr(A_copy, W, jobz=jobz, uplo=uplo, range=range, &
                     m=M, z=Z, isuppz=isuppz, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(W - W_rf) < sqrt(epsilon(1.0_wp))), &
                "different eigenvalues for mfi_dsyevr")

    ! Test mfi interface (full form)
    A_copy = A  ! Reset to original
    call mfi_syevr(A_copy, W, jobz=jobz, uplo=uplo, range=range, &
                 m=M, z=Z, isuppz=isuppz, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(W - W_rf) < sqrt(epsilon(1.0_wp))), &
                "different eigenvalues for mfi_syevr")

    ! Clean up
    deallocate(work, iwork, isuppz)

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


