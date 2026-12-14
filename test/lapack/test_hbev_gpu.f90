  program test_hbev_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: chbev, zhbev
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
 call test_chbev_gpu 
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
        "testing [34mc[0m mfi_hbev ([32mGPU[0m) against [34mchbev[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zhbev_gpu 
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
        "testing [33mz[0m mfi_hbev ([32mGPU[0m) against [33mzhbev[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_chbev_gpu
    use f77_lapack, only: chbev, f77_hbev
    use mfi_blas
    use mfi_lapack, only: mfi_hbev, mfi_chbev

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, KD = 1
    complex(REAL32) :: AB(KD+1,N), AB_in(KD+1,N)
    real(REAL32) :: W(N), W_rf(N), W_mfi(N)
    real(REAL32) :: W_short(1)
    complex(REAL32) :: Z(N,N), Z_short(N,N-1)
    real(REAL32) :: ident(N,N)
    integer :: i
    real(REAL32), allocatable :: rwork(:)
    complex(REAL32) :: Z_dummy(1,1)
    complex(REAL32), allocatable :: work(:)
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ident = 0.0_wp
    do i = 1, N
        ident(i,i) = 1.0_wp
    end do

    ! Symmetric/Hermitian band matrix: diagonal 4, off-diagonal -1 (UPLO='U')
    AB = 0.0_wp
    AB(KD+1,:) = 4.0_wp
    AB(KD,2:N) = -1.0_wp

    ! Test f77 interface (WORK(3N-2) is required)
    AB_in = AB
    allocate(work(3*N-2))
    allocate(rwork(3*N-2))
    call chbev('N', 'U', N, KD, AB_in, KD+1, W, Z_dummy, 1, work, rwork, info)
    W_rf = W
    info_rf = info
    deallocate(work)
    deallocate(rwork)
    call assert(info_rf == 0, "f77 chbev failed")

    ! Test mfi interface (short form)
    AB_in = AB
    W_mfi = 0.0_wp
    call mfi_chbev(AB_in, W_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_chbev")

    ! Test mfi interface (full form)
    AB_in = AB
    W_mfi = 0.0_wp
    call mfi_hbev(AB_in, W_mfi, jobz='N', uplo='U', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_hbev")

    ! Wrapper paths: z output present and the short-W guard
    AB_in = AB
    W_mfi = 0.0_wp
    Z = 0.0_wp
    call mfi_chbev(AB_in, W_mfi, z=Z, jobz='V', uplo='U', info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))), &
        "jobz='V' results differ for mfi_chbev")
    call assert(all(abs(matmul(conjg(transpose(Z)), Z) - ident) < sqrt(epsilon(1.0_wp))), &
        "eigenvectors not orthonormal for mfi_chbev")

    AB_in = AB
    call mfi_chbev(AB_in, W_mfi, jobz='V', info=info_mfi)
    call assert(info_mfi == -1001, "jobz='V' without z not rejected by mfi_chbev")

    Z_short = 0.0_wp
    call mfi_chbev(AB_in, W_mfi, z=Z_short, jobz='V', info=info_mfi)
    call assert(info_mfi == -1001, "short z not rejected by mfi_chbev")

    AB_in = AB
    call mfi_chbev(AB_in, W_short, info=info_mfi)
    call assert(info_mfi == -1001, "short w not rejected by mfi_chbev")

    ! n=0 is a valid empty problem
    block
        complex(REAL32) :: AB_empty(0,0), Z_empty(0,0)
        real(REAL32) :: W_empty(0)
        integer :: info_empty
        call mfi_chbev(AB_empty, W_empty, info=info_empty)
        call assert(info_empty == 0, "n=0 should succeed for mfi_chbev")
        call mfi_chbev(AB_empty, W_empty, z=Z_empty, jobz='V', info=info_empty)
        call assert(info_empty == 0, "n=0 with z should succeed for mfi_chbev")
        call mfi_chbev(AB_empty, W_empty, jobz='X', info=info_empty)
        call assert(info_empty == -1001, "invalid jobz not rejected by mfi_chbev")
    end block

    ! Lower-triangle storage gives the same eigenvalues
    AB_in = 0.0_wp
    AB_in(1,:) = 4.0_wp
    AB_in(2,1:N-1) = -1.0_wp
    W_mfi = 0.0_wp
    call mfi_chbev(AB_in, W_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))), &
        "uplo='L' results differ for mfi_chbev")

    call mfi_force_cpu()
end subroutine
subroutine test_zhbev_gpu
    use f77_lapack, only: zhbev, f77_hbev
    use mfi_blas
    use mfi_lapack, only: mfi_hbev, mfi_zhbev

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, KD = 1
    complex(REAL64) :: AB(KD+1,N), AB_in(KD+1,N)
    real(REAL64) :: W(N), W_rf(N), W_mfi(N)
    real(REAL64) :: W_short(1)
    complex(REAL64) :: Z(N,N), Z_short(N,N-1)
    real(REAL64) :: ident(N,N)
    integer :: i
    real(REAL64), allocatable :: rwork(:)
    complex(REAL64) :: Z_dummy(1,1)
    complex(REAL64), allocatable :: work(:)
    integer :: info, info_rf, info_mfi

    call mfi_force_gpu()

    ident = 0.0_wp
    do i = 1, N
        ident(i,i) = 1.0_wp
    end do

    ! Symmetric/Hermitian band matrix: diagonal 4, off-diagonal -1 (UPLO='U')
    AB = 0.0_wp
    AB(KD+1,:) = 4.0_wp
    AB(KD,2:N) = -1.0_wp

    ! Test f77 interface (WORK(3N-2) is required)
    AB_in = AB
    allocate(work(3*N-2))
    allocate(rwork(3*N-2))
    call zhbev('N', 'U', N, KD, AB_in, KD+1, W, Z_dummy, 1, work, rwork, info)
    W_rf = W
    info_rf = info
    deallocate(work)
    deallocate(rwork)
    call assert(info_rf == 0, "f77 zhbev failed")

    ! Test mfi interface (short form)
    AB_in = AB
    W_mfi = 0.0_wp
    call mfi_zhbev(AB_in, W_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_zhbev")

    ! Test mfi interface (full form)
    AB_in = AB
    W_mfi = 0.0_wp
    call mfi_hbev(AB_in, W_mfi, jobz='N', uplo='U', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_hbev")

    ! Wrapper paths: z output present and the short-W guard
    AB_in = AB
    W_mfi = 0.0_wp
    Z = 0.0_wp
    call mfi_zhbev(AB_in, W_mfi, z=Z, jobz='V', uplo='U', info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))), &
        "jobz='V' results differ for mfi_zhbev")
    call assert(all(abs(matmul(conjg(transpose(Z)), Z) - ident) < sqrt(epsilon(1.0_wp))), &
        "eigenvectors not orthonormal for mfi_zhbev")

    AB_in = AB
    call mfi_zhbev(AB_in, W_mfi, jobz='V', info=info_mfi)
    call assert(info_mfi == -1001, "jobz='V' without z not rejected by mfi_zhbev")

    Z_short = 0.0_wp
    call mfi_zhbev(AB_in, W_mfi, z=Z_short, jobz='V', info=info_mfi)
    call assert(info_mfi == -1001, "short z not rejected by mfi_zhbev")

    AB_in = AB
    call mfi_zhbev(AB_in, W_short, info=info_mfi)
    call assert(info_mfi == -1001, "short w not rejected by mfi_zhbev")

    ! n=0 is a valid empty problem
    block
        complex(REAL64) :: AB_empty(0,0), Z_empty(0,0)
        real(REAL64) :: W_empty(0)
        integer :: info_empty
        call mfi_zhbev(AB_empty, W_empty, info=info_empty)
        call assert(info_empty == 0, "n=0 should succeed for mfi_zhbev")
        call mfi_zhbev(AB_empty, W_empty, z=Z_empty, jobz='V', info=info_empty)
        call assert(info_empty == 0, "n=0 with z should succeed for mfi_zhbev")
        call mfi_zhbev(AB_empty, W_empty, jobz='X', info=info_empty)
        call assert(info_empty == -1001, "invalid jobz not rejected by mfi_zhbev")
    end block

    ! Lower-triangle storage gives the same eigenvalues
    AB_in = 0.0_wp
    AB_in(1,:) = 4.0_wp
    AB_in(2,1:N-1) = -1.0_wp
    W_mfi = 0.0_wp
    call mfi_zhbev(AB_in, W_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))), &
        "uplo='L' results differ for mfi_zhbev")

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


