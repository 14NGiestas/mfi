  program test_hpev_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: chpev, zhpev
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
 call test_chpev_gpu 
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
        "testing [34mc[0m mfi_hpev ([32mGPU[0m) against [34mchpev[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zhpev_gpu 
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
        "testing [33mz[0m mfi_hpev ([32mGPU[0m) against [33mzhpev[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_chpev_gpu
    use f77_lapack, only: chpev, f77_hpev
    use mfi_blas
    use mfi_lapack, only: mfi_hpev, mfi_chpev

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NP = N*(N+1)/2
    complex(REAL32) :: AP(NP), AP_in(NP)
    real(REAL32) :: W(N), W_rf(N), W_mfi(N)
    complex(REAL32) :: AP_short(NP-1)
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

    ! Packed upper triangle of the matrix with diagonal 4 and off-diagonal -1
    AP = 0.0_wp
    AP(1) = 4.0_wp; AP(2) = -1.0_wp; AP(3) = 4.0_wp
    AP(4) = 0.0_wp; AP(5) = -1.0_wp; AP(6) = 4.0_wp
    AP(7) = 0.0_wp; AP(8) = 0.0_wp; AP(9) = -1.0_wp; AP(10) = 4.0_wp

    ! Test f77 interface (WORK(3N-2) is required)
    AP_in = AP
    allocate(work(3*N))
    allocate(rwork(3*N-2))
    call chpev('N', 'U', N, AP_in, W, Z_dummy, 1, work, rwork, info)
    W_rf = W
    info_rf = info
    deallocate(work)
    deallocate(rwork)
    call assert(info_rf == 0, "f77 chpev failed")

    ! Test mfi interface (short form)
    AP_in = AP
    W_mfi = 0.0_wp
    call mfi_chpev(AP_in, W_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_chpev")

    ! Test mfi interface (full form)
    AP_in = AP
    W_mfi = 0.0_wp
    call mfi_hpev(AP_in, W_mfi, jobz='N', uplo='U', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_hpev")

    ! Wrapper paths: z output, short-W and short-AP guards
    AP_in = AP
    W_mfi = 0.0_wp
    Z = 0.0_wp
    call mfi_chpev(AP_in, W_mfi, z=Z, jobz='V', uplo='U', info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))), &
        "jobz='V' results differ for mfi_chpev")
    call assert(all(abs(matmul(conjg(transpose(Z)), Z) - ident) < sqrt(epsilon(1.0_wp))), &
        "eigenvectors not orthonormal for mfi_chpev")

    AP_in = AP
    call mfi_chpev(AP_in, W_mfi, jobz='V', info=info_mfi)
    call assert(info_mfi == -1001, "jobz='V' without z not rejected by mfi_chpev")

    Z_short = 0.0_wp
    call mfi_chpev(AP_in, W_mfi, z=Z_short, jobz='V', info=info_mfi)
    call assert(info_mfi == -1001, "short z not rejected by mfi_chpev")

    AP_short = 0.0_wp
    call mfi_chpev(AP_short, W_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short ap not rejected by mfi_chpev")

    ! n=0 is a valid empty problem
    block
        complex(REAL32) :: AP_empty(0), Z_empty(0,0)
        real(REAL32) :: W_empty(0)
        integer :: info_empty
        call mfi_chpev(AP_empty, W_empty, info=info_empty)
        call assert(info_empty == 0, "n=0 should succeed for mfi_chpev")
        call mfi_chpev(AP_empty, W_empty, z=Z_empty, jobz='V', info=info_empty)
        call assert(info_empty == 0, "n=0 with z should succeed for mfi_chpev")
        call mfi_chpev(AP_empty, W_empty, jobz='X', info=info_empty)
        call assert(info_empty == -1001, "invalid jobz not rejected by mfi_chpev")
    end block

    ! Lower-triangle storage gives the same eigenvalues
    AP_in = 0.0_wp
    AP_in(1) = 4.0_wp; AP_in(2) = -1.0_wp
    AP_in(5) = 4.0_wp; AP_in(6) = -1.0_wp
    AP_in(8) = 4.0_wp; AP_in(9) = -1.0_wp; AP_in(10) = 4.0_wp
    W_mfi = 0.0_wp
    call mfi_chpev(AP_in, W_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))), &
        "uplo='L' results differ for mfi_chpev")

    call mfi_force_cpu()
end subroutine
subroutine test_zhpev_gpu
    use f77_lapack, only: zhpev, f77_hpev
    use mfi_blas
    use mfi_lapack, only: mfi_hpev, mfi_zhpev

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NP = N*(N+1)/2
    complex(REAL64) :: AP(NP), AP_in(NP)
    real(REAL64) :: W(N), W_rf(N), W_mfi(N)
    complex(REAL64) :: AP_short(NP-1)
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

    ! Packed upper triangle of the matrix with diagonal 4 and off-diagonal -1
    AP = 0.0_wp
    AP(1) = 4.0_wp; AP(2) = -1.0_wp; AP(3) = 4.0_wp
    AP(4) = 0.0_wp; AP(5) = -1.0_wp; AP(6) = 4.0_wp
    AP(7) = 0.0_wp; AP(8) = 0.0_wp; AP(9) = -1.0_wp; AP(10) = 4.0_wp

    ! Test f77 interface (WORK(3N-2) is required)
    AP_in = AP
    allocate(work(3*N))
    allocate(rwork(3*N-2))
    call zhpev('N', 'U', N, AP_in, W, Z_dummy, 1, work, rwork, info)
    W_rf = W
    info_rf = info
    deallocate(work)
    deallocate(rwork)
    call assert(info_rf == 0, "f77 zhpev failed")

    ! Test mfi interface (short form)
    AP_in = AP
    W_mfi = 0.0_wp
    call mfi_zhpev(AP_in, W_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_zhpev")

    ! Test mfi interface (full form)
    AP_in = AP
    W_mfi = 0.0_wp
    call mfi_hpev(AP_in, W_mfi, jobz='N', uplo='U', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_hpev")

    ! Wrapper paths: z output, short-W and short-AP guards
    AP_in = AP
    W_mfi = 0.0_wp
    Z = 0.0_wp
    call mfi_zhpev(AP_in, W_mfi, z=Z, jobz='V', uplo='U', info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))), &
        "jobz='V' results differ for mfi_zhpev")
    call assert(all(abs(matmul(conjg(transpose(Z)), Z) - ident) < sqrt(epsilon(1.0_wp))), &
        "eigenvectors not orthonormal for mfi_zhpev")

    AP_in = AP
    call mfi_zhpev(AP_in, W_mfi, jobz='V', info=info_mfi)
    call assert(info_mfi == -1001, "jobz='V' without z not rejected by mfi_zhpev")

    Z_short = 0.0_wp
    call mfi_zhpev(AP_in, W_mfi, z=Z_short, jobz='V', info=info_mfi)
    call assert(info_mfi == -1001, "short z not rejected by mfi_zhpev")

    AP_short = 0.0_wp
    call mfi_zhpev(AP_short, W_mfi, info=info_mfi)
    call assert(info_mfi == -1001, "short ap not rejected by mfi_zhpev")

    ! n=0 is a valid empty problem
    block
        complex(REAL64) :: AP_empty(0), Z_empty(0,0)
        real(REAL64) :: W_empty(0)
        integer :: info_empty
        call mfi_zhpev(AP_empty, W_empty, info=info_empty)
        call assert(info_empty == 0, "n=0 should succeed for mfi_zhpev")
        call mfi_zhpev(AP_empty, W_empty, z=Z_empty, jobz='V', info=info_empty)
        call assert(info_empty == 0, "n=0 with z should succeed for mfi_zhpev")
        call mfi_zhpev(AP_empty, W_empty, jobz='X', info=info_empty)
        call assert(info_empty == -1001, "invalid jobz not rejected by mfi_zhpev")
    end block

    ! Lower-triangle storage gives the same eigenvalues
    AP_in = 0.0_wp
    AP_in(1) = 4.0_wp; AP_in(2) = -1.0_wp
    AP_in(5) = 4.0_wp; AP_in(6) = -1.0_wp
    AP_in(8) = 4.0_wp; AP_in(9) = -1.0_wp; AP_in(10) = 4.0_wp
    W_mfi = 0.0_wp
    call mfi_zhpev(AP_in, W_mfi, uplo='L', info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(W_mfi - W_rf) < sqrt(epsilon(1.0_wp))), &
        "uplo='L' results differ for mfi_zhpev")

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


