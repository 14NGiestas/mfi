  program test_laqge_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: slaqge, dlaqge, claqge, zlaqge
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
 call test_slaqge_gpu 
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
        "testing [31ms[0m mfi_laqge ([32mGPU[0m) against [31mslaqge[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dlaqge_gpu 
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
        "testing [32md[0m mfi_laqge ([32mGPU[0m) against [32mdlaqge[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_claqge_gpu 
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
        "testing [34mc[0m mfi_laqge ([32mGPU[0m) against [34mclaqge[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zlaqge_gpu 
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
        "testing [33mz[0m mfi_laqge ([32mGPU[0m) against [33mzlaqge[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_slaqge_gpu
    use f77_lapack, only: slaqge, sgeequ
    use mfi_blas
    use mfi_lapack, only: mfi_laqge, mfi_slaqge

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 3, N = 3
    real(REAL32), parameter :: tol = 10*epsilon(1.0_wp)
    real(REAL32) :: A(M,N), A_rf(M,N), A_mfi(M,N)
    real(REAL32) :: R(M), C(N), rowcnd, colcnd, amax
    character :: equed_rf, equed_mfi
    integer :: info

    call mfi_force_gpu()

    ! Matrix with very different row scales -> row equilibration expected
    A = 0.0_wp
    A(1,1) = 1.0e-10_wp
    A(2,2) = 1.0_wp
    A(3,3) = 1.0e+10_wp

    call sgeequ(M, N, A, M, R, C, rowcnd, colcnd, amax, info)
    call assert(info == 0, "geequ setup failed for slaqge")

    A_rf = A
    call slaqge(M, N, A_rf, M, R, C, rowcnd, colcnd, amax, equed_rf)

    A_mfi = A
    call mfi_slaqge(A_mfi, R, C, rowcnd, colcnd, amax, equed_mfi)
    call assert(equed_mfi == equed_rf, "mfi_slaqge equed differs")
    call assert(all(abs(A_mfi - A_rf) < tol), "mfi_slaqge A differs")

    ! Generic entry, equed omitted
    A_mfi = A
    call mfi_laqge(A_mfi, R, C, rowcnd, colcnd, amax)
    call assert(all(abs(A_mfi - A_rf) < tol), "mfi_laqge (no equed) differs")

    ! No equilibration when factors are already good
    A_rf = A
    call slaqge(M, N, A_rf, M, R, C, 1.0_wp, 1.0_wp, amax, equed_rf)
    A_mfi = A
    call mfi_slaqge(A_mfi, R, C, 1.0_wp, 1.0_wp, amax, equed_mfi)
    call assert(equed_mfi == equed_rf .and. equed_mfi == 'N', "mfi_slaqge should report N")
    call assert(all(abs(A_mfi - A_rf) < tol), "mfi_slaqge N-case A differs")

    ! Short r/c is ignored (no crash, equed N)
    A_mfi = A
    call mfi_slaqge(A_mfi, R(1:1), C, rowcnd, colcnd, amax, equed_mfi)
    call assert(equed_mfi == 'N', "mfi_slaqge short r should be ignored")
    call assert(all(abs(A_mfi - A) < tol), "mfi_slaqge short r modified A")

    call mfi_force_cpu()
end subroutine
subroutine test_dlaqge_gpu
    use f77_lapack, only: dlaqge, dgeequ
    use mfi_blas
    use mfi_lapack, only: mfi_laqge, mfi_dlaqge

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 3, N = 3
    real(REAL64), parameter :: tol = 10*epsilon(1.0_wp)
    real(REAL64) :: A(M,N), A_rf(M,N), A_mfi(M,N)
    real(REAL64) :: R(M), C(N), rowcnd, colcnd, amax
    character :: equed_rf, equed_mfi
    integer :: info

    call mfi_force_gpu()

    ! Matrix with very different row scales -> row equilibration expected
    A = 0.0_wp
    A(1,1) = 1.0e-10_wp
    A(2,2) = 1.0_wp
    A(3,3) = 1.0e+10_wp

    call dgeequ(M, N, A, M, R, C, rowcnd, colcnd, amax, info)
    call assert(info == 0, "geequ setup failed for dlaqge")

    A_rf = A
    call dlaqge(M, N, A_rf, M, R, C, rowcnd, colcnd, amax, equed_rf)

    A_mfi = A
    call mfi_dlaqge(A_mfi, R, C, rowcnd, colcnd, amax, equed_mfi)
    call assert(equed_mfi == equed_rf, "mfi_dlaqge equed differs")
    call assert(all(abs(A_mfi - A_rf) < tol), "mfi_dlaqge A differs")

    ! Generic entry, equed omitted
    A_mfi = A
    call mfi_laqge(A_mfi, R, C, rowcnd, colcnd, amax)
    call assert(all(abs(A_mfi - A_rf) < tol), "mfi_laqge (no equed) differs")

    ! No equilibration when factors are already good
    A_rf = A
    call dlaqge(M, N, A_rf, M, R, C, 1.0_wp, 1.0_wp, amax, equed_rf)
    A_mfi = A
    call mfi_dlaqge(A_mfi, R, C, 1.0_wp, 1.0_wp, amax, equed_mfi)
    call assert(equed_mfi == equed_rf .and. equed_mfi == 'N', "mfi_dlaqge should report N")
    call assert(all(abs(A_mfi - A_rf) < tol), "mfi_dlaqge N-case A differs")

    ! Short r/c is ignored (no crash, equed N)
    A_mfi = A
    call mfi_dlaqge(A_mfi, R(1:1), C, rowcnd, colcnd, amax, equed_mfi)
    call assert(equed_mfi == 'N', "mfi_dlaqge short r should be ignored")
    call assert(all(abs(A_mfi - A) < tol), "mfi_dlaqge short r modified A")

    call mfi_force_cpu()
end subroutine
subroutine test_claqge_gpu
    use f77_lapack, only: claqge, cgeequ
    use mfi_blas
    use mfi_lapack, only: mfi_laqge, mfi_claqge

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 3, N = 3
    real(REAL32), parameter :: tol = 10*epsilon(1.0_wp)
    complex(REAL32) :: A(M,N), A_rf(M,N), A_mfi(M,N)
    real(REAL32) :: R(M), C(N), rowcnd, colcnd, amax
    character :: equed_rf, equed_mfi
    integer :: info

    call mfi_force_gpu()

    ! Matrix with very different row scales -> row equilibration expected
    A = 0.0_wp
    A(1,1) = 1.0e-10_wp
    A(2,2) = 1.0_wp
    A(3,3) = 1.0e+10_wp

    call cgeequ(M, N, A, M, R, C, rowcnd, colcnd, amax, info)
    call assert(info == 0, "geequ setup failed for claqge")

    A_rf = A
    call claqge(M, N, A_rf, M, R, C, rowcnd, colcnd, amax, equed_rf)

    A_mfi = A
    call mfi_claqge(A_mfi, R, C, rowcnd, colcnd, amax, equed_mfi)
    call assert(equed_mfi == equed_rf, "mfi_claqge equed differs")
    call assert(all(abs(A_mfi - A_rf) < tol), "mfi_claqge A differs")

    ! Generic entry, equed omitted
    A_mfi = A
    call mfi_laqge(A_mfi, R, C, rowcnd, colcnd, amax)
    call assert(all(abs(A_mfi - A_rf) < tol), "mfi_laqge (no equed) differs")

    ! No equilibration when factors are already good
    A_rf = A
    call claqge(M, N, A_rf, M, R, C, 1.0_wp, 1.0_wp, amax, equed_rf)
    A_mfi = A
    call mfi_claqge(A_mfi, R, C, 1.0_wp, 1.0_wp, amax, equed_mfi)
    call assert(equed_mfi == equed_rf .and. equed_mfi == 'N', "mfi_claqge should report N")
    call assert(all(abs(A_mfi - A_rf) < tol), "mfi_claqge N-case A differs")

    ! Short r/c is ignored (no crash, equed N)
    A_mfi = A
    call mfi_claqge(A_mfi, R(1:1), C, rowcnd, colcnd, amax, equed_mfi)
    call assert(equed_mfi == 'N', "mfi_claqge short r should be ignored")
    call assert(all(abs(A_mfi - A) < tol), "mfi_claqge short r modified A")

    call mfi_force_cpu()
end subroutine
subroutine test_zlaqge_gpu
    use f77_lapack, only: zlaqge, zgeequ
    use mfi_blas
    use mfi_lapack, only: mfi_laqge, mfi_zlaqge

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 3, N = 3
    real(REAL64), parameter :: tol = 10*epsilon(1.0_wp)
    complex(REAL64) :: A(M,N), A_rf(M,N), A_mfi(M,N)
    real(REAL64) :: R(M), C(N), rowcnd, colcnd, amax
    character :: equed_rf, equed_mfi
    integer :: info

    call mfi_force_gpu()

    ! Matrix with very different row scales -> row equilibration expected
    A = 0.0_wp
    A(1,1) = 1.0e-10_wp
    A(2,2) = 1.0_wp
    A(3,3) = 1.0e+10_wp

    call zgeequ(M, N, A, M, R, C, rowcnd, colcnd, amax, info)
    call assert(info == 0, "geequ setup failed for zlaqge")

    A_rf = A
    call zlaqge(M, N, A_rf, M, R, C, rowcnd, colcnd, amax, equed_rf)

    A_mfi = A
    call mfi_zlaqge(A_mfi, R, C, rowcnd, colcnd, amax, equed_mfi)
    call assert(equed_mfi == equed_rf, "mfi_zlaqge equed differs")
    call assert(all(abs(A_mfi - A_rf) < tol), "mfi_zlaqge A differs")

    ! Generic entry, equed omitted
    A_mfi = A
    call mfi_laqge(A_mfi, R, C, rowcnd, colcnd, amax)
    call assert(all(abs(A_mfi - A_rf) < tol), "mfi_laqge (no equed) differs")

    ! No equilibration when factors are already good
    A_rf = A
    call zlaqge(M, N, A_rf, M, R, C, 1.0_wp, 1.0_wp, amax, equed_rf)
    A_mfi = A
    call mfi_zlaqge(A_mfi, R, C, 1.0_wp, 1.0_wp, amax, equed_mfi)
    call assert(equed_mfi == equed_rf .and. equed_mfi == 'N', "mfi_zlaqge should report N")
    call assert(all(abs(A_mfi - A_rf) < tol), "mfi_zlaqge N-case A differs")

    ! Short r/c is ignored (no crash, equed N)
    A_mfi = A
    call mfi_zlaqge(A_mfi, R(1:1), C, rowcnd, colcnd, amax, equed_mfi)
    call assert(equed_mfi == 'N', "mfi_zlaqge short r should be ignored")
    call assert(all(abs(A_mfi - A) < tol), "mfi_zlaqge short r modified A")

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


