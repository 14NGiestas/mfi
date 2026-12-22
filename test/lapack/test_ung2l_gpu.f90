  program test_ung2l_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: cung2l, zung2l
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
 call test_cung2l_gpu 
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
        "testing [34mc[0m mfi_ung2l ([32mGPU[0m) against [34mcung2l[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zung2l_gpu 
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
        "testing [33mz[0m mfi_ung2l ([32mGPU[0m) against [33mzung2l[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_cung2l_gpu
    use f77_lapack, only: cung2l, cgeqlf, cungql
    use mfi_blas
    use mfi_lapack, only: mfi_ung2l

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 5, N = 3, K = min(M,N)
    complex(REAL32) :: A(M,N), A1(M,N), A2(M,N), A3(M,N)
    complex(REAL32) :: TAU(K), TAU_BAD(N+1)
    complex(REAL32) :: work(128)
    real(REAL32) :: EYE(N,N), tol
    integer :: info, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    EYE = 0.0_wp
    do j = 1, N
        EYE(j,j) = 1.0_wp
    end do
    do j = 1, N
        do i = 1, M
            A(i,j) = 1.0_wp / real(i + j, wp)
        end do
    end do
    A(1,2) = cmplx(0.5_wp, 0.25_wp, wp)
    A(3,1) = cmplx(-0.75_wp, 0.5_wp, wp)

    ! QL factorization (f77, covered elsewhere)
    A1 = A
    call cgeqlf(M, N, A1, M, TAU, work, size(work), info)
    call assert(info == 0, "geqlf failed")

    ! Reference: the blocked ?orgql
    A2 = A1
    call cungql(M, N, K, A2, M, TAU, work, size(work), info)
    call assert(info == 0, "reference Q generation failed")

    ! mfi: unblocked
    A3 = A1
    call mfi_ung2l(A3, TAU, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(A3 - A2) <= tol * max(1.0_wp, maxval(abs(A2)))), &
        "different results for mfi_ung2l")

    ! Independent check: Q has orthonormal columns
    call assert(all(abs(matmul(conjg(transpose(A3)), A3) - EYE) <= 10*tol), &
        "mfi_ung2l: Q is not unitary")

    ! Error paths
    TAU_BAD = 0.0_wp
    A3 = A1
    call mfi_ung2l(A3, TAU_BAD, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(A3 == A1), &
        "k > n not rejected by mfi_ung2l or a modified")
    call mfi_ung2l(A(1:0,1:0), TAU(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_ung2l")

    call mfi_force_cpu()
end subroutine
subroutine test_zung2l_gpu
    use f77_lapack, only: zung2l, zgeqlf, zungql
    use mfi_blas
    use mfi_lapack, only: mfi_ung2l

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 5, N = 3, K = min(M,N)
    complex(REAL64) :: A(M,N), A1(M,N), A2(M,N), A3(M,N)
    complex(REAL64) :: TAU(K), TAU_BAD(N+1)
    complex(REAL64) :: work(128)
    real(REAL64) :: EYE(N,N), tol
    integer :: info, info_mfi, i, j

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    EYE = 0.0_wp
    do j = 1, N
        EYE(j,j) = 1.0_wp
    end do
    do j = 1, N
        do i = 1, M
            A(i,j) = 1.0_wp / real(i + j, wp)
        end do
    end do
    A(1,2) = cmplx(0.5_wp, 0.25_wp, wp)
    A(3,1) = cmplx(-0.75_wp, 0.5_wp, wp)

    ! QL factorization (f77, covered elsewhere)
    A1 = A
    call zgeqlf(M, N, A1, M, TAU, work, size(work), info)
    call assert(info == 0, "geqlf failed")

    ! Reference: the blocked ?orgql
    A2 = A1
    call zungql(M, N, K, A2, M, TAU, work, size(work), info)
    call assert(info == 0, "reference Q generation failed")

    ! mfi: unblocked
    A3 = A1
    call mfi_ung2l(A3, TAU, info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(A3 - A2) <= tol * max(1.0_wp, maxval(abs(A2)))), &
        "different results for mfi_ung2l")

    ! Independent check: Q has orthonormal columns
    call assert(all(abs(matmul(conjg(transpose(A3)), A3) - EYE) <= 10*tol), &
        "mfi_ung2l: Q is not unitary")

    ! Error paths
    TAU_BAD = 0.0_wp
    A3 = A1
    call mfi_ung2l(A3, TAU_BAD, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(A3 == A1), &
        "k > n not rejected by mfi_ung2l or a modified")
    call mfi_ung2l(A(1:0,1:0), TAU(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_ung2l")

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


