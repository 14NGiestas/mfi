  program test_sytri_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: ssytri, dsytri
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
 call test_ssytri_gpu 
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
        "testing [31ms[0m mfi_sytri ([32mGPU[0m) against [31mssytri[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dsytri_gpu 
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
        "testing [32md[0m mfi_sytri ([32mGPU[0m) against [32mdsytri[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_ssytri_gpu
    use f77_lapack, only: ssytri, ssytrf
    use mfi_blas
    use mfi_lapack, only: mfi_sytri, mfi_ssytri

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    real(REAL32) :: A(N,N), A_f(N,N), A_rf(N,N), A_mfi(N,N)
    real(REAL32) :: work(N)
    integer :: IPIV(N), info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    ! Indefinite symmetric/Hermitian matrix (factors differ from the inverse)
    A = 0.0_wp
    A(1,1) = 1.0_wp; A(2,2) = 1.0_wp; A(3,3) = 3.0_wp
    A(1,2) = cmplx(2.0_wp, 1.0_wp, wp); A(2,1) = cmplx(2.0_wp, -1.0_wp, wp)
    A(2,3) = cmplx(1.0_wp, 0.5_wp, wp); A(3,2) = cmplx(1.0_wp, -0.5_wp, wp)

    ! Factorize with the reference (Bunch-Kaufman)
    A_f = A
    block
        real(REAL32), allocatable :: work_q(:)
        allocate(work_q(1))
        lwork = -1
        call ssytrf('U', N, A_f, N, IPIV, work_q, lwork, info)
        call assert(info == 0, "workspace query failed for ssytrf")
        lwork = max(1, int(real(work_q(1), wp)))
        deallocate(work_q)
        allocate(work_q(lwork))
        A_f = A
        call ssytrf('U', N, A_f, N, IPIV, work_q, lwork, info)
        call assert(info == 0, "f77 ssytrf failed")
        deallocate(work_q)
    end block

    ! Test f77 interface
    A_rf = A_f
    call ssytri('U', N, A_rf, N, IPIV, work, info_rf)
    call assert(info_rf == 0, "f77 ssytri failed")

    ! Test mfi interface
    A_mfi = A_f
    call mfi_ssytri(A_mfi, IPIV, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(A_rf)))), &
                "different results for mfi_ssytri")

    ! Generic entry
    A_mfi = A_f
    call mfi_sytri(A_mfi, IPIV, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(A_rf)))), &
                "different results for mfi_sytri")

    ! Short ipiv and invalid uplo are rejected
    call mfi_ssytri(A_mfi, IPIV(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_ssytri")
    call mfi_ssytri(A_mfi, IPIV, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_ssytri")

    ! Lower triangle (factorize with 'L' first)
    block
        real(REAL32) :: A_fl(N,N)
        real(REAL32), allocatable :: wq(:)
        integer :: lw
        allocate(wq(1))
        lw = -1
        call ssytrf('L', N, A_f, N, IPIV, wq, lw, info)
        lw = max(1, int(real(wq(1), wp)))
        deallocate(wq)
        allocate(wq(lw))
        A_fl = A
        call ssytrf('L', N, A_fl, N, IPIV, wq, lw, info)
        call assert(info == 0, "f77 ssytrf failed (uplo='L')")
        deallocate(wq)
        A_rf = A_fl
        call ssytri('L', N, A_rf, N, IPIV, work, info_rf)
        A_mfi = A_fl
        call mfi_ssytri(A_mfi, IPIV, uplo='L', info=info_mfi)
    end block
    call assert(info_mfi == info_rf .and. &
                all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(A_rf)))), &
                "uplo='L' results differ for mfi_ssytri")

    ! n=0
    block
        real(REAL32) :: A0(0,0)
        integer :: ip0(0), info0
        call mfi_ssytri(A0, ip0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_ssytri")
    end block

    ! Short a (fewer rows than columns)
    block
        real(REAL32) :: A_bad(N-1,N)
        integer :: info0
        A_bad = 1.0_wp
        call mfi_ssytri(A_bad, IPIV, info=info0)
        call assert(info0 == -1001, "short a not rejected by mfi_ssytri")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dsytri_gpu
    use f77_lapack, only: dsytri, dsytrf
    use mfi_blas
    use mfi_lapack, only: mfi_sytri, mfi_dsytri

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    real(REAL64) :: A(N,N), A_f(N,N), A_rf(N,N), A_mfi(N,N)
    real(REAL64) :: work(N)
    integer :: IPIV(N), info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    ! Indefinite symmetric/Hermitian matrix (factors differ from the inverse)
    A = 0.0_wp
    A(1,1) = 1.0_wp; A(2,2) = 1.0_wp; A(3,3) = 3.0_wp
    A(1,2) = cmplx(2.0_wp, 1.0_wp, wp); A(2,1) = cmplx(2.0_wp, -1.0_wp, wp)
    A(2,3) = cmplx(1.0_wp, 0.5_wp, wp); A(3,2) = cmplx(1.0_wp, -0.5_wp, wp)

    ! Factorize with the reference (Bunch-Kaufman)
    A_f = A
    block
        real(REAL64), allocatable :: work_q(:)
        allocate(work_q(1))
        lwork = -1
        call dsytrf('U', N, A_f, N, IPIV, work_q, lwork, info)
        call assert(info == 0, "workspace query failed for dsytrf")
        lwork = max(1, int(real(work_q(1), wp)))
        deallocate(work_q)
        allocate(work_q(lwork))
        A_f = A
        call dsytrf('U', N, A_f, N, IPIV, work_q, lwork, info)
        call assert(info == 0, "f77 dsytrf failed")
        deallocate(work_q)
    end block

    ! Test f77 interface
    A_rf = A_f
    call dsytri('U', N, A_rf, N, IPIV, work, info_rf)
    call assert(info_rf == 0, "f77 dsytri failed")

    ! Test mfi interface
    A_mfi = A_f
    call mfi_dsytri(A_mfi, IPIV, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(A_rf)))), &
                "different results for mfi_dsytri")

    ! Generic entry
    A_mfi = A_f
    call mfi_sytri(A_mfi, IPIV, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(A_rf)))), &
                "different results for mfi_sytri")

    ! Short ipiv and invalid uplo are rejected
    call mfi_dsytri(A_mfi, IPIV(1:1), info=info_mfi)
    call assert(info_mfi == -1001, "short ipiv not rejected by mfi_dsytri")
    call mfi_dsytri(A_mfi, IPIV, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_dsytri")

    ! Lower triangle (factorize with 'L' first)
    block
        real(REAL64) :: A_fl(N,N)
        real(REAL64), allocatable :: wq(:)
        integer :: lw
        allocate(wq(1))
        lw = -1
        call dsytrf('L', N, A_f, N, IPIV, wq, lw, info)
        lw = max(1, int(real(wq(1), wp)))
        deallocate(wq)
        allocate(wq(lw))
        A_fl = A
        call dsytrf('L', N, A_fl, N, IPIV, wq, lw, info)
        call assert(info == 0, "f77 dsytrf failed (uplo='L')")
        deallocate(wq)
        A_rf = A_fl
        call dsytri('L', N, A_rf, N, IPIV, work, info_rf)
        A_mfi = A_fl
        call mfi_dsytri(A_mfi, IPIV, uplo='L', info=info_mfi)
    end block
    call assert(info_mfi == info_rf .and. &
                all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(A_rf)))), &
                "uplo='L' results differ for mfi_dsytri")

    ! n=0
    block
        real(REAL64) :: A0(0,0)
        integer :: ip0(0), info0
        call mfi_dsytri(A0, ip0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_dsytri")
    end block

    ! Short a (fewer rows than columns)
    block
        real(REAL64) :: A_bad(N-1,N)
        integer :: info0
        A_bad = 1.0_wp
        call mfi_dsytri(A_bad, IPIV, info=info0)
        call assert(info0 == -1001, "short a not rejected by mfi_dsytri")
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


