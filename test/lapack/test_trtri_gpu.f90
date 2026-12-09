  program test_trtri_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: strtri, dtrtri, ctrtri, ztrtri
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
 call test_strtri_gpu 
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
        "testing [31ms[0m mfi_trtri ([32mGPU[0m) against [31mstrtri[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dtrtri_gpu 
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
        "testing [32md[0m mfi_trtri ([32mGPU[0m) against [32mdtrtri[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ctrtri_gpu 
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
        "testing [34mc[0m mfi_trtri ([32mGPU[0m) against [34mctrtri[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ztrtri_gpu 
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
        "testing [33mz[0m mfi_trtri ([32mGPU[0m) against [33mztrtri[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_strtri_gpu
    use f77_lapack, only: strtri, f77_trtri
    use mfi_blas
    use mfi_lapack, only: mfi_trtri, mfi_strtri

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    real(REAL32) :: A(N,N), A_in(N,N), A_rf(N,N)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Upper triangular matrix
    A = 0.0_wp
    A(1,1) = 2.0_wp; A(2,2) = 3.0_wp; A(3,3) = 6.0_wp
    A(1,2) = 1.0_wp; A(1,3) = 4.0_wp; A(2,3) = 5.0_wp

    ! Test f77 interface
    A_in = A
    call strtri('U', 'N', N, A_in, N, info_rf)
    A_rf = A_in
    call assert(info_rf == 0, "f77 strtri failed")

    ! Test mfi interface (defaults: uplo='U', diag='N')
    A_in = A
    call mfi_strtri(A_in, info=info_mfi)
    call assert(maxval(abs(A_in - A_rf)) < sqrt(epsilon(1.0_REAL32)), 'mfi_strtri' // ": mismatch")

    ! Test mfi interface (full form, lower triangle)
    A_in = transpose(A)
    call strtri('L', 'N', N, A_in, N, info_rf)
    A_rf = A_in
    A_in = transpose(A)
    call mfi_trtri(A_in, uplo='L', diag='N', info=info_mfi)
    call assert(maxval(abs(A_in - A_rf)) < sqrt(epsilon(1.0_REAL32)), 'mfi_trtri' // ": mismatch")

    ! Unit diagonal: the diagonal is not referenced, so a non-unit one must
    ! give the same result as the f77 reference
    A = 0.0_wp
    A(1,1) = 7.0_wp; A(2,2) = -3.0_wp; A(3,3) = 2.0_wp
    A(1,2) = 1.0_wp; A(1,3) = 4.0_wp; A(2,3) = 5.0_wp
    A_in = A
    call strtri('U', 'U', N, A_in, N, info_rf)
    A_rf = A_in
    A_in = A
    call mfi_strtri(A_in, uplo='U', diag='U', info=info_mfi)
    call assert(maxval(abs(A_in - A_rf)) < sqrt(epsilon(1.0_REAL32)), 'unit diagonal strtri' // ": mismatch")

    ! Leading dimension from the array
    block
        real(REAL32) :: A4(4,N), A4_rf(4,N)
        A4 = 0.0_wp
        A4(1:N,:) = A
        A4_rf = A4
        call strtri('U', 'N', N, A4_rf, 4, info_rf)
        call mfi_strtri(A4, info=info_mfi)
        call assert(info_mfi == info_rf, "leading dimension info differs for strtri")
    call assert(maxval(abs(A4 - A4_rf)) < sqrt(epsilon(1.0_REAL32)), 'leading dimension strtri' // ": mismatch")
    end block

    ! n=0 and n=1
    block
        real(REAL32) :: A0(0,0), A1(1,1)
        integer :: info0
        call mfi_strtri(A0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_strtri")
        A1 = 2.0_wp
        call mfi_strtri(A1, info=info0)
        call assert(info0 == 0 .and. abs(A1(1,1) - 0.5_wp) < sqrt(epsilon(1.0_wp)), &
            "n=1 inverse wrong for mfi_strtri")
    end block

    ! Singular matrix reports info > 0 (same as the reference)
    A_in = 0.0_wp
    call strtri('U', 'N', N, A_in, N, info_rf)
    A_in = 0.0_wp
    call mfi_strtri(A_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. info_rf > 0, &
        "singular matrix not reported by mfi_strtri")

    ! Invalid arguments are forwarded
    A_in = A
    call mfi_strtri(A_in, uplo='X', info=info_mfi)
    call assert(info_mfi == -1, "invalid uplo not reported by mfi_strtri")
    A_in = A
    call mfi_strtri(A_in, diag='X', info=info_mfi)
    call assert(info_mfi == -2, "invalid diag not reported by mfi_strtri")

    ! Undersized A must be rejected
    block
        real(REAL32) :: A_bad(N-1,N), A_save(N-1,N)
        A_bad = 1.0_wp
        A_save = A_bad
        call mfi_strtri(A_bad, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_bad == A_save), &
            "undersized a not rejected by mfi_strtri")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dtrtri_gpu
    use f77_lapack, only: dtrtri, f77_trtri
    use mfi_blas
    use mfi_lapack, only: mfi_trtri, mfi_dtrtri

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    real(REAL64) :: A(N,N), A_in(N,N), A_rf(N,N)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Upper triangular matrix
    A = 0.0_wp
    A(1,1) = 2.0_wp; A(2,2) = 3.0_wp; A(3,3) = 6.0_wp
    A(1,2) = 1.0_wp; A(1,3) = 4.0_wp; A(2,3) = 5.0_wp

    ! Test f77 interface
    A_in = A
    call dtrtri('U', 'N', N, A_in, N, info_rf)
    A_rf = A_in
    call assert(info_rf == 0, "f77 dtrtri failed")

    ! Test mfi interface (defaults: uplo='U', diag='N')
    A_in = A
    call mfi_dtrtri(A_in, info=info_mfi)
    call assert(maxval(abs(A_in - A_rf)) < sqrt(epsilon(1.0_REAL64)), 'mfi_dtrtri' // ": mismatch")

    ! Test mfi interface (full form, lower triangle)
    A_in = transpose(A)
    call dtrtri('L', 'N', N, A_in, N, info_rf)
    A_rf = A_in
    A_in = transpose(A)
    call mfi_trtri(A_in, uplo='L', diag='N', info=info_mfi)
    call assert(maxval(abs(A_in - A_rf)) < sqrt(epsilon(1.0_REAL64)), 'mfi_trtri' // ": mismatch")

    ! Unit diagonal: the diagonal is not referenced, so a non-unit one must
    ! give the same result as the f77 reference
    A = 0.0_wp
    A(1,1) = 7.0_wp; A(2,2) = -3.0_wp; A(3,3) = 2.0_wp
    A(1,2) = 1.0_wp; A(1,3) = 4.0_wp; A(2,3) = 5.0_wp
    A_in = A
    call dtrtri('U', 'U', N, A_in, N, info_rf)
    A_rf = A_in
    A_in = A
    call mfi_dtrtri(A_in, uplo='U', diag='U', info=info_mfi)
    call assert(maxval(abs(A_in - A_rf)) < sqrt(epsilon(1.0_REAL64)), 'unit diagonal dtrtri' // ": mismatch")

    ! Leading dimension from the array
    block
        real(REAL64) :: A4(4,N), A4_rf(4,N)
        A4 = 0.0_wp
        A4(1:N,:) = A
        A4_rf = A4
        call dtrtri('U', 'N', N, A4_rf, 4, info_rf)
        call mfi_dtrtri(A4, info=info_mfi)
        call assert(info_mfi == info_rf, "leading dimension info differs for dtrtri")
    call assert(maxval(abs(A4 - A4_rf)) < sqrt(epsilon(1.0_REAL64)), 'leading dimension dtrtri' // ": mismatch")
    end block

    ! n=0 and n=1
    block
        real(REAL64) :: A0(0,0), A1(1,1)
        integer :: info0
        call mfi_dtrtri(A0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_dtrtri")
        A1 = 2.0_wp
        call mfi_dtrtri(A1, info=info0)
        call assert(info0 == 0 .and. abs(A1(1,1) - 0.5_wp) < sqrt(epsilon(1.0_wp)), &
            "n=1 inverse wrong for mfi_dtrtri")
    end block

    ! Singular matrix reports info > 0 (same as the reference)
    A_in = 0.0_wp
    call dtrtri('U', 'N', N, A_in, N, info_rf)
    A_in = 0.0_wp
    call mfi_dtrtri(A_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. info_rf > 0, &
        "singular matrix not reported by mfi_dtrtri")

    ! Invalid arguments are forwarded
    A_in = A
    call mfi_dtrtri(A_in, uplo='X', info=info_mfi)
    call assert(info_mfi == -1, "invalid uplo not reported by mfi_dtrtri")
    A_in = A
    call mfi_dtrtri(A_in, diag='X', info=info_mfi)
    call assert(info_mfi == -2, "invalid diag not reported by mfi_dtrtri")

    ! Undersized A must be rejected
    block
        real(REAL64) :: A_bad(N-1,N), A_save(N-1,N)
        A_bad = 1.0_wp
        A_save = A_bad
        call mfi_dtrtri(A_bad, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_bad == A_save), &
            "undersized a not rejected by mfi_dtrtri")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_ctrtri_gpu
    use f77_lapack, only: ctrtri, f77_trtri
    use mfi_blas
    use mfi_lapack, only: mfi_trtri, mfi_ctrtri

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    complex(REAL32) :: A(N,N), A_in(N,N), A_rf(N,N)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Upper triangular matrix
    A = 0.0_wp
    A(1,1) = 2.0_wp; A(2,2) = 3.0_wp; A(3,3) = 6.0_wp
    A(1,2) = 1.0_wp; A(1,3) = 4.0_wp; A(2,3) = 5.0_wp

    ! Test f77 interface
    A_in = A
    call ctrtri('U', 'N', N, A_in, N, info_rf)
    A_rf = A_in
    call assert(info_rf == 0, "f77 ctrtri failed")

    ! Test mfi interface (defaults: uplo='U', diag='N')
    A_in = A
    call mfi_ctrtri(A_in, info=info_mfi)
    call assert(maxval(abs(A_in - A_rf)) < 2.0 * sqrt(epsilon(1.0_REAL32)), 'mfi_ctrtri' // ": mismatch")

    ! Test mfi interface (full form, lower triangle)
    A_in = transpose(A)
    call ctrtri('L', 'N', N, A_in, N, info_rf)
    A_rf = A_in
    A_in = transpose(A)
    call mfi_trtri(A_in, uplo='L', diag='N', info=info_mfi)
    call assert(maxval(abs(A_in - A_rf)) < 2.0 * sqrt(epsilon(1.0_REAL32)), 'mfi_trtri' // ": mismatch")

    ! Unit diagonal: the diagonal is not referenced, so a non-unit one must
    ! give the same result as the f77 reference
    A = 0.0_wp
    A(1,1) = 7.0_wp; A(2,2) = -3.0_wp; A(3,3) = 2.0_wp
    A(1,2) = 1.0_wp; A(1,3) = 4.0_wp; A(2,3) = 5.0_wp
    A_in = A
    call ctrtri('U', 'U', N, A_in, N, info_rf)
    A_rf = A_in
    A_in = A
    call mfi_ctrtri(A_in, uplo='U', diag='U', info=info_mfi)
    call assert(maxval(abs(A_in - A_rf)) < 2.0 * sqrt(epsilon(1.0_REAL32)), 'unit diagonal ctrtri' // ": mismatch")

    ! Leading dimension from the array
    block
        complex(REAL32) :: A4(4,N), A4_rf(4,N)
        A4 = 0.0_wp
        A4(1:N,:) = A
        A4_rf = A4
        call ctrtri('U', 'N', N, A4_rf, 4, info_rf)
        call mfi_ctrtri(A4, info=info_mfi)
        call assert(info_mfi == info_rf, "leading dimension info differs for ctrtri")
    call assert(maxval(abs(A4 - A4_rf)) < 2.0 * sqrt(epsilon(1.0_REAL32)), 'leading dimension ctrtri' // ": mismatch")
    end block

    ! n=0 and n=1
    block
        complex(REAL32) :: A0(0,0), A1(1,1)
        integer :: info0
        call mfi_ctrtri(A0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_ctrtri")
        A1 = 2.0_wp
        call mfi_ctrtri(A1, info=info0)
        call assert(info0 == 0 .and. abs(A1(1,1) - 0.5_wp) < sqrt(epsilon(1.0_wp)), &
            "n=1 inverse wrong for mfi_ctrtri")
    end block

    ! Singular matrix reports info > 0 (same as the reference)
    A_in = 0.0_wp
    call ctrtri('U', 'N', N, A_in, N, info_rf)
    A_in = 0.0_wp
    call mfi_ctrtri(A_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. info_rf > 0, &
        "singular matrix not reported by mfi_ctrtri")

    ! Invalid arguments are forwarded
    A_in = A
    call mfi_ctrtri(A_in, uplo='X', info=info_mfi)
    call assert(info_mfi == -1, "invalid uplo not reported by mfi_ctrtri")
    A_in = A
    call mfi_ctrtri(A_in, diag='X', info=info_mfi)
    call assert(info_mfi == -2, "invalid diag not reported by mfi_ctrtri")

    ! Undersized A must be rejected
    block
        complex(REAL32) :: A_bad(N-1,N), A_save(N-1,N)
        A_bad = 1.0_wp
        A_save = A_bad
        call mfi_ctrtri(A_bad, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_bad == A_save), &
            "undersized a not rejected by mfi_ctrtri")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_ztrtri_gpu
    use f77_lapack, only: ztrtri, f77_trtri
    use mfi_blas
    use mfi_lapack, only: mfi_trtri, mfi_ztrtri

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    complex(REAL64) :: A(N,N), A_in(N,N), A_rf(N,N)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Upper triangular matrix
    A = 0.0_wp
    A(1,1) = 2.0_wp; A(2,2) = 3.0_wp; A(3,3) = 6.0_wp
    A(1,2) = 1.0_wp; A(1,3) = 4.0_wp; A(2,3) = 5.0_wp

    ! Test f77 interface
    A_in = A
    call ztrtri('U', 'N', N, A_in, N, info_rf)
    A_rf = A_in
    call assert(info_rf == 0, "f77 ztrtri failed")

    ! Test mfi interface (defaults: uplo='U', diag='N')
    A_in = A
    call mfi_ztrtri(A_in, info=info_mfi)
    call assert(maxval(abs(A_in - A_rf)) < 2.0 * sqrt(epsilon(1.0_REAL64)), 'mfi_ztrtri' // ": mismatch")

    ! Test mfi interface (full form, lower triangle)
    A_in = transpose(A)
    call ztrtri('L', 'N', N, A_in, N, info_rf)
    A_rf = A_in
    A_in = transpose(A)
    call mfi_trtri(A_in, uplo='L', diag='N', info=info_mfi)
    call assert(maxval(abs(A_in - A_rf)) < 2.0 * sqrt(epsilon(1.0_REAL64)), 'mfi_trtri' // ": mismatch")

    ! Unit diagonal: the diagonal is not referenced, so a non-unit one must
    ! give the same result as the f77 reference
    A = 0.0_wp
    A(1,1) = 7.0_wp; A(2,2) = -3.0_wp; A(3,3) = 2.0_wp
    A(1,2) = 1.0_wp; A(1,3) = 4.0_wp; A(2,3) = 5.0_wp
    A_in = A
    call ztrtri('U', 'U', N, A_in, N, info_rf)
    A_rf = A_in
    A_in = A
    call mfi_ztrtri(A_in, uplo='U', diag='U', info=info_mfi)
    call assert(maxval(abs(A_in - A_rf)) < 2.0 * sqrt(epsilon(1.0_REAL64)), 'unit diagonal ztrtri' // ": mismatch")

    ! Leading dimension from the array
    block
        complex(REAL64) :: A4(4,N), A4_rf(4,N)
        A4 = 0.0_wp
        A4(1:N,:) = A
        A4_rf = A4
        call ztrtri('U', 'N', N, A4_rf, 4, info_rf)
        call mfi_ztrtri(A4, info=info_mfi)
        call assert(info_mfi == info_rf, "leading dimension info differs for ztrtri")
    call assert(maxval(abs(A4 - A4_rf)) < 2.0 * sqrt(epsilon(1.0_REAL64)), 'leading dimension ztrtri' // ": mismatch")
    end block

    ! n=0 and n=1
    block
        complex(REAL64) :: A0(0,0), A1(1,1)
        integer :: info0
        call mfi_ztrtri(A0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_ztrtri")
        A1 = 2.0_wp
        call mfi_ztrtri(A1, info=info0)
        call assert(info0 == 0 .and. abs(A1(1,1) - 0.5_wp) < sqrt(epsilon(1.0_wp)), &
            "n=1 inverse wrong for mfi_ztrtri")
    end block

    ! Singular matrix reports info > 0 (same as the reference)
    A_in = 0.0_wp
    call ztrtri('U', 'N', N, A_in, N, info_rf)
    A_in = 0.0_wp
    call mfi_ztrtri(A_in, info=info_mfi)
    call assert(info_mfi == info_rf .and. info_rf > 0, &
        "singular matrix not reported by mfi_ztrtri")

    ! Invalid arguments are forwarded
    A_in = A
    call mfi_ztrtri(A_in, uplo='X', info=info_mfi)
    call assert(info_mfi == -1, "invalid uplo not reported by mfi_ztrtri")
    A_in = A
    call mfi_ztrtri(A_in, diag='X', info=info_mfi)
    call assert(info_mfi == -2, "invalid diag not reported by mfi_ztrtri")

    ! Undersized A must be rejected
    block
        complex(REAL64) :: A_bad(N-1,N), A_save(N-1,N)
        A_bad = 1.0_wp
        A_save = A_bad
        call mfi_ztrtri(A_bad, info=info_mfi)
        call assert(info_mfi == -1001 .and. all(A_bad == A_save), &
            "undersized a not rejected by mfi_ztrtri")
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


