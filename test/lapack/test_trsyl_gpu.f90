  program test_trsyl_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: strsyl, dtrsyl, ctrsyl, ztrsyl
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
 call test_strsyl_gpu 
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
        "testing [31ms[0m mfi_trsyl ([32mGPU[0m) against [31mstrsyl[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dtrsyl_gpu 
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
        "testing [32md[0m mfi_trsyl ([32mGPU[0m) against [32mdtrsyl[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ctrsyl_gpu 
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
        "testing [34mc[0m mfi_trsyl ([32mGPU[0m) against [34mctrsyl[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ztrsyl_gpu 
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
        "testing [33mz[0m mfi_trsyl ([32mGPU[0m) against [33mztrsyl[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_strsyl_gpu
    use f77_lapack, only: strsyl
    use mfi_blas
    use mfi_lapack, only: mfi_trsyl, mfi_strsyl

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 3, N = 2
    real(REAL32) :: A(M,M), B(N,N), C_rf(M,N), C_mfi(M,N), C_in(M,N)
    real(REAL32) :: A_save(M,M), B_save(N,N)
    real(REAL32) :: scale_rf, scale_mfi
    integer :: info_rf, info_mfi, i, j

    call mfi_force_gpu()

    ! Upper triangular A and B with nonzero diagonals
    A = 0.0_wp
    B = 0.0_wp
    do i = 1, M
        A(i,i) = real(i+2, wp)
        do j = i+1, M
            A(i,j) = 1.0_wp
        end do
    end do
    do i = 1, N
        B(i,i) = real(i, wp) + 0.5_wp
        do j = i+1, N
            B(i,j) = -0.5_wp
        end do
    end do
    C_in = 1.0_wp
    A_save = A
    B_save = B

    ! Reference: A X + X B = C
    C_rf = C_in
    call strsyl('N', 'N', 1, M, N, A, M, B, N, C_rf, M, scale_rf, info_rf)
    call assert(info_rf == 0, "f77 strsyl failed")
    call assert(abs(scale_rf - 1.0_wp) < sqrt(epsilon(1.0_wp)), "unexpected scale from f77 strsyl")

    ! MFI (the solution is already scaled by the same LAPACK path)
    C_mfi = C_in
    call mfi_strsyl(A, B, C_mfi, scale=scale_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(scale_mfi - scale_rf) < sqrt(epsilon(1.0_wp)) .and. &
                all(abs(C_mfi - C_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(C_rf)))), &
                "different results for mfi_strsyl")
    call assert(all(A == A_save) .and. all(B == B_save), "mfi_strsyl modified a or b")

    ! Transposed (conjugate for complex) A and B, isgn = -1
    C_rf = C_in
    call strsyl('T', 'T', -1, M, N, A, M, B, N, C_rf, M, scale_rf, info_rf)
    call assert(info_rf == 0, "f77 strsyl failed (transposed, isgn=-1)")
    C_mfi = C_in
    call mfi_trsyl(A, B, C_mfi, trana='T', tranb='T', isgn=-1, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(C_mfi - C_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(C_rf)))), &
                "transposed results differ for mfi_trsyl")

    ! Invalid selector and isgn are rejected, leaving c untouched
    C_mfi = C_in
    call mfi_strsyl(A, B, C_mfi, trana='X', info=info_mfi)
    call assert(info_mfi == -1001 .and. all(C_mfi == C_in), &
        "invalid trana not rejected by mfi_strsyl")
    call mfi_strsyl(A, B, C_mfi, isgn=0, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(C_mfi == C_in), &
        "invalid isgn not rejected by mfi_strsyl")

    call mfi_force_cpu()
end subroutine
subroutine test_dtrsyl_gpu
    use f77_lapack, only: dtrsyl
    use mfi_blas
    use mfi_lapack, only: mfi_trsyl, mfi_dtrsyl

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 3, N = 2
    real(REAL64) :: A(M,M), B(N,N), C_rf(M,N), C_mfi(M,N), C_in(M,N)
    real(REAL64) :: A_save(M,M), B_save(N,N)
    real(REAL64) :: scale_rf, scale_mfi
    integer :: info_rf, info_mfi, i, j

    call mfi_force_gpu()

    ! Upper triangular A and B with nonzero diagonals
    A = 0.0_wp
    B = 0.0_wp
    do i = 1, M
        A(i,i) = real(i+2, wp)
        do j = i+1, M
            A(i,j) = 1.0_wp
        end do
    end do
    do i = 1, N
        B(i,i) = real(i, wp) + 0.5_wp
        do j = i+1, N
            B(i,j) = -0.5_wp
        end do
    end do
    C_in = 1.0_wp
    A_save = A
    B_save = B

    ! Reference: A X + X B = C
    C_rf = C_in
    call dtrsyl('N', 'N', 1, M, N, A, M, B, N, C_rf, M, scale_rf, info_rf)
    call assert(info_rf == 0, "f77 dtrsyl failed")
    call assert(abs(scale_rf - 1.0_wp) < sqrt(epsilon(1.0_wp)), "unexpected scale from f77 dtrsyl")

    ! MFI (the solution is already scaled by the same LAPACK path)
    C_mfi = C_in
    call mfi_dtrsyl(A, B, C_mfi, scale=scale_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(scale_mfi - scale_rf) < sqrt(epsilon(1.0_wp)) .and. &
                all(abs(C_mfi - C_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(C_rf)))), &
                "different results for mfi_dtrsyl")
    call assert(all(A == A_save) .and. all(B == B_save), "mfi_dtrsyl modified a or b")

    ! Transposed (conjugate for complex) A and B, isgn = -1
    C_rf = C_in
    call dtrsyl('T', 'T', -1, M, N, A, M, B, N, C_rf, M, scale_rf, info_rf)
    call assert(info_rf == 0, "f77 dtrsyl failed (transposed, isgn=-1)")
    C_mfi = C_in
    call mfi_trsyl(A, B, C_mfi, trana='T', tranb='T', isgn=-1, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(C_mfi - C_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(C_rf)))), &
                "transposed results differ for mfi_trsyl")

    ! Invalid selector and isgn are rejected, leaving c untouched
    C_mfi = C_in
    call mfi_dtrsyl(A, B, C_mfi, trana='X', info=info_mfi)
    call assert(info_mfi == -1001 .and. all(C_mfi == C_in), &
        "invalid trana not rejected by mfi_dtrsyl")
    call mfi_dtrsyl(A, B, C_mfi, isgn=0, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(C_mfi == C_in), &
        "invalid isgn not rejected by mfi_dtrsyl")

    call mfi_force_cpu()
end subroutine
subroutine test_ctrsyl_gpu
    use f77_lapack, only: ctrsyl
    use mfi_blas
    use mfi_lapack, only: mfi_trsyl, mfi_ctrsyl

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 3, N = 2
    complex(REAL32) :: A(M,M), B(N,N), C_rf(M,N), C_mfi(M,N), C_in(M,N)
    complex(REAL32) :: A_save(M,M), B_save(N,N)
    real(REAL32) :: scale_rf, scale_mfi
    integer :: info_rf, info_mfi, i, j

    call mfi_force_gpu()

    ! Upper triangular A and B with nonzero diagonals
    A = 0.0_wp
    B = 0.0_wp
    do i = 1, M
        A(i,i) = real(i+2, wp)
        do j = i+1, M
            A(i,j) = 1.0_wp
        end do
    end do
    do i = 1, N
        B(i,i) = real(i, wp) + 0.5_wp
        do j = i+1, N
            B(i,j) = -0.5_wp
        end do
    end do
    A(1,2) = cmplx(1.0_wp, -0.5_wp, wp)
    B(1,2) = cmplx(-0.5_wp, 1.0_wp, wp)
    C_in = cmplx(1.0_wp, 1.0_wp, wp)
    C_in(1,2) = cmplx(-1.0_wp, 0.5_wp, wp)
    A_save = A
    B_save = B

    ! Reference: A X + X B = C
    C_rf = C_in
    call ctrsyl('N', 'N', 1, M, N, A, M, B, N, C_rf, M, scale_rf, info_rf)
    call assert(info_rf == 0, "f77 ctrsyl failed")
    call assert(abs(scale_rf - 1.0_wp) < sqrt(epsilon(1.0_wp)), "unexpected scale from f77 ctrsyl")

    ! MFI (the solution is already scaled by the same LAPACK path)
    C_mfi = C_in
    call mfi_ctrsyl(A, B, C_mfi, scale=scale_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(scale_mfi - scale_rf) < sqrt(epsilon(1.0_wp)) .and. &
                all(abs(C_mfi - C_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(C_rf)))), &
                "different results for mfi_ctrsyl")
    call assert(all(A == A_save) .and. all(B == B_save), "mfi_ctrsyl modified a or b")

    ! Transposed (conjugate for complex) A and B, isgn = -1
    C_rf = C_in
    call ctrsyl('C', 'C', -1, M, N, A, M, B, N, C_rf, M, scale_rf, info_rf)
    call assert(info_rf == 0, "f77 ctrsyl failed (transposed, isgn=-1)")
    C_mfi = C_in
    call mfi_trsyl(A, B, C_mfi, trana='C', tranb='C', isgn=-1, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(C_mfi - C_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(C_rf)))), &
                "transposed results differ for mfi_trsyl")

    ! Invalid selector and isgn are rejected, leaving c untouched
    C_mfi = C_in
    call mfi_ctrsyl(A, B, C_mfi, trana='X', info=info_mfi)
    call assert(info_mfi == -1001 .and. all(C_mfi == C_in), &
        "invalid trana not rejected by mfi_ctrsyl")
    call mfi_ctrsyl(A, B, C_mfi, isgn=0, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(C_mfi == C_in), &
        "invalid isgn not rejected by mfi_ctrsyl")

    call mfi_force_cpu()
end subroutine
subroutine test_ztrsyl_gpu
    use f77_lapack, only: ztrsyl
    use mfi_blas
    use mfi_lapack, only: mfi_trsyl, mfi_ztrsyl

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 3, N = 2
    complex(REAL64) :: A(M,M), B(N,N), C_rf(M,N), C_mfi(M,N), C_in(M,N)
    complex(REAL64) :: A_save(M,M), B_save(N,N)
    real(REAL64) :: scale_rf, scale_mfi
    integer :: info_rf, info_mfi, i, j

    call mfi_force_gpu()

    ! Upper triangular A and B with nonzero diagonals
    A = 0.0_wp
    B = 0.0_wp
    do i = 1, M
        A(i,i) = real(i+2, wp)
        do j = i+1, M
            A(i,j) = 1.0_wp
        end do
    end do
    do i = 1, N
        B(i,i) = real(i, wp) + 0.5_wp
        do j = i+1, N
            B(i,j) = -0.5_wp
        end do
    end do
    A(1,2) = cmplx(1.0_wp, -0.5_wp, wp)
    B(1,2) = cmplx(-0.5_wp, 1.0_wp, wp)
    C_in = cmplx(1.0_wp, 1.0_wp, wp)
    C_in(1,2) = cmplx(-1.0_wp, 0.5_wp, wp)
    A_save = A
    B_save = B

    ! Reference: A X + X B = C
    C_rf = C_in
    call ztrsyl('N', 'N', 1, M, N, A, M, B, N, C_rf, M, scale_rf, info_rf)
    call assert(info_rf == 0, "f77 ztrsyl failed")
    call assert(abs(scale_rf - 1.0_wp) < sqrt(epsilon(1.0_wp)), "unexpected scale from f77 ztrsyl")

    ! MFI (the solution is already scaled by the same LAPACK path)
    C_mfi = C_in
    call mfi_ztrsyl(A, B, C_mfi, scale=scale_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. abs(scale_mfi - scale_rf) < sqrt(epsilon(1.0_wp)) .and. &
                all(abs(C_mfi - C_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(C_rf)))), &
                "different results for mfi_ztrsyl")
    call assert(all(A == A_save) .and. all(B == B_save), "mfi_ztrsyl modified a or b")

    ! Transposed (conjugate for complex) A and B, isgn = -1
    C_rf = C_in
    call ztrsyl('C', 'C', -1, M, N, A, M, B, N, C_rf, M, scale_rf, info_rf)
    call assert(info_rf == 0, "f77 ztrsyl failed (transposed, isgn=-1)")
    C_mfi = C_in
    call mfi_trsyl(A, B, C_mfi, trana='C', tranb='C', isgn=-1, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(C_mfi - C_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(C_rf)))), &
                "transposed results differ for mfi_trsyl")

    ! Invalid selector and isgn are rejected, leaving c untouched
    C_mfi = C_in
    call mfi_ztrsyl(A, B, C_mfi, trana='X', info=info_mfi)
    call assert(info_mfi == -1001 .and. all(C_mfi == C_in), &
        "invalid trana not rejected by mfi_ztrsyl")
    call mfi_ztrsyl(A, B, C_mfi, isgn=0, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(C_mfi == C_in), &
        "invalid isgn not rejected by mfi_ztrsyl")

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


