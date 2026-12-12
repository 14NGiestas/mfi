  program test_hetrs_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: chetrs, zhetrs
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
 call test_chetrs_gpu 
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
        "testing [34mc[0m mfi_hetrs ([32mGPU[0m) against [34mchetrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zhetrs_gpu 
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
        "testing [33mz[0m mfi_hetrs ([32mGPU[0m) against [33mzhetrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_chetrs_gpu
    use f77_lapack, only: chetrs, chetrf
    use mfi_blas
    use mfi_lapack, only: mfi_hetrs, mfi_chetrs

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3, NRHS = 2
    complex(REAL32) :: A(N,N), A_f(N,N)
    complex(REAL32) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    complex(REAL32), allocatable :: work(:)
    integer :: IPIV(N), info, info_rf, info_mfi, lwork, i

    call mfi_force_gpu()

    ! Indefinite symmetric/Hermitian matrix
    A = 0.0_wp
    A(1,2) = cmplx(1.0_wp, 1.0_wp, wp); A(2,1) = cmplx(1.0_wp, -1.0_wp, wp)
    A(3,3) = 1.0_wp
    B = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                 cmplx(3.0_wp, 0.5_wp, wp), cmplx(-1.0_wp, 0.0_wp, wp), &
                 cmplx(0.5_wp, 1.0_wp, wp), cmplx(2.0_wp, -0.5_wp, wp)], [N,NRHS])

    ! Factorize with the reference
    A_f = A
    allocate(work(1))
    lwork = -1
    call chetrf('U', N, A_f, N, IPIV, work, lwork, info)
    call assert(info == 0, "workspace query failed for chetrf")
    lwork = max(1, int(real(work(1), wp)))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_f = A
    call chetrf('U', N, A_f, N, IPIV, work, lwork, info)
    call assert(info == 0, "f77 chetrf failed")
    call assert(any(IPIV /= [(i, i=1,N)]), "reference did not pivot")
    deallocate(work)

    ! Test f77 interface
    B_rf = B
    call chetrs('U', N, NRHS, A_f, N, IPIV, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 chetrs failed")

    ! Test mfi interface
    B_mfi = B
    call mfi_chetrs(A_f, IPIV, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_chetrs")

    ! Generic entry point
    B_mfi = B
    call mfi_hetrs(A_f, IPIV, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_hetrs")

    ! Lower triangle
    block
        complex(REAL32) :: A_L(N,N)
        complex(REAL32) :: B_L(N,NRHS), B_L_rf(N,NRHS)
        integer :: IPIV_L(N), info_L, lw
        A_L = A
        allocate(work(1))
        lw = -1
        call chetrf('L', N, A_L, N, IPIV_L, work, lw, info)
        call assert(info == 0, "workspace query failed for chetrf (uplo='L')")
        lw = max(1, int(real(work(1), wp)))
        deallocate(work)
        allocate(work(max(1, lw)))
        call chetrf('L', N, A_L, N, IPIV_L, work, lw, info_L)
        call assert(info_L == 0, "f77 chetrf failed (uplo='L')")
        B_L_rf = B
        call chetrs('L', N, NRHS, A_L, N, IPIV_L, B_L_rf, N, info_L)
        call assert(info_L == 0, "f77 chetrs failed (uplo='L')")
        B_L = B
        call mfi_chetrs(A_L, IPIV_L, B_L, uplo='L', info=info_mfi)
        call assert(info_mfi == info_L .and. all(abs(B_L - B_L_rf) < sqrt(epsilon(1.0_wp))), &
            "uplo='L' results differ for mfi_chetrs")
        deallocate(work)
    end block

    ! Leading dimension and ldb > n
    block
        complex(REAL32) :: A_big(5,N), B_big(5,NRHS), B_big_rf(5,NRHS)
        integer :: IPIV_B(N), info_B
        A_big = 0.0_wp
        A_big(1:N,:) = A
        B_big = 0.0_wp
        B_big(1:N,:) = B
        B_big_rf = B_big
        allocate(work(1))
        lwork = -1
        call chetrf('U', N, A_big, 5, IPIV_B, work, lwork, info)
        lwork = max(1, int(real(work(1), wp)))
        deallocate(work)
        allocate(work(max(1, lwork)))
        call chetrf('U', N, A_big, 5, IPIV_B, work, lwork, info_B)
        call assert(info_B == 0, "f77 chetrf failed (lda>n)")
        call chetrs('U', N, NRHS, A_big, 5, IPIV_B, B_big_rf, 5, info_B)
        call mfi_chetrs(A_big, IPIV_B, B_big, info=info_mfi)
        call assert(info_mfi == info_B .and. all(abs(B_big - B_big_rf) < sqrt(epsilon(1.0_wp))), &
            "lda>n or ldb>n results differ for mfi_chetrs")
        deallocate(work)
    end block

    ! Singular factors: info > 0 is forwarded
    block
        complex(REAL32) :: A_s(N,N), B_s(N,NRHS), B_s_rf(N,NRHS)
        integer :: IPIV_S(N), info_s, info_s_rf
        A_s = 0.0_wp
        allocate(work(1))
        lwork = -1
        call chetrf('U', N, A_s, N, IPIV_S, work, lwork, info)
        lwork = max(1, int(real(work(1), wp)))
        deallocate(work)
        allocate(work(max(1, lwork)))
        call chetrf('U', N, A_s, N, IPIV_S, work, lwork, info_s_rf)
        call assert(info_s_rf > 0, "reference factorization of a zero matrix should fail")
        B_s_rf = B
        call chetrs('U', N, NRHS, A_s, N, IPIV_S, B_s_rf, N, info_s_rf)
        B_s = B
        call mfi_chetrs(A_s, IPIV_S, B_s, info=info_s)
        ! ?sytrs/?hetrs do not necessarily flag an exactly singular factor,
        ! so require agreement with the reference rather than info > 0.
        call assert(info_s == info_s_rf, &
            "singular-factor info differs for mfi_chetrs")
        deallocate(work)
    end block

    ! Short ipiv / b and invalid uplo must be rejected
    block
        integer :: IPIV_bad(1), info0
        complex(REAL32) :: B_bad(1,NRHS)
        IPIV_bad = 0
        B_bad = 0.0_wp
        call mfi_chetrs(A_f, IPIV_bad, B_mfi, info=info0)
        call assert(info0 == -1001, "short ipiv not rejected by mfi_chetrs")
        call mfi_chetrs(A_f, IPIV, B_bad, info=info0)
        call assert(info0 == -1001, "short b not rejected by mfi_chetrs")
        call mfi_chetrs(A_f, IPIV, B_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_chetrs")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zhetrs_gpu
    use f77_lapack, only: zhetrs, zhetrf
    use mfi_blas
    use mfi_lapack, only: mfi_hetrs, mfi_zhetrs

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3, NRHS = 2
    complex(REAL64) :: A(N,N), A_f(N,N)
    complex(REAL64) :: B(N,NRHS), B_rf(N,NRHS), B_mfi(N,NRHS)
    complex(REAL64), allocatable :: work(:)
    integer :: IPIV(N), info, info_rf, info_mfi, lwork, i

    call mfi_force_gpu()

    ! Indefinite symmetric/Hermitian matrix
    A = 0.0_wp
    A(1,2) = cmplx(1.0_wp, 1.0_wp, wp); A(2,1) = cmplx(1.0_wp, -1.0_wp, wp)
    A(3,3) = 1.0_wp
    B = reshape([cmplx(1.0_wp, 1.0_wp, wp), cmplx(2.0_wp, -1.0_wp, wp), &
                 cmplx(3.0_wp, 0.5_wp, wp), cmplx(-1.0_wp, 0.0_wp, wp), &
                 cmplx(0.5_wp, 1.0_wp, wp), cmplx(2.0_wp, -0.5_wp, wp)], [N,NRHS])

    ! Factorize with the reference
    A_f = A
    allocate(work(1))
    lwork = -1
    call zhetrf('U', N, A_f, N, IPIV, work, lwork, info)
    call assert(info == 0, "workspace query failed for zhetrf")
    lwork = max(1, int(real(work(1), wp)))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_f = A
    call zhetrf('U', N, A_f, N, IPIV, work, lwork, info)
    call assert(info == 0, "f77 zhetrf failed")
    call assert(any(IPIV /= [(i, i=1,N)]), "reference did not pivot")
    deallocate(work)

    ! Test f77 interface
    B_rf = B
    call zhetrs('U', N, NRHS, A_f, N, IPIV, B_rf, N, info_rf)
    call assert(info_rf == 0, "f77 zhetrs failed")

    ! Test mfi interface
    B_mfi = B
    call mfi_zhetrs(A_f, IPIV, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_zhetrs")

    ! Generic entry point
    B_mfi = B
    call mfi_hetrs(A_f, IPIV, B_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_hetrs")

    ! Lower triangle
    block
        complex(REAL64) :: A_L(N,N)
        complex(REAL64) :: B_L(N,NRHS), B_L_rf(N,NRHS)
        integer :: IPIV_L(N), info_L, lw
        A_L = A
        allocate(work(1))
        lw = -1
        call zhetrf('L', N, A_L, N, IPIV_L, work, lw, info)
        call assert(info == 0, "workspace query failed for zhetrf (uplo='L')")
        lw = max(1, int(real(work(1), wp)))
        deallocate(work)
        allocate(work(max(1, lw)))
        call zhetrf('L', N, A_L, N, IPIV_L, work, lw, info_L)
        call assert(info_L == 0, "f77 zhetrf failed (uplo='L')")
        B_L_rf = B
        call zhetrs('L', N, NRHS, A_L, N, IPIV_L, B_L_rf, N, info_L)
        call assert(info_L == 0, "f77 zhetrs failed (uplo='L')")
        B_L = B
        call mfi_zhetrs(A_L, IPIV_L, B_L, uplo='L', info=info_mfi)
        call assert(info_mfi == info_L .and. all(abs(B_L - B_L_rf) < sqrt(epsilon(1.0_wp))), &
            "uplo='L' results differ for mfi_zhetrs")
        deallocate(work)
    end block

    ! Leading dimension and ldb > n
    block
        complex(REAL64) :: A_big(5,N), B_big(5,NRHS), B_big_rf(5,NRHS)
        integer :: IPIV_B(N), info_B
        A_big = 0.0_wp
        A_big(1:N,:) = A
        B_big = 0.0_wp
        B_big(1:N,:) = B
        B_big_rf = B_big
        allocate(work(1))
        lwork = -1
        call zhetrf('U', N, A_big, 5, IPIV_B, work, lwork, info)
        lwork = max(1, int(real(work(1), wp)))
        deallocate(work)
        allocate(work(max(1, lwork)))
        call zhetrf('U', N, A_big, 5, IPIV_B, work, lwork, info_B)
        call assert(info_B == 0, "f77 zhetrf failed (lda>n)")
        call zhetrs('U', N, NRHS, A_big, 5, IPIV_B, B_big_rf, 5, info_B)
        call mfi_zhetrs(A_big, IPIV_B, B_big, info=info_mfi)
        call assert(info_mfi == info_B .and. all(abs(B_big - B_big_rf) < sqrt(epsilon(1.0_wp))), &
            "lda>n or ldb>n results differ for mfi_zhetrs")
        deallocate(work)
    end block

    ! Singular factors: info > 0 is forwarded
    block
        complex(REAL64) :: A_s(N,N), B_s(N,NRHS), B_s_rf(N,NRHS)
        integer :: IPIV_S(N), info_s, info_s_rf
        A_s = 0.0_wp
        allocate(work(1))
        lwork = -1
        call zhetrf('U', N, A_s, N, IPIV_S, work, lwork, info)
        lwork = max(1, int(real(work(1), wp)))
        deallocate(work)
        allocate(work(max(1, lwork)))
        call zhetrf('U', N, A_s, N, IPIV_S, work, lwork, info_s_rf)
        call assert(info_s_rf > 0, "reference factorization of a zero matrix should fail")
        B_s_rf = B
        call zhetrs('U', N, NRHS, A_s, N, IPIV_S, B_s_rf, N, info_s_rf)
        B_s = B
        call mfi_zhetrs(A_s, IPIV_S, B_s, info=info_s)
        ! ?sytrs/?hetrs do not necessarily flag an exactly singular factor,
        ! so require agreement with the reference rather than info > 0.
        call assert(info_s == info_s_rf, &
            "singular-factor info differs for mfi_zhetrs")
        deallocate(work)
    end block

    ! Short ipiv / b and invalid uplo must be rejected
    block
        integer :: IPIV_bad(1), info0
        complex(REAL64) :: B_bad(1,NRHS)
        IPIV_bad = 0
        B_bad = 0.0_wp
        call mfi_zhetrs(A_f, IPIV_bad, B_mfi, info=info0)
        call assert(info0 == -1001, "short ipiv not rejected by mfi_zhetrs")
        call mfi_zhetrs(A_f, IPIV, B_bad, info=info0)
        call assert(info0 == -1001, "short b not rejected by mfi_zhetrs")
        call mfi_zhetrs(A_f, IPIV, B_mfi, uplo='X', info=info0)
        call assert(info0 == -1001, "invalid uplo not rejected by mfi_zhetrs")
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


