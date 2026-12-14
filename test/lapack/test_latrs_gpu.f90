  program test_latrs_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: slatrs, dlatrs, clatrs, zlatrs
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
 call test_slatrs_gpu 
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
        "testing [31ms[0m mfi_latrs ([32mGPU[0m) against [31mslatrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dlatrs_gpu 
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
        "testing [32md[0m mfi_latrs ([32mGPU[0m) against [32mdlatrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_clatrs_gpu 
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
        "testing [34mc[0m mfi_latrs ([32mGPU[0m) against [34mclatrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zlatrs_gpu 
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
        "testing [33mz[0m mfi_latrs ([32mGPU[0m) against [33mzlatrs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_slatrs_gpu
    use f77_lapack, only: slatrs
    use mfi_blas
    use mfi_lapack, only: mfi_latrs, mfi_slatrs

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    real(REAL32) :: A(N,N), X_rf(N), X_mfi(N)
    real(REAL32) :: scale_rf, scale_mfi
    real(REAL32) :: CN_rf(N), CN_mfi(N)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Upper triangular A with nonzero diagonal
    A = 0.0_wp
    A(1,1) = 2.0_wp; A(2,2) = 3.0_wp; A(3,3) = 6.0_wp
    A(1,2) = 1.0_wp; A(1,3) = 4.0_wp; A(2,3) = 5.0_wp

    ! Reference solve (A x = b), normin='N'
    X_rf = 1.0_wp
    CN_rf = 0.0_wp
    call slatrs('U', 'N', 'N', 'N', N, A, N, X_rf, scale_rf, CN_rf, info_rf)
    call assert(info_rf == 0, "f77 slatrs failed")

    ! MFI
    X_mfi = 1.0_wp
    CN_mfi = 0.0_wp
    call mfi_slatrs(A, X_mfi, cnorm=CN_mfi, scale=scale_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(X_mfi*scale_mfi - X_rf*scale_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_slatrs")

    ! Reuse the column norms (normin='Y')
    X_rf = 1.0_wp
    call slatrs('U', 'N', 'N', 'Y', N, A, N, X_rf, scale_rf, CN_rf, info_rf)
    call assert(info_rf == 0, "f77 slatrs failed (normin='Y')")
    X_mfi = 1.0_wp
    call mfi_slatrs(A, X_mfi, normin='Y', cnorm=CN_mfi, scale=scale_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(X_mfi*scale_mfi - X_rf*scale_rf) < sqrt(epsilon(1.0_wp))), &
                "normin='Y' results differ for mfi_slatrs")

    ! Lower triangle, transposed, via the generic entry (cnorm omitted)
    X_rf = 1.0_wp
    call slatrs('L', 'T', 'N', 'N', N, transpose(A), N, X_rf, scale_rf, CN_rf, info_rf)
    call assert(info_rf == 0, "f77 slatrs failed (uplo='L', trans='T')")
    X_mfi = 1.0_wp
    call mfi_latrs(transpose(A), X_mfi, uplo='L', trans='T', scale=scale_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(X_mfi*scale_mfi - X_rf*scale_rf) < sqrt(epsilon(1.0_wp))), &
                "uplo='L' results differ for mfi_latrs")

    ! A zero diagonal reports info > 0 like the reference
    block
        real(REAL32) :: A_s(N,N)
        integer :: info_s, info_s_rf
        A_s = A
        A_s(2,2) = 0.0_wp
        X_rf = 1.0_wp
        CN_rf = 0.0_wp
        call slatrs('U', 'N', 'N', 'N', N, A_s, N, X_rf, scale_rf, CN_rf, info_s_rf)
        X_mfi = 1.0_wp
        CN_mfi = 0.0_wp
        call mfi_slatrs(A_s, X_mfi, cnorm=CN_mfi, info=info_s)
        ! ?latrs may or may not flag an exact zero pivot (it rescales
        ! instead); require agreement with the reference.
        call assert(info_s == info_s_rf, &
            "singular triangular factor info differs for mfi_slatrs")
    end block

    ! Invalid selector is rejected
    X_mfi = 1.0_wp
    call mfi_slatrs(A, X_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_slatrs")

    ! Overflow-prone system: scaling must kick in (scale /= 1)
    block
        real(REAL32) :: A_t(N,N), X_t_rf(N), X_t_mfi(N)
        real(REAL32) :: sc_rf, sc_mfi, cn_t(N)
        A_t = 0.0_wp
        A_t(1,1) = tiny(1.0_wp)
        A_t(2,2) = 1.0_wp
        A_t(3,3) = 1.0_wp
        X_t_rf = huge(1.0_wp)/4.0_wp
        cn_t = 0.0_wp
        call slatrs('U', 'N', 'N', 'N', N, A_t, N, X_t_rf, sc_rf, cn_t, info_rf)
        call assert(info_rf == 0 .and. sc_rf /= 1.0_wp, "reference did not scale")
        X_t_mfi = huge(1.0_wp)/4.0_wp
        call mfi_slatrs(A_t, X_t_mfi, scale=sc_mfi, info=info_mfi)
        call assert(info_mfi == 0 .and. sc_mfi == sc_rf .and. &
                    all(abs(X_t_mfi*sc_mfi - X_t_rf*sc_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(X_t_rf)))), &
                    "scaled solve differs for mfi_slatrs")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dlatrs_gpu
    use f77_lapack, only: dlatrs
    use mfi_blas
    use mfi_lapack, only: mfi_latrs, mfi_dlatrs

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    real(REAL64) :: A(N,N), X_rf(N), X_mfi(N)
    real(REAL64) :: scale_rf, scale_mfi
    real(REAL64) :: CN_rf(N), CN_mfi(N)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Upper triangular A with nonzero diagonal
    A = 0.0_wp
    A(1,1) = 2.0_wp; A(2,2) = 3.0_wp; A(3,3) = 6.0_wp
    A(1,2) = 1.0_wp; A(1,3) = 4.0_wp; A(2,3) = 5.0_wp

    ! Reference solve (A x = b), normin='N'
    X_rf = 1.0_wp
    CN_rf = 0.0_wp
    call dlatrs('U', 'N', 'N', 'N', N, A, N, X_rf, scale_rf, CN_rf, info_rf)
    call assert(info_rf == 0, "f77 dlatrs failed")

    ! MFI
    X_mfi = 1.0_wp
    CN_mfi = 0.0_wp
    call mfi_dlatrs(A, X_mfi, cnorm=CN_mfi, scale=scale_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(X_mfi*scale_mfi - X_rf*scale_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dlatrs")

    ! Reuse the column norms (normin='Y')
    X_rf = 1.0_wp
    call dlatrs('U', 'N', 'N', 'Y', N, A, N, X_rf, scale_rf, CN_rf, info_rf)
    call assert(info_rf == 0, "f77 dlatrs failed (normin='Y')")
    X_mfi = 1.0_wp
    call mfi_dlatrs(A, X_mfi, normin='Y', cnorm=CN_mfi, scale=scale_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(X_mfi*scale_mfi - X_rf*scale_rf) < sqrt(epsilon(1.0_wp))), &
                "normin='Y' results differ for mfi_dlatrs")

    ! Lower triangle, transposed, via the generic entry (cnorm omitted)
    X_rf = 1.0_wp
    call dlatrs('L', 'T', 'N', 'N', N, transpose(A), N, X_rf, scale_rf, CN_rf, info_rf)
    call assert(info_rf == 0, "f77 dlatrs failed (uplo='L', trans='T')")
    X_mfi = 1.0_wp
    call mfi_latrs(transpose(A), X_mfi, uplo='L', trans='T', scale=scale_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(X_mfi*scale_mfi - X_rf*scale_rf) < sqrt(epsilon(1.0_wp))), &
                "uplo='L' results differ for mfi_latrs")

    ! A zero diagonal reports info > 0 like the reference
    block
        real(REAL64) :: A_s(N,N)
        integer :: info_s, info_s_rf
        A_s = A
        A_s(2,2) = 0.0_wp
        X_rf = 1.0_wp
        CN_rf = 0.0_wp
        call dlatrs('U', 'N', 'N', 'N', N, A_s, N, X_rf, scale_rf, CN_rf, info_s_rf)
        X_mfi = 1.0_wp
        CN_mfi = 0.0_wp
        call mfi_dlatrs(A_s, X_mfi, cnorm=CN_mfi, info=info_s)
        ! ?latrs may or may not flag an exact zero pivot (it rescales
        ! instead); require agreement with the reference.
        call assert(info_s == info_s_rf, &
            "singular triangular factor info differs for mfi_dlatrs")
    end block

    ! Invalid selector is rejected
    X_mfi = 1.0_wp
    call mfi_dlatrs(A, X_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_dlatrs")

    ! Overflow-prone system: scaling must kick in (scale /= 1)
    block
        real(REAL64) :: A_t(N,N), X_t_rf(N), X_t_mfi(N)
        real(REAL64) :: sc_rf, sc_mfi, cn_t(N)
        A_t = 0.0_wp
        A_t(1,1) = tiny(1.0_wp)
        A_t(2,2) = 1.0_wp
        A_t(3,3) = 1.0_wp
        X_t_rf = huge(1.0_wp)/4.0_wp
        cn_t = 0.0_wp
        call dlatrs('U', 'N', 'N', 'N', N, A_t, N, X_t_rf, sc_rf, cn_t, info_rf)
        call assert(info_rf == 0 .and. sc_rf /= 1.0_wp, "reference did not scale")
        X_t_mfi = huge(1.0_wp)/4.0_wp
        call mfi_dlatrs(A_t, X_t_mfi, scale=sc_mfi, info=info_mfi)
        call assert(info_mfi == 0 .and. sc_mfi == sc_rf .and. &
                    all(abs(X_t_mfi*sc_mfi - X_t_rf*sc_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(X_t_rf)))), &
                    "scaled solve differs for mfi_dlatrs")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_clatrs_gpu
    use f77_lapack, only: clatrs
    use mfi_blas
    use mfi_lapack, only: mfi_latrs, mfi_clatrs

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    complex(REAL32) :: A(N,N), X_rf(N), X_mfi(N)
    real(REAL32) :: scale_rf, scale_mfi
    real(REAL32) :: CN_rf(N), CN_mfi(N)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Upper triangular A with nonzero diagonal
    A = 0.0_wp
    A(1,1) = 2.0_wp; A(2,2) = 3.0_wp; A(3,3) = 6.0_wp
    A(1,2) = cmplx(1.0_wp, 0.5_wp, wp); A(1,3) = cmplx(4.0_wp, -1.0_wp, wp); A(2,3) = cmplx(5.0_wp, 2.0_wp, wp)

    ! Reference solve (A x = b), normin='N'
    X_rf = 1.0_wp
    CN_rf = 0.0_wp
    call clatrs('U', 'N', 'N', 'N', N, A, N, X_rf, scale_rf, CN_rf, info_rf)
    call assert(info_rf == 0, "f77 clatrs failed")

    ! MFI
    X_mfi = 1.0_wp
    CN_mfi = 0.0_wp
    call mfi_clatrs(A, X_mfi, cnorm=CN_mfi, scale=scale_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(X_mfi*scale_mfi - X_rf*scale_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_clatrs")

    ! Reuse the column norms (normin='Y')
    X_rf = 1.0_wp
    call clatrs('U', 'N', 'N', 'Y', N, A, N, X_rf, scale_rf, CN_rf, info_rf)
    call assert(info_rf == 0, "f77 clatrs failed (normin='Y')")
    X_mfi = 1.0_wp
    call mfi_clatrs(A, X_mfi, normin='Y', cnorm=CN_mfi, scale=scale_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(X_mfi*scale_mfi - X_rf*scale_rf) < sqrt(epsilon(1.0_wp))), &
                "normin='Y' results differ for mfi_clatrs")

    ! Lower triangle, transposed, via the generic entry (cnorm omitted)
    X_rf = 1.0_wp
    call clatrs('L', 'T', 'N', 'N', N, transpose(A), N, X_rf, scale_rf, CN_rf, info_rf)
    call assert(info_rf == 0, "f77 clatrs failed (uplo='L', trans='T')")
    X_mfi = 1.0_wp
    call mfi_latrs(transpose(A), X_mfi, uplo='L', trans='T', scale=scale_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(X_mfi*scale_mfi - X_rf*scale_rf) < sqrt(epsilon(1.0_wp))), &
                "uplo='L' results differ for mfi_latrs")

    ! A zero diagonal reports info > 0 like the reference
    block
        complex(REAL32) :: A_s(N,N)
        integer :: info_s, info_s_rf
        A_s = A
        A_s(2,2) = 0.0_wp
        X_rf = 1.0_wp
        CN_rf = 0.0_wp
        call clatrs('U', 'N', 'N', 'N', N, A_s, N, X_rf, scale_rf, CN_rf, info_s_rf)
        X_mfi = 1.0_wp
        CN_mfi = 0.0_wp
        call mfi_clatrs(A_s, X_mfi, cnorm=CN_mfi, info=info_s)
        ! ?latrs may or may not flag an exact zero pivot (it rescales
        ! instead); require agreement with the reference.
        call assert(info_s == info_s_rf, &
            "singular triangular factor info differs for mfi_clatrs")
    end block

    ! Invalid selector is rejected
    X_mfi = 1.0_wp
    call mfi_clatrs(A, X_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_clatrs")

    ! Overflow-prone system: scaling must kick in (scale /= 1)
    block
        complex(REAL32) :: A_t(N,N), X_t_rf(N), X_t_mfi(N)
        real(REAL32) :: sc_rf, sc_mfi, cn_t(N)
        A_t = 0.0_wp
        A_t(1,1) = tiny(1.0_wp)
        A_t(2,2) = 1.0_wp
        A_t(3,3) = 1.0_wp
        X_t_rf = huge(1.0_wp)/4.0_wp
        cn_t = 0.0_wp
        call clatrs('U', 'N', 'N', 'N', N, A_t, N, X_t_rf, sc_rf, cn_t, info_rf)
        call assert(info_rf == 0 .and. sc_rf /= 1.0_wp, "reference did not scale")
        X_t_mfi = huge(1.0_wp)/4.0_wp
        call mfi_clatrs(A_t, X_t_mfi, scale=sc_mfi, info=info_mfi)
        call assert(info_mfi == 0 .and. sc_mfi == sc_rf .and. &
                    all(abs(X_t_mfi*sc_mfi - X_t_rf*sc_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(X_t_rf)))), &
                    "scaled solve differs for mfi_clatrs")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zlatrs_gpu
    use f77_lapack, only: zlatrs
    use mfi_blas
    use mfi_lapack, only: mfi_latrs, mfi_zlatrs

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    complex(REAL64) :: A(N,N), X_rf(N), X_mfi(N)
    real(REAL64) :: scale_rf, scale_mfi
    real(REAL64) :: CN_rf(N), CN_mfi(N)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Upper triangular A with nonzero diagonal
    A = 0.0_wp
    A(1,1) = 2.0_wp; A(2,2) = 3.0_wp; A(3,3) = 6.0_wp
    A(1,2) = cmplx(1.0_wp, 0.5_wp, wp); A(1,3) = cmplx(4.0_wp, -1.0_wp, wp); A(2,3) = cmplx(5.0_wp, 2.0_wp, wp)

    ! Reference solve (A x = b), normin='N'
    X_rf = 1.0_wp
    CN_rf = 0.0_wp
    call zlatrs('U', 'N', 'N', 'N', N, A, N, X_rf, scale_rf, CN_rf, info_rf)
    call assert(info_rf == 0, "f77 zlatrs failed")

    ! MFI
    X_mfi = 1.0_wp
    CN_mfi = 0.0_wp
    call mfi_zlatrs(A, X_mfi, cnorm=CN_mfi, scale=scale_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(X_mfi*scale_mfi - X_rf*scale_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_zlatrs")

    ! Reuse the column norms (normin='Y')
    X_rf = 1.0_wp
    call zlatrs('U', 'N', 'N', 'Y', N, A, N, X_rf, scale_rf, CN_rf, info_rf)
    call assert(info_rf == 0, "f77 zlatrs failed (normin='Y')")
    X_mfi = 1.0_wp
    call mfi_zlatrs(A, X_mfi, normin='Y', cnorm=CN_mfi, scale=scale_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(X_mfi*scale_mfi - X_rf*scale_rf) < sqrt(epsilon(1.0_wp))), &
                "normin='Y' results differ for mfi_zlatrs")

    ! Lower triangle, transposed, via the generic entry (cnorm omitted)
    X_rf = 1.0_wp
    call zlatrs('L', 'T', 'N', 'N', N, transpose(A), N, X_rf, scale_rf, CN_rf, info_rf)
    call assert(info_rf == 0, "f77 zlatrs failed (uplo='L', trans='T')")
    X_mfi = 1.0_wp
    call mfi_latrs(transpose(A), X_mfi, uplo='L', trans='T', scale=scale_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(X_mfi*scale_mfi - X_rf*scale_rf) < sqrt(epsilon(1.0_wp))), &
                "uplo='L' results differ for mfi_latrs")

    ! A zero diagonal reports info > 0 like the reference
    block
        complex(REAL64) :: A_s(N,N)
        integer :: info_s, info_s_rf
        A_s = A
        A_s(2,2) = 0.0_wp
        X_rf = 1.0_wp
        CN_rf = 0.0_wp
        call zlatrs('U', 'N', 'N', 'N', N, A_s, N, X_rf, scale_rf, CN_rf, info_s_rf)
        X_mfi = 1.0_wp
        CN_mfi = 0.0_wp
        call mfi_zlatrs(A_s, X_mfi, cnorm=CN_mfi, info=info_s)
        ! ?latrs may or may not flag an exact zero pivot (it rescales
        ! instead); require agreement with the reference.
        call assert(info_s == info_s_rf, &
            "singular triangular factor info differs for mfi_zlatrs")
    end block

    ! Invalid selector is rejected
    X_mfi = 1.0_wp
    call mfi_zlatrs(A, X_mfi, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_zlatrs")

    ! Overflow-prone system: scaling must kick in (scale /= 1)
    block
        complex(REAL64) :: A_t(N,N), X_t_rf(N), X_t_mfi(N)
        real(REAL64) :: sc_rf, sc_mfi, cn_t(N)
        A_t = 0.0_wp
        A_t(1,1) = tiny(1.0_wp)
        A_t(2,2) = 1.0_wp
        A_t(3,3) = 1.0_wp
        X_t_rf = huge(1.0_wp)/4.0_wp
        cn_t = 0.0_wp
        call zlatrs('U', 'N', 'N', 'N', N, A_t, N, X_t_rf, sc_rf, cn_t, info_rf)
        call assert(info_rf == 0 .and. sc_rf /= 1.0_wp, "reference did not scale")
        X_t_mfi = huge(1.0_wp)/4.0_wp
        call mfi_zlatrs(A_t, X_t_mfi, scale=sc_mfi, info=info_mfi)
        call assert(info_mfi == 0 .and. sc_mfi == sc_rf .and. &
                    all(abs(X_t_mfi*sc_mfi - X_t_rf*sc_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(X_t_rf)))), &
                    "scaled solve differs for mfi_zlatrs")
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


