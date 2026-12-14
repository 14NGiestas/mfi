  program test_latbs_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: slatbs, dlatbs, clatbs, zlatbs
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
 call test_slatbs_gpu 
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
        "testing [31ms[0m mfi_latbs ([32mGPU[0m) against [31mslatbs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dlatbs_gpu 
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
        "testing [32md[0m mfi_latbs ([32mGPU[0m) against [32mdlatbs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_clatbs_gpu 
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
        "testing [34mc[0m mfi_latbs ([32mGPU[0m) against [34mclatbs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zlatbs_gpu 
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
        "testing [33mz[0m mfi_latbs ([32mGPU[0m) against [33mzlatbs[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_slatbs_gpu
    use f77_lapack, only: slatbs
    use mfi_blas
    use mfi_lapack, only: mfi_latbs, mfi_slatbs

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3, KD = 1, LDAB = KD+1
    real(REAL32) :: AB(LDAB,N)
    real(REAL32) :: X_rf(N), X_mfi(N)
    real(REAL32) :: scale_rf, scale_mfi, CN_rf(N), CN_mfi(N)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Upper triangular band matrix (diagonal 2,4,6; superdiagonal 1,2)
    AB = 0.0_wp
    AB(1,2) = 1.0_wp
    AB(1,3) = 2.0_wp
    AB(2,1) = 2.0_wp
    AB(2,2) = 4.0_wp
    AB(2,3) = 6.0_wp

    ! Reference (normin='N')
    X_rf = 1.0_wp
    CN_rf = 0.0_wp
    call slatbs('U', 'N', 'N', 'N', N, KD, AB, LDAB, X_rf, scale_rf, CN_rf, info_rf)
    call assert(info_rf == 0, "f77 slatbs failed")

    ! MFI (cnorm returned as an output)
    X_mfi = 1.0_wp
    CN_mfi = 0.0_wp
    call mfi_slatbs(AB, X_mfi, KD, cnorm=CN_mfi, scale=scale_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(X_mfi*scale_mfi - X_rf*scale_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(CN_mfi - CN_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_slatbs")

    ! normin='Y' with the norms from the previous call
    X_rf = 1.0_wp
    call slatbs('U', 'N', 'N', 'Y', N, KD, AB, LDAB, X_rf, scale_rf, CN_rf, info_rf)
    call assert(info_rf == 0, "f77 slatbs failed (normin='Y')")
    X_mfi = 1.0_wp
    CN_mfi = CN_rf
    call mfi_slatbs(AB, X_mfi, KD, normin='Y', cnorm=CN_mfi, scale=scale_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(X_mfi*scale_mfi - X_rf*scale_rf) < sqrt(epsilon(1.0_wp))), &
                "normin='Y' results differ for mfi_slatbs")

    ! Overflow-prone: scaling actually kicks in
    block
        real(REAL32) :: AB_t(LDAB,N), X_t_rf(N), X_t_mfi(N)
        real(REAL32) :: sc_rf, sc_mfi, cn_t(N)
        AB_t = 0.0_wp
        AB_t(2,1) = tiny(1.0_wp)
        AB_t(2,2) = 1.0_wp
        AB_t(2,3) = 1.0_wp
        X_t_rf = huge(1.0_wp)/4.0_wp
        cn_t = 0.0_wp
        call slatbs('U', 'N', 'N', 'N', N, KD, AB_t, LDAB, X_t_rf, sc_rf, cn_t, info_rf)
        call assert(info_rf == 0 .and. sc_rf /= 1.0_wp, "reference did not scale")
        X_t_mfi = huge(1.0_wp)/4.0_wp
        call mfi_slatbs(AB_t, X_t_mfi, KD, scale=sc_mfi, info=info_mfi)
        call assert(info_mfi == 0 .and. sc_mfi == sc_rf .and. &
                    all(abs(X_t_mfi*sc_mfi - X_t_rf*sc_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(X_t_rf)))), &
                    "scaled solve differs for mfi_slatbs")
    end block

    ! Lower triangle (band layout differs for 'L')
    block
        real(REAL32) :: AB_L(LDAB,N)
        real(REAL32) :: XL_rf(N), XL_mfi(N)
        real(REAL32) :: sc_l_rf, sc_l_mfi, cn_l(N)
        AB_L = 0.0_wp
        AB_L(1,1) = 2.0_wp
        AB_L(1,2) = 4.0_wp
        AB_L(1,3) = 6.0_wp
        AB_L(2,1) = 1.0_wp
        AB_L(2,2) = 2.0_wp
        XL_rf = 1.0_wp
        cn_l = 0.0_wp
        call slatbs('L', 'N', 'N', 'N', N, KD, AB_L, LDAB, XL_rf, sc_l_rf, cn_l, info_rf)
        call assert(info_rf == 0, "f77 slatbs failed (uplo='L')")
        XL_mfi = 1.0_wp
        call mfi_slatbs(AB_L, XL_mfi, KD, uplo='L', scale=sc_l_mfi, info=info_mfi)
        call assert(info_mfi == info_rf .and. &
                    all(abs(XL_mfi*sc_l_mfi - XL_rf*sc_l_rf) < sqrt(epsilon(1.0_wp))), &
                    "uplo='L' results differ for mfi_slatbs")
    end block

    ! Invalid arguments
    X_mfi = 1.0_wp
    call mfi_slatbs(AB, X_mfi, KD, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_slatbs")
    X_mfi = 1.0_wp
    call mfi_slatbs(AB, X_mfi, -1, info=info_mfi)
    call assert(info_mfi == -1001, "negative kd not rejected by mfi_slatbs")
    call mfi_slatbs(AB, X_mfi, KD, normin='Y', info=info_mfi)
    call assert(info_mfi == -1001, "normin='Y' without cnorm not rejected by mfi_slatbs")
    block
        real(REAL32) :: AB_short(1,N)
        AB_short = 0.0_wp
        call mfi_slatbs(AB_short, X_mfi, KD, info=info_mfi)
        call assert(info_mfi == -1001, "short ab not rejected by mfi_slatbs")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dlatbs_gpu
    use f77_lapack, only: dlatbs
    use mfi_blas
    use mfi_lapack, only: mfi_latbs, mfi_dlatbs

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3, KD = 1, LDAB = KD+1
    real(REAL64) :: AB(LDAB,N)
    real(REAL64) :: X_rf(N), X_mfi(N)
    real(REAL64) :: scale_rf, scale_mfi, CN_rf(N), CN_mfi(N)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Upper triangular band matrix (diagonal 2,4,6; superdiagonal 1,2)
    AB = 0.0_wp
    AB(1,2) = 1.0_wp
    AB(1,3) = 2.0_wp
    AB(2,1) = 2.0_wp
    AB(2,2) = 4.0_wp
    AB(2,3) = 6.0_wp

    ! Reference (normin='N')
    X_rf = 1.0_wp
    CN_rf = 0.0_wp
    call dlatbs('U', 'N', 'N', 'N', N, KD, AB, LDAB, X_rf, scale_rf, CN_rf, info_rf)
    call assert(info_rf == 0, "f77 dlatbs failed")

    ! MFI (cnorm returned as an output)
    X_mfi = 1.0_wp
    CN_mfi = 0.0_wp
    call mfi_dlatbs(AB, X_mfi, KD, cnorm=CN_mfi, scale=scale_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(X_mfi*scale_mfi - X_rf*scale_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(CN_mfi - CN_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dlatbs")

    ! normin='Y' with the norms from the previous call
    X_rf = 1.0_wp
    call dlatbs('U', 'N', 'N', 'Y', N, KD, AB, LDAB, X_rf, scale_rf, CN_rf, info_rf)
    call assert(info_rf == 0, "f77 dlatbs failed (normin='Y')")
    X_mfi = 1.0_wp
    CN_mfi = CN_rf
    call mfi_dlatbs(AB, X_mfi, KD, normin='Y', cnorm=CN_mfi, scale=scale_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(X_mfi*scale_mfi - X_rf*scale_rf) < sqrt(epsilon(1.0_wp))), &
                "normin='Y' results differ for mfi_dlatbs")

    ! Overflow-prone: scaling actually kicks in
    block
        real(REAL64) :: AB_t(LDAB,N), X_t_rf(N), X_t_mfi(N)
        real(REAL64) :: sc_rf, sc_mfi, cn_t(N)
        AB_t = 0.0_wp
        AB_t(2,1) = tiny(1.0_wp)
        AB_t(2,2) = 1.0_wp
        AB_t(2,3) = 1.0_wp
        X_t_rf = huge(1.0_wp)/4.0_wp
        cn_t = 0.0_wp
        call dlatbs('U', 'N', 'N', 'N', N, KD, AB_t, LDAB, X_t_rf, sc_rf, cn_t, info_rf)
        call assert(info_rf == 0 .and. sc_rf /= 1.0_wp, "reference did not scale")
        X_t_mfi = huge(1.0_wp)/4.0_wp
        call mfi_dlatbs(AB_t, X_t_mfi, KD, scale=sc_mfi, info=info_mfi)
        call assert(info_mfi == 0 .and. sc_mfi == sc_rf .and. &
                    all(abs(X_t_mfi*sc_mfi - X_t_rf*sc_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(X_t_rf)))), &
                    "scaled solve differs for mfi_dlatbs")
    end block

    ! Lower triangle (band layout differs for 'L')
    block
        real(REAL64) :: AB_L(LDAB,N)
        real(REAL64) :: XL_rf(N), XL_mfi(N)
        real(REAL64) :: sc_l_rf, sc_l_mfi, cn_l(N)
        AB_L = 0.0_wp
        AB_L(1,1) = 2.0_wp
        AB_L(1,2) = 4.0_wp
        AB_L(1,3) = 6.0_wp
        AB_L(2,1) = 1.0_wp
        AB_L(2,2) = 2.0_wp
        XL_rf = 1.0_wp
        cn_l = 0.0_wp
        call dlatbs('L', 'N', 'N', 'N', N, KD, AB_L, LDAB, XL_rf, sc_l_rf, cn_l, info_rf)
        call assert(info_rf == 0, "f77 dlatbs failed (uplo='L')")
        XL_mfi = 1.0_wp
        call mfi_dlatbs(AB_L, XL_mfi, KD, uplo='L', scale=sc_l_mfi, info=info_mfi)
        call assert(info_mfi == info_rf .and. &
                    all(abs(XL_mfi*sc_l_mfi - XL_rf*sc_l_rf) < sqrt(epsilon(1.0_wp))), &
                    "uplo='L' results differ for mfi_dlatbs")
    end block

    ! Invalid arguments
    X_mfi = 1.0_wp
    call mfi_dlatbs(AB, X_mfi, KD, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_dlatbs")
    X_mfi = 1.0_wp
    call mfi_dlatbs(AB, X_mfi, -1, info=info_mfi)
    call assert(info_mfi == -1001, "negative kd not rejected by mfi_dlatbs")
    call mfi_dlatbs(AB, X_mfi, KD, normin='Y', info=info_mfi)
    call assert(info_mfi == -1001, "normin='Y' without cnorm not rejected by mfi_dlatbs")
    block
        real(REAL64) :: AB_short(1,N)
        AB_short = 0.0_wp
        call mfi_dlatbs(AB_short, X_mfi, KD, info=info_mfi)
        call assert(info_mfi == -1001, "short ab not rejected by mfi_dlatbs")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_clatbs_gpu
    use f77_lapack, only: clatbs
    use mfi_blas
    use mfi_lapack, only: mfi_latbs, mfi_clatbs

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3, KD = 1, LDAB = KD+1
    complex(REAL32) :: AB(LDAB,N)
    complex(REAL32) :: X_rf(N), X_mfi(N)
    real(REAL32) :: scale_rf, scale_mfi, CN_rf(N), CN_mfi(N)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Upper triangular band matrix (diagonal 2,4,6; superdiagonal 1,2)
    AB = 0.0_wp
    AB(1,2) = cmplx(1.0_wp, 0.5_wp, wp)
    AB(1,3) = cmplx(2.0_wp, -1.0_wp, wp)
    AB(2,1) = 2.0_wp
    AB(2,2) = 4.0_wp
    AB(2,3) = 6.0_wp

    ! Reference (normin='N')
    X_rf = 1.0_wp
    CN_rf = 0.0_wp
    call clatbs('U', 'N', 'N', 'N', N, KD, AB, LDAB, X_rf, scale_rf, CN_rf, info_rf)
    call assert(info_rf == 0, "f77 clatbs failed")

    ! MFI (cnorm returned as an output)
    X_mfi = 1.0_wp
    CN_mfi = 0.0_wp
    call mfi_clatbs(AB, X_mfi, KD, cnorm=CN_mfi, scale=scale_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(X_mfi*scale_mfi - X_rf*scale_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(CN_mfi - CN_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_clatbs")

    ! normin='Y' with the norms from the previous call
    X_rf = 1.0_wp
    call clatbs('U', 'N', 'N', 'Y', N, KD, AB, LDAB, X_rf, scale_rf, CN_rf, info_rf)
    call assert(info_rf == 0, "f77 clatbs failed (normin='Y')")
    X_mfi = 1.0_wp
    CN_mfi = CN_rf
    call mfi_clatbs(AB, X_mfi, KD, normin='Y', cnorm=CN_mfi, scale=scale_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(X_mfi*scale_mfi - X_rf*scale_rf) < sqrt(epsilon(1.0_wp))), &
                "normin='Y' results differ for mfi_clatbs")

    ! Overflow-prone: scaling actually kicks in
    block
        complex(REAL32) :: AB_t(LDAB,N), X_t_rf(N), X_t_mfi(N)
        real(REAL32) :: sc_rf, sc_mfi, cn_t(N)
        AB_t = 0.0_wp
        AB_t(2,1) = tiny(1.0_wp)
        AB_t(2,2) = 1.0_wp
        AB_t(2,3) = 1.0_wp
        X_t_rf = huge(1.0_wp)/4.0_wp
        cn_t = 0.0_wp
        call clatbs('U', 'N', 'N', 'N', N, KD, AB_t, LDAB, X_t_rf, sc_rf, cn_t, info_rf)
        call assert(info_rf == 0 .and. sc_rf /= 1.0_wp, "reference did not scale")
        X_t_mfi = huge(1.0_wp)/4.0_wp
        call mfi_clatbs(AB_t, X_t_mfi, KD, scale=sc_mfi, info=info_mfi)
        call assert(info_mfi == 0 .and. sc_mfi == sc_rf .and. &
                    all(abs(X_t_mfi*sc_mfi - X_t_rf*sc_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(X_t_rf)))), &
                    "scaled solve differs for mfi_clatbs")
    end block

    ! Lower triangle (band layout differs for 'L')
    block
        complex(REAL32) :: AB_L(LDAB,N)
        complex(REAL32) :: XL_rf(N), XL_mfi(N)
        real(REAL32) :: sc_l_rf, sc_l_mfi, cn_l(N)
        AB_L = 0.0_wp
        AB_L(1,1) = 2.0_wp
        AB_L(1,2) = 4.0_wp
        AB_L(1,3) = 6.0_wp
        AB_L(2,1) = 1.0_wp
        AB_L(2,2) = 2.0_wp
        XL_rf = 1.0_wp
        cn_l = 0.0_wp
        call clatbs('L', 'N', 'N', 'N', N, KD, AB_L, LDAB, XL_rf, sc_l_rf, cn_l, info_rf)
        call assert(info_rf == 0, "f77 clatbs failed (uplo='L')")
        XL_mfi = 1.0_wp
        call mfi_clatbs(AB_L, XL_mfi, KD, uplo='L', scale=sc_l_mfi, info=info_mfi)
        call assert(info_mfi == info_rf .and. &
                    all(abs(XL_mfi*sc_l_mfi - XL_rf*sc_l_rf) < sqrt(epsilon(1.0_wp))), &
                    "uplo='L' results differ for mfi_clatbs")
    end block

    ! Invalid arguments
    X_mfi = 1.0_wp
    call mfi_clatbs(AB, X_mfi, KD, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_clatbs")
    X_mfi = 1.0_wp
    call mfi_clatbs(AB, X_mfi, -1, info=info_mfi)
    call assert(info_mfi == -1001, "negative kd not rejected by mfi_clatbs")
    call mfi_clatbs(AB, X_mfi, KD, normin='Y', info=info_mfi)
    call assert(info_mfi == -1001, "normin='Y' without cnorm not rejected by mfi_clatbs")
    block
        complex(REAL32) :: AB_short(1,N)
        AB_short = 0.0_wp
        call mfi_clatbs(AB_short, X_mfi, KD, info=info_mfi)
        call assert(info_mfi == -1001, "short ab not rejected by mfi_clatbs")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zlatbs_gpu
    use f77_lapack, only: zlatbs
    use mfi_blas
    use mfi_lapack, only: mfi_latbs, mfi_zlatbs

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3, KD = 1, LDAB = KD+1
    complex(REAL64) :: AB(LDAB,N)
    complex(REAL64) :: X_rf(N), X_mfi(N)
    real(REAL64) :: scale_rf, scale_mfi, CN_rf(N), CN_mfi(N)
    integer :: info_rf, info_mfi

    call mfi_force_gpu()

    ! Upper triangular band matrix (diagonal 2,4,6; superdiagonal 1,2)
    AB = 0.0_wp
    AB(1,2) = cmplx(1.0_wp, 0.5_wp, wp)
    AB(1,3) = cmplx(2.0_wp, -1.0_wp, wp)
    AB(2,1) = 2.0_wp
    AB(2,2) = 4.0_wp
    AB(2,3) = 6.0_wp

    ! Reference (normin='N')
    X_rf = 1.0_wp
    CN_rf = 0.0_wp
    call zlatbs('U', 'N', 'N', 'N', N, KD, AB, LDAB, X_rf, scale_rf, CN_rf, info_rf)
    call assert(info_rf == 0, "f77 zlatbs failed")

    ! MFI (cnorm returned as an output)
    X_mfi = 1.0_wp
    CN_mfi = 0.0_wp
    call mfi_zlatbs(AB, X_mfi, KD, cnorm=CN_mfi, scale=scale_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(X_mfi*scale_mfi - X_rf*scale_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(CN_mfi - CN_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_zlatbs")

    ! normin='Y' with the norms from the previous call
    X_rf = 1.0_wp
    call zlatbs('U', 'N', 'N', 'Y', N, KD, AB, LDAB, X_rf, scale_rf, CN_rf, info_rf)
    call assert(info_rf == 0, "f77 zlatbs failed (normin='Y')")
    X_mfi = 1.0_wp
    CN_mfi = CN_rf
    call mfi_zlatbs(AB, X_mfi, KD, normin='Y', cnorm=CN_mfi, scale=scale_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                all(abs(X_mfi*scale_mfi - X_rf*scale_rf) < sqrt(epsilon(1.0_wp))), &
                "normin='Y' results differ for mfi_zlatbs")

    ! Overflow-prone: scaling actually kicks in
    block
        complex(REAL64) :: AB_t(LDAB,N), X_t_rf(N), X_t_mfi(N)
        real(REAL64) :: sc_rf, sc_mfi, cn_t(N)
        AB_t = 0.0_wp
        AB_t(2,1) = tiny(1.0_wp)
        AB_t(2,2) = 1.0_wp
        AB_t(2,3) = 1.0_wp
        X_t_rf = huge(1.0_wp)/4.0_wp
        cn_t = 0.0_wp
        call zlatbs('U', 'N', 'N', 'N', N, KD, AB_t, LDAB, X_t_rf, sc_rf, cn_t, info_rf)
        call assert(info_rf == 0 .and. sc_rf /= 1.0_wp, "reference did not scale")
        X_t_mfi = huge(1.0_wp)/4.0_wp
        call mfi_zlatbs(AB_t, X_t_mfi, KD, scale=sc_mfi, info=info_mfi)
        call assert(info_mfi == 0 .and. sc_mfi == sc_rf .and. &
                    all(abs(X_t_mfi*sc_mfi - X_t_rf*sc_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(X_t_rf)))), &
                    "scaled solve differs for mfi_zlatbs")
    end block

    ! Lower triangle (band layout differs for 'L')
    block
        complex(REAL64) :: AB_L(LDAB,N)
        complex(REAL64) :: XL_rf(N), XL_mfi(N)
        real(REAL64) :: sc_l_rf, sc_l_mfi, cn_l(N)
        AB_L = 0.0_wp
        AB_L(1,1) = 2.0_wp
        AB_L(1,2) = 4.0_wp
        AB_L(1,3) = 6.0_wp
        AB_L(2,1) = 1.0_wp
        AB_L(2,2) = 2.0_wp
        XL_rf = 1.0_wp
        cn_l = 0.0_wp
        call zlatbs('L', 'N', 'N', 'N', N, KD, AB_L, LDAB, XL_rf, sc_l_rf, cn_l, info_rf)
        call assert(info_rf == 0, "f77 zlatbs failed (uplo='L')")
        XL_mfi = 1.0_wp
        call mfi_zlatbs(AB_L, XL_mfi, KD, uplo='L', scale=sc_l_mfi, info=info_mfi)
        call assert(info_mfi == info_rf .and. &
                    all(abs(XL_mfi*sc_l_mfi - XL_rf*sc_l_rf) < sqrt(epsilon(1.0_wp))), &
                    "uplo='L' results differ for mfi_zlatbs")
    end block

    ! Invalid arguments
    X_mfi = 1.0_wp
    call mfi_zlatbs(AB, X_mfi, KD, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_zlatbs")
    X_mfi = 1.0_wp
    call mfi_zlatbs(AB, X_mfi, -1, info=info_mfi)
    call assert(info_mfi == -1001, "negative kd not rejected by mfi_zlatbs")
    call mfi_zlatbs(AB, X_mfi, KD, normin='Y', info=info_mfi)
    call assert(info_mfi == -1001, "normin='Y' without cnorm not rejected by mfi_zlatbs")
    block
        complex(REAL64) :: AB_short(1,N)
        AB_short = 0.0_wp
        call mfi_zlatbs(AB_short, X_mfi, KD, info=info_mfi)
        call assert(info_mfi == -1001, "short ab not rejected by mfi_zlatbs")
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


