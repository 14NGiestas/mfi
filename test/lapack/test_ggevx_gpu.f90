  program test_ggevx_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sggevx, dggevx, cggevx, zggevx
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
 call test_sggevx_gpu 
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
        "testing [31ms[0m mfi_ggevx ([32mGPU[0m) against [31msggevx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dggevx_gpu 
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
        "testing [32md[0m mfi_ggevx ([32mGPU[0m) against [32mdggevx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cggevx_gpu 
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
        "testing [34mc[0m mfi_ggevx ([32mGPU[0m) against [34mcggevx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zggevx_gpu 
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
        "testing [33mz[0m mfi_ggevx ([32mGPU[0m) against [33mzggevx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sggevx_gpu
    use f77_lapack, only: sggevx, f77_ggevx
    use mfi_blas
    use mfi_lapack, only: mfi_ggevx, mfi_sggevx

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    real(REAL32) :: A(N,N), A_in(N,N), B(N,N), B_in(N,N)
    real(REAL32) :: VL(N,N), VL_rf(N,N), VR(N,N), VR_rf(N,N)
    real(REAL32) :: ALPHAR(N), ALPHAR_rf(N), ALPHAI(N), ALPHAI_rf(N), BETA(N), BETA_rf(N)
    real(REAL32) :: LSCALE(N), LSCALE_rf(N), RSCALE(N), RSCALE_rf(N)
    real(REAL32) :: RCONDE(N), RCONDE_rf(N), RCONDV(N), RCONDV_rf(N)
    real(REAL32) :: ABNRM, ABNRM_rf, BBNRM, BBNRM_rf, tol
    real(REAL32) :: LSCALE_big(N+1)
    integer :: ILO, ILO_rf, IHI, IHI_rf
    logical :: BWORK(N)
    real(REAL32), allocatable :: work(:)
    integer, allocatable :: iwork(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    A(1,1) = 3.0_wp
    A(1,2) = 1.0_wp
    A(1,3) = 0.25_wp
    A(2,1) = -1.0_wp
    A(2,2) = 1.0_wp
    A(2,3) = 0.5_wp
    A(3,3) = 2.0_wp
    A(3,4) = 0.75_wp
    A(4,1) = 0.5_wp
    A(4,4) = -1.5_wp
    B = 0.0_wp
    B(1,1) = 1.0_wp
    B(1,2) = 0.1_wp
    B(2,2) = 2.0_wp
    B(2,3) = 0.2_wp
    B(3,3) = 1.5_wp
    B(3,4) = 0.3_wp
    B(4,1) = 0.1_wp
    B(4,4) = 0.5_wp

    ! Reference: balanc = 'B', both eigenvectors, condition numbers
    A_in = A
    B_in = B
    allocate(work(1))
    allocate(iwork(N+6))
    lwork = -1
    call sggevx('B', 'V', 'V', 'B', N, A_in, N, B_in, N, ALPHAR_rf, ALPHAI_rf, BETA_rf, &
                 VL_rf, N, VR_rf, N, ILO_rf, IHI_rf, LSCALE_rf, RSCALE_rf, ABNRM_rf, &
                 BBNRM_rf, RCONDE_rf, RCONDV_rf, work, lwork, iwork, BWORK, info)
    call assert(info == 0, "workspace query failed for sggevx")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    B_in = B
    call sggevx('B', 'V', 'V', 'B', N, A_in, N, B_in, N, ALPHAR_rf, ALPHAI_rf, BETA_rf, &
                 VL_rf, N, VR_rf, N, ILO_rf, IHI_rf, LSCALE_rf, RSCALE_rf, ABNRM_rf, &
                 BBNRM_rf, RCONDE_rf, RCONDV_rf, work, lwork, iwork, BWORK, info)
    info_rf = info
    call assert(info_rf == 0, "f77 sggevx failed")

    ! mfi: all outputs (sense defaults to 'B')
    A_in = A
    B_in = B
    VL = 0.0_wp
    VR = 0.0_wp
    LSCALE = 0.0_wp
    RSCALE = 0.0_wp
    RCONDE = 0.0_wp
    RCONDV = 0.0_wp
    ABNRM = 0.0_wp
    BBNRM = 0.0_wp
    ILO = 0
    IHI = 0
    ALPHAR = 0.0_wp
    ALPHAI = 0.0_wp
    BETA = 0.0_wp
    call mfi_ggevx(A_in, B_in, ALPHAR, ALPHAI, BETA, vl=VL, vr=VR, lscale=LSCALE, &
                rscale=RSCALE, abnrm=ABNRM, bbnrm=BBNRM, rconde=RCONDE, rcondv=RCONDV, &
                ilo=ILO, ihi=IHI, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ALPHAR - ALPHAR_rf) <= tol * max(1.0_wp, maxval(abs(ALPHAR_rf)))) .and. &
        all(abs(ALPHAI - ALPHAI_rf) <= tol * max(1.0_wp, maxval(abs(ALPHAI_rf)))) .and. &
        all(abs(BETA - BETA_rf) <= tol * max(1.0_wp, maxval(abs(BETA_rf)))) .and. &
        all(abs(abs(VL) - abs(VL_rf)) <= tol * max(1.0_wp, maxval(abs(VL_rf)))) .and. &
        all(abs(abs(VR) - abs(VR_rf)) <= tol * max(1.0_wp, maxval(abs(VR_rf)))) .and. &
        all(abs(LSCALE - LSCALE_rf) <= tol * max(1.0_wp, maxval(abs(LSCALE_rf)))) .and. &
        all(abs(RSCALE - RSCALE_rf) <= tol * max(1.0_wp, maxval(abs(RSCALE_rf)))) .and. &
        abs(ABNRM - ABNRM_rf) <= tol * max(1.0_wp, abs(ABNRM_rf)) .and. &
        abs(BBNRM - BBNRM_rf) <= tol * max(1.0_wp, abs(BBNRM_rf)) .and. &
        ILO == ILO_rf .and. IHI == IHI_rf .and. &
        all(abs(RCONDE - RCONDE_rf) <= 10*tol*abs(RCONDE_rf)) .and. &
        all(abs(RCONDV - RCONDV_rf) <= 10*tol*abs(RCONDV_rf)), &
        "different results for mfi_ggevx (full)")

    ! larger output buffers are accepted; only their first n entries are set
    A_in = A
    B_in = B
    LSCALE_big = -1.0_wp
    call mfi_ggevx(A_in, B_in, ALPHAR, ALPHAI, BETA, lscale=LSCALE_big, info=info_mfi)
    call assert(info_mfi == 0 .and. all(LSCALE_big(1:N) == LSCALE_rf) .and. &
        LSCALE_big(N+1) == -1.0_wp, "larger lscale buffer mishandled by mfi_ggevx")

    ! mfi: condition numbers only (LAPACK computes the vectors internally)
    A_in = A
    B_in = B
    RCONDE = -1.0_wp
    RCONDV = -1.0_wp
    call mfi_ggevx(A_in, B_in, ALPHAR, ALPHAI, BETA, rconde=RCONDE, rcondv=RCONDV, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(RCONDE - RCONDE_rf) <= 10*tol*abs(RCONDE_rf)) .and. &
        all(abs(RCONDV - RCONDV_rf) <= 10*tol*abs(RCONDV_rf)), &
        "different condition numbers for mfi_ggevx without vectors")

    ! mfi: eigenvalues only (defaults)
    A_in = A
    B_in = B
    call mfi_ggevx(A_in, B_in, ALPHAR, ALPHAI, BETA, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ALPHAR - ALPHAR_rf) <= tol * max(1.0_wp, maxval(abs(ALPHAR_rf)))) .and. &
        all(abs(ALPHAI - ALPHAI_rf) <= tol * max(1.0_wp, maxval(abs(ALPHAI_rf)))) .and. &
        all(abs(BETA - BETA_rf) <= tol * max(1.0_wp, maxval(abs(BETA_rf)))), &
        "different eigenvalues for mfi_ggevx (defaults)")

    ! mfi: sense = 'N' does not compute the condition numbers (they are zeroed)
    A_in = A
    B_in = B
    RCONDE = -1.0_wp
    RCONDV = -1.0_wp
    call mfi_ggevx(A_in, B_in, ALPHAR, ALPHAI, BETA, sense='N', rconde=RCONDE, rcondv=RCONDV, info=info_mfi)
    call assert(info_mfi == 0 .and. all(RCONDE == 0.0_wp) .and. all(RCONDV == 0.0_wp), &
        "condition numbers not zeroed for mfi_ggevx with sense = 'N'")

    ! mfi: sense = 'E' (eigenvalue condition numbers; rcondv is zeroed)
    A_in = A
    B_in = B
    RCONDE = -1.0_wp
    RCONDV = -1.0_wp
    call mfi_ggevx(A_in, B_in, ALPHAR, ALPHAI, BETA, sense='E', rconde=RCONDE, rcondv=RCONDV, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(RCONDE - RCONDE_rf) <= 10*tol*abs(RCONDE_rf)) .and. &
        all(RCONDV == 0.0_wp), &
        "different eigenvalue condition numbers for mfi_ggevx (sense = 'E')")

    ! mfi: sense = 'V' (eigenvector condition numbers; rconde is zeroed)
    A_in = A
    B_in = B
    RCONDE = -1.0_wp
    RCONDV = -1.0_wp
    call mfi_ggevx(A_in, B_in, ALPHAR, ALPHAI, BETA, sense='V', rconde=RCONDE, rcondv=RCONDV, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(RCONDV - RCONDV_rf) <= 10*tol*abs(RCONDV_rf)) .and. &
        all(RCONDE == 0.0_wp), &
        "different eigenvector condition numbers for mfi_ggevx (sense = 'V')")

    ! Reference without balancing, eigenvalues only
    A_in = A
    B_in = B
    call sggevx('N', 'N', 'N', 'N', N, A_in, N, B_in, N, ALPHAR_rf, ALPHAI_rf, BETA_rf, &
                 VL_rf, N, VR_rf, N, ILO_rf, IHI_rf, LSCALE_rf, RSCALE_rf, ABNRM_rf, &
                 BBNRM_rf, RCONDE_rf, RCONDV_rf, work, lwork, iwork, BWORK, info)
    call assert(info == 0, "f77 sggevx failed (balanc = 'N')")
    A_in = A
    B_in = B
    call mfi_ggevx(A_in, B_in, ALPHAR, ALPHAI, BETA, abnrm=ABNRM, bbnrm=BBNRM, balanc='N', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(ALPHAR - ALPHAR_rf) <= tol * max(1.0_wp, maxval(abs(ALPHAR_rf)))) .and. &
        all(abs(ALPHAI - ALPHAI_rf) <= tol * max(1.0_wp, maxval(abs(ALPHAI_rf)))) .and. &
        all(abs(BETA - BETA_rf) <= tol * max(1.0_wp, maxval(abs(BETA_rf)))) .and. &
        abs(ABNRM - ABNRM_rf) <= tol * max(1.0_wp, abs(ABNRM_rf)) .and. &
        abs(BBNRM - BBNRM_rf) <= tol * max(1.0_wp, abs(BBNRM_rf)), &
        "different results for mfi_ggevx (balanc = 'N')")

    ! Error paths
    A_in = A
    B_in = B
    call mfi_ggevx(A_in, B_in(1:N-1,:), ALPHAR, ALPHAI, BETA, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(A_in == A) .and. all(B_in == B), &
        "short b not rejected by mfi_ggevx or matrices modified")

    call mfi_ggevx(A_in(1:N-1,:), B_in, ALPHAR, ALPHAI, BETA, info=info_mfi)
    call assert(info_mfi == -1001, "short a not rejected by mfi_ggevx")

    call mfi_ggevx(A_in, B_in, ALPHAR, ALPHAI, BETA, lscale=LSCALE(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short lscale not rejected by mfi_ggevx")

    call mfi_ggevx(A_in, B_in, ALPHAR, ALPHAI, BETA, rconde=RCONDE(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short rconde not rejected by mfi_ggevx")

    call mfi_ggevx(A_in, B_in, ALPHAR, ALPHAI, BETA, vl=VL(1:N-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short vl not rejected by mfi_ggevx")

    call mfi_ggevx(A_in, B_in, ALPHAR(1:N-1), ALPHAI, BETA, info=info_mfi)
    call assert(info_mfi == -1001, "short eigenvalue array not rejected by mfi_ggevx")

    call mfi_ggevx(A_in, B_in, ALPHAR, ALPHAI, BETA, rscale=RSCALE(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short rscale not rejected by mfi_ggevx")

    call mfi_ggevx(A_in, B_in, ALPHAR, ALPHAI, BETA, vr=VR(1:N-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short vr not rejected by mfi_ggevx")

    call mfi_ggevx(A_in, B_in, ALPHAR, ALPHAI, BETA, rcondv=RCONDV(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short rcondv not rejected by mfi_ggevx")

    call mfi_ggevx(A(1:0,1:0), B(1:0,1:0), ALPHAR(1:0), ALPHAI(1:0), BETA(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_ggevx")

    deallocate(work)
    deallocate(iwork)

    call mfi_force_cpu()
end subroutine
subroutine test_dggevx_gpu
    use f77_lapack, only: dggevx, f77_ggevx
    use mfi_blas
    use mfi_lapack, only: mfi_ggevx, mfi_dggevx

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    real(REAL64) :: A(N,N), A_in(N,N), B(N,N), B_in(N,N)
    real(REAL64) :: VL(N,N), VL_rf(N,N), VR(N,N), VR_rf(N,N)
    real(REAL64) :: ALPHAR(N), ALPHAR_rf(N), ALPHAI(N), ALPHAI_rf(N), BETA(N), BETA_rf(N)
    real(REAL64) :: LSCALE(N), LSCALE_rf(N), RSCALE(N), RSCALE_rf(N)
    real(REAL64) :: RCONDE(N), RCONDE_rf(N), RCONDV(N), RCONDV_rf(N)
    real(REAL64) :: ABNRM, ABNRM_rf, BBNRM, BBNRM_rf, tol
    real(REAL64) :: LSCALE_big(N+1)
    integer :: ILO, ILO_rf, IHI, IHI_rf
    logical :: BWORK(N)
    real(REAL64), allocatable :: work(:)
    integer, allocatable :: iwork(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    A(1,1) = 3.0_wp
    A(1,2) = 1.0_wp
    A(1,3) = 0.25_wp
    A(2,1) = -1.0_wp
    A(2,2) = 1.0_wp
    A(2,3) = 0.5_wp
    A(3,3) = 2.0_wp
    A(3,4) = 0.75_wp
    A(4,1) = 0.5_wp
    A(4,4) = -1.5_wp
    B = 0.0_wp
    B(1,1) = 1.0_wp
    B(1,2) = 0.1_wp
    B(2,2) = 2.0_wp
    B(2,3) = 0.2_wp
    B(3,3) = 1.5_wp
    B(3,4) = 0.3_wp
    B(4,1) = 0.1_wp
    B(4,4) = 0.5_wp

    ! Reference: balanc = 'B', both eigenvectors, condition numbers
    A_in = A
    B_in = B
    allocate(work(1))
    allocate(iwork(N+6))
    lwork = -1
    call dggevx('B', 'V', 'V', 'B', N, A_in, N, B_in, N, ALPHAR_rf, ALPHAI_rf, BETA_rf, &
                 VL_rf, N, VR_rf, N, ILO_rf, IHI_rf, LSCALE_rf, RSCALE_rf, ABNRM_rf, &
                 BBNRM_rf, RCONDE_rf, RCONDV_rf, work, lwork, iwork, BWORK, info)
    call assert(info == 0, "workspace query failed for dggevx")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    B_in = B
    call dggevx('B', 'V', 'V', 'B', N, A_in, N, B_in, N, ALPHAR_rf, ALPHAI_rf, BETA_rf, &
                 VL_rf, N, VR_rf, N, ILO_rf, IHI_rf, LSCALE_rf, RSCALE_rf, ABNRM_rf, &
                 BBNRM_rf, RCONDE_rf, RCONDV_rf, work, lwork, iwork, BWORK, info)
    info_rf = info
    call assert(info_rf == 0, "f77 dggevx failed")

    ! mfi: all outputs (sense defaults to 'B')
    A_in = A
    B_in = B
    VL = 0.0_wp
    VR = 0.0_wp
    LSCALE = 0.0_wp
    RSCALE = 0.0_wp
    RCONDE = 0.0_wp
    RCONDV = 0.0_wp
    ABNRM = 0.0_wp
    BBNRM = 0.0_wp
    ILO = 0
    IHI = 0
    ALPHAR = 0.0_wp
    ALPHAI = 0.0_wp
    BETA = 0.0_wp
    call mfi_ggevx(A_in, B_in, ALPHAR, ALPHAI, BETA, vl=VL, vr=VR, lscale=LSCALE, &
                rscale=RSCALE, abnrm=ABNRM, bbnrm=BBNRM, rconde=RCONDE, rcondv=RCONDV, &
                ilo=ILO, ihi=IHI, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ALPHAR - ALPHAR_rf) <= tol * max(1.0_wp, maxval(abs(ALPHAR_rf)))) .and. &
        all(abs(ALPHAI - ALPHAI_rf) <= tol * max(1.0_wp, maxval(abs(ALPHAI_rf)))) .and. &
        all(abs(BETA - BETA_rf) <= tol * max(1.0_wp, maxval(abs(BETA_rf)))) .and. &
        all(abs(abs(VL) - abs(VL_rf)) <= tol * max(1.0_wp, maxval(abs(VL_rf)))) .and. &
        all(abs(abs(VR) - abs(VR_rf)) <= tol * max(1.0_wp, maxval(abs(VR_rf)))) .and. &
        all(abs(LSCALE - LSCALE_rf) <= tol * max(1.0_wp, maxval(abs(LSCALE_rf)))) .and. &
        all(abs(RSCALE - RSCALE_rf) <= tol * max(1.0_wp, maxval(abs(RSCALE_rf)))) .and. &
        abs(ABNRM - ABNRM_rf) <= tol * max(1.0_wp, abs(ABNRM_rf)) .and. &
        abs(BBNRM - BBNRM_rf) <= tol * max(1.0_wp, abs(BBNRM_rf)) .and. &
        ILO == ILO_rf .and. IHI == IHI_rf .and. &
        all(abs(RCONDE - RCONDE_rf) <= 10*tol*abs(RCONDE_rf)) .and. &
        all(abs(RCONDV - RCONDV_rf) <= 10*tol*abs(RCONDV_rf)), &
        "different results for mfi_ggevx (full)")

    ! larger output buffers are accepted; only their first n entries are set
    A_in = A
    B_in = B
    LSCALE_big = -1.0_wp
    call mfi_ggevx(A_in, B_in, ALPHAR, ALPHAI, BETA, lscale=LSCALE_big, info=info_mfi)
    call assert(info_mfi == 0 .and. all(LSCALE_big(1:N) == LSCALE_rf) .and. &
        LSCALE_big(N+1) == -1.0_wp, "larger lscale buffer mishandled by mfi_ggevx")

    ! mfi: condition numbers only (LAPACK computes the vectors internally)
    A_in = A
    B_in = B
    RCONDE = -1.0_wp
    RCONDV = -1.0_wp
    call mfi_ggevx(A_in, B_in, ALPHAR, ALPHAI, BETA, rconde=RCONDE, rcondv=RCONDV, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(RCONDE - RCONDE_rf) <= 10*tol*abs(RCONDE_rf)) .and. &
        all(abs(RCONDV - RCONDV_rf) <= 10*tol*abs(RCONDV_rf)), &
        "different condition numbers for mfi_ggevx without vectors")

    ! mfi: eigenvalues only (defaults)
    A_in = A
    B_in = B
    call mfi_ggevx(A_in, B_in, ALPHAR, ALPHAI, BETA, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ALPHAR - ALPHAR_rf) <= tol * max(1.0_wp, maxval(abs(ALPHAR_rf)))) .and. &
        all(abs(ALPHAI - ALPHAI_rf) <= tol * max(1.0_wp, maxval(abs(ALPHAI_rf)))) .and. &
        all(abs(BETA - BETA_rf) <= tol * max(1.0_wp, maxval(abs(BETA_rf)))), &
        "different eigenvalues for mfi_ggevx (defaults)")

    ! mfi: sense = 'N' does not compute the condition numbers (they are zeroed)
    A_in = A
    B_in = B
    RCONDE = -1.0_wp
    RCONDV = -1.0_wp
    call mfi_ggevx(A_in, B_in, ALPHAR, ALPHAI, BETA, sense='N', rconde=RCONDE, rcondv=RCONDV, info=info_mfi)
    call assert(info_mfi == 0 .and. all(RCONDE == 0.0_wp) .and. all(RCONDV == 0.0_wp), &
        "condition numbers not zeroed for mfi_ggevx with sense = 'N'")

    ! mfi: sense = 'E' (eigenvalue condition numbers; rcondv is zeroed)
    A_in = A
    B_in = B
    RCONDE = -1.0_wp
    RCONDV = -1.0_wp
    call mfi_ggevx(A_in, B_in, ALPHAR, ALPHAI, BETA, sense='E', rconde=RCONDE, rcondv=RCONDV, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(RCONDE - RCONDE_rf) <= 10*tol*abs(RCONDE_rf)) .and. &
        all(RCONDV == 0.0_wp), &
        "different eigenvalue condition numbers for mfi_ggevx (sense = 'E')")

    ! mfi: sense = 'V' (eigenvector condition numbers; rconde is zeroed)
    A_in = A
    B_in = B
    RCONDE = -1.0_wp
    RCONDV = -1.0_wp
    call mfi_ggevx(A_in, B_in, ALPHAR, ALPHAI, BETA, sense='V', rconde=RCONDE, rcondv=RCONDV, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(RCONDV - RCONDV_rf) <= 10*tol*abs(RCONDV_rf)) .and. &
        all(RCONDE == 0.0_wp), &
        "different eigenvector condition numbers for mfi_ggevx (sense = 'V')")

    ! Reference without balancing, eigenvalues only
    A_in = A
    B_in = B
    call dggevx('N', 'N', 'N', 'N', N, A_in, N, B_in, N, ALPHAR_rf, ALPHAI_rf, BETA_rf, &
                 VL_rf, N, VR_rf, N, ILO_rf, IHI_rf, LSCALE_rf, RSCALE_rf, ABNRM_rf, &
                 BBNRM_rf, RCONDE_rf, RCONDV_rf, work, lwork, iwork, BWORK, info)
    call assert(info == 0, "f77 dggevx failed (balanc = 'N')")
    A_in = A
    B_in = B
    call mfi_ggevx(A_in, B_in, ALPHAR, ALPHAI, BETA, abnrm=ABNRM, bbnrm=BBNRM, balanc='N', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(ALPHAR - ALPHAR_rf) <= tol * max(1.0_wp, maxval(abs(ALPHAR_rf)))) .and. &
        all(abs(ALPHAI - ALPHAI_rf) <= tol * max(1.0_wp, maxval(abs(ALPHAI_rf)))) .and. &
        all(abs(BETA - BETA_rf) <= tol * max(1.0_wp, maxval(abs(BETA_rf)))) .and. &
        abs(ABNRM - ABNRM_rf) <= tol * max(1.0_wp, abs(ABNRM_rf)) .and. &
        abs(BBNRM - BBNRM_rf) <= tol * max(1.0_wp, abs(BBNRM_rf)), &
        "different results for mfi_ggevx (balanc = 'N')")

    ! Error paths
    A_in = A
    B_in = B
    call mfi_ggevx(A_in, B_in(1:N-1,:), ALPHAR, ALPHAI, BETA, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(A_in == A) .and. all(B_in == B), &
        "short b not rejected by mfi_ggevx or matrices modified")

    call mfi_ggevx(A_in(1:N-1,:), B_in, ALPHAR, ALPHAI, BETA, info=info_mfi)
    call assert(info_mfi == -1001, "short a not rejected by mfi_ggevx")

    call mfi_ggevx(A_in, B_in, ALPHAR, ALPHAI, BETA, lscale=LSCALE(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short lscale not rejected by mfi_ggevx")

    call mfi_ggevx(A_in, B_in, ALPHAR, ALPHAI, BETA, rconde=RCONDE(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short rconde not rejected by mfi_ggevx")

    call mfi_ggevx(A_in, B_in, ALPHAR, ALPHAI, BETA, vl=VL(1:N-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short vl not rejected by mfi_ggevx")

    call mfi_ggevx(A_in, B_in, ALPHAR(1:N-1), ALPHAI, BETA, info=info_mfi)
    call assert(info_mfi == -1001, "short eigenvalue array not rejected by mfi_ggevx")

    call mfi_ggevx(A_in, B_in, ALPHAR, ALPHAI, BETA, rscale=RSCALE(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short rscale not rejected by mfi_ggevx")

    call mfi_ggevx(A_in, B_in, ALPHAR, ALPHAI, BETA, vr=VR(1:N-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short vr not rejected by mfi_ggevx")

    call mfi_ggevx(A_in, B_in, ALPHAR, ALPHAI, BETA, rcondv=RCONDV(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short rcondv not rejected by mfi_ggevx")

    call mfi_ggevx(A(1:0,1:0), B(1:0,1:0), ALPHAR(1:0), ALPHAI(1:0), BETA(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_ggevx")

    deallocate(work)
    deallocate(iwork)

    call mfi_force_cpu()
end subroutine
subroutine test_cggevx_gpu
    use f77_lapack, only: cggevx, f77_ggevx
    use mfi_blas
    use mfi_lapack, only: mfi_ggevx, mfi_cggevx

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    complex(REAL32) :: A(N,N), A_in(N,N), B(N,N), B_in(N,N)
    complex(REAL32) :: VL(N,N), VL_rf(N,N), VR(N,N), VR_rf(N,N)
    complex(REAL32) :: ALPHA(N), ALPHA_rf(N), BETA(N), BETA_rf(N)
    real(REAL32) :: LSCALE(N), LSCALE_rf(N), RSCALE(N), RSCALE_rf(N)
    real(REAL32) :: RCONDE(N), RCONDE_rf(N), RCONDV(N), RCONDV_rf(N)
    real(REAL32) :: ABNRM, ABNRM_rf, BBNRM, BBNRM_rf, tol
    real(REAL32) :: LSCALE_big(N+1)
    integer :: ILO, ILO_rf, IHI, IHI_rf
    logical :: BWORK(N)
    complex(REAL32), allocatable :: work(:)
    integer, allocatable :: iwork(:)
    real(REAL32), allocatable :: rwork(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    A(1,1) = 3.0_wp
    A(1,2) = 1.0_wp
    A(1,3) = 0.25_wp
    A(2,1) = -1.0_wp
    A(2,2) = 1.0_wp
    A(2,3) = 0.5_wp
    A(3,3) = 2.0_wp
    A(3,4) = 0.75_wp
    A(4,1) = 0.5_wp
    A(4,4) = -1.5_wp
    B = 0.0_wp
    B(1,1) = 1.0_wp
    B(1,2) = 0.1_wp
    B(2,2) = 2.0_wp
    B(2,3) = 0.2_wp
    B(3,3) = 1.5_wp
    B(3,4) = 0.3_wp
    B(4,1) = 0.1_wp
    B(4,4) = 0.5_wp
    A(1,2) = cmplx(1.0_wp, 0.25_wp, wp)
    A(3,2) = cmplx(-0.5_wp, 0.5_wp, wp)
    B(2,1) = cmplx(0.0_wp, 0.1_wp, wp)

    ! Reference: balanc = 'B', both eigenvectors, condition numbers
    A_in = A
    B_in = B
    allocate(work(1))
    allocate(rwork(6*N))
    allocate(iwork(N+2))
    lwork = -1
    call cggevx('B', 'V', 'V', 'B', N, A_in, N, B_in, N, ALPHA_rf, BETA_rf, VL_rf, N, &
                 VR_rf, N, ILO_rf, IHI_rf, LSCALE_rf, RSCALE_rf, ABNRM_rf, BBNRM_rf, &
                 RCONDE_rf, RCONDV_rf, work, lwork, rwork, iwork, BWORK, info)
    call assert(info == 0, "workspace query failed for cggevx")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    B_in = B
    call cggevx('B', 'V', 'V', 'B', N, A_in, N, B_in, N, ALPHA_rf, BETA_rf, VL_rf, N, &
                 VR_rf, N, ILO_rf, IHI_rf, LSCALE_rf, RSCALE_rf, ABNRM_rf, BBNRM_rf, &
                 RCONDE_rf, RCONDV_rf, work, lwork, rwork, iwork, BWORK, info)
    info_rf = info
    call assert(info_rf == 0, "f77 cggevx failed")

    ! mfi: all outputs (sense defaults to 'B')
    A_in = A
    B_in = B
    VL = 0.0_wp
    VR = 0.0_wp
    LSCALE = 0.0_wp
    RSCALE = 0.0_wp
    RCONDE = 0.0_wp
    RCONDV = 0.0_wp
    ABNRM = 0.0_wp
    BBNRM = 0.0_wp
    ILO = 0
    IHI = 0
    ALPHA = 0.0_wp
    BETA = 0.0_wp
    call mfi_ggevx(A_in, B_in, ALPHA, BETA, vl=VL, vr=VR, lscale=LSCALE, rscale=RSCALE, &
                abnrm=ABNRM, bbnrm=BBNRM, rconde=RCONDE, rcondv=RCONDV, ilo=ILO, ihi=IHI, &
                info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ALPHA - ALPHA_rf) <= tol * max(1.0_wp, maxval(abs(ALPHA_rf)))) .and. &
        all(abs(BETA - BETA_rf) <= tol * max(1.0_wp, maxval(abs(BETA_rf)))) .and. &
        all(abs(abs(VL) - abs(VL_rf)) <= tol * max(1.0_wp, maxval(abs(VL_rf)))) .and. &
        all(abs(abs(VR) - abs(VR_rf)) <= tol * max(1.0_wp, maxval(abs(VR_rf)))) .and. &
        all(abs(LSCALE - LSCALE_rf) <= tol * max(1.0_wp, maxval(abs(LSCALE_rf)))) .and. &
        all(abs(RSCALE - RSCALE_rf) <= tol * max(1.0_wp, maxval(abs(RSCALE_rf)))) .and. &
        abs(ABNRM - ABNRM_rf) <= tol * max(1.0_wp, abs(ABNRM_rf)) .and. &
        abs(BBNRM - BBNRM_rf) <= tol * max(1.0_wp, abs(BBNRM_rf)) .and. &
        ILO == ILO_rf .and. IHI == IHI_rf .and. &
        all(abs(RCONDE - RCONDE_rf) <= 10*tol*abs(RCONDE_rf)) .and. &
        all(abs(RCONDV - RCONDV_rf) <= 10*tol*abs(RCONDV_rf)), &
        "different results for mfi_ggevx (full)")

    ! larger output buffers are accepted; only their first n entries are set
    A_in = A
    B_in = B
    LSCALE_big = -1.0_wp
    call mfi_ggevx(A_in, B_in, ALPHA, BETA, lscale=LSCALE_big, info=info_mfi)
    call assert(info_mfi == 0 .and. all(LSCALE_big(1:N) == LSCALE_rf) .and. &
        LSCALE_big(N+1) == -1.0_wp, "larger lscale buffer mishandled by mfi_ggevx")

    ! mfi: condition numbers only (LAPACK computes the vectors internally)
    A_in = A
    B_in = B
    RCONDE = -1.0_wp
    RCONDV = -1.0_wp
    call mfi_ggevx(A_in, B_in, ALPHA, BETA, rconde=RCONDE, rcondv=RCONDV, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(RCONDE - RCONDE_rf) <= 10*tol*abs(RCONDE_rf)) .and. &
        all(abs(RCONDV - RCONDV_rf) <= 10*tol*abs(RCONDV_rf)), &
        "different condition numbers for mfi_ggevx without vectors")

    ! mfi: eigenvalues only (defaults)
    A_in = A
    B_in = B
    call mfi_ggevx(A_in, B_in, ALPHA, BETA, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ALPHA - ALPHA_rf) <= tol * max(1.0_wp, maxval(abs(ALPHA_rf)))) .and. &
        all(abs(BETA - BETA_rf) <= tol * max(1.0_wp, maxval(abs(BETA_rf)))), &
        "different eigenvalues for mfi_ggevx (defaults)")

    ! mfi: sense = 'N' does not compute the condition numbers (they are zeroed)
    A_in = A
    B_in = B
    RCONDE = -1.0_wp
    RCONDV = -1.0_wp
    call mfi_ggevx(A_in, B_in, ALPHA, BETA, sense='N', rconde=RCONDE, rcondv=RCONDV, info=info_mfi)
    call assert(info_mfi == 0 .and. all(RCONDE == 0.0_wp) .and. all(RCONDV == 0.0_wp), &
        "condition numbers not zeroed for mfi_ggevx with sense = 'N'")

    ! mfi: sense = 'E' (eigenvalue condition numbers; rcondv is zeroed)
    A_in = A
    B_in = B
    RCONDE = -1.0_wp
    RCONDV = -1.0_wp
    call mfi_ggevx(A_in, B_in, ALPHA, BETA, sense='E', rconde=RCONDE, rcondv=RCONDV, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(RCONDE - RCONDE_rf) <= 10*tol*abs(RCONDE_rf)) .and. &
        all(RCONDV == 0.0_wp), &
        "different eigenvalue condition numbers for mfi_ggevx (sense = 'E')")

    ! mfi: sense = 'V' (eigenvector condition numbers; rconde is zeroed)
    A_in = A
    B_in = B
    RCONDE = -1.0_wp
    RCONDV = -1.0_wp
    call mfi_ggevx(A_in, B_in, ALPHA, BETA, sense='V', rconde=RCONDE, rcondv=RCONDV, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(RCONDV - RCONDV_rf) <= 10*tol*abs(RCONDV_rf)) .and. &
        all(RCONDE == 0.0_wp), &
        "different eigenvector condition numbers for mfi_ggevx (sense = 'V')")

    ! Reference without balancing, eigenvalues only
    A_in = A
    B_in = B
    call cggevx('N', 'N', 'N', 'N', N, A_in, N, B_in, N, ALPHA_rf, BETA_rf, VL_rf, N, &
                 VR_rf, N, ILO_rf, IHI_rf, LSCALE_rf, RSCALE_rf, ABNRM_rf, BBNRM_rf, &
                 RCONDE_rf, RCONDV_rf, work, lwork, rwork, iwork, BWORK, info)
    call assert(info == 0, "f77 cggevx failed (balanc = 'N')")
    A_in = A
    B_in = B
    call mfi_ggevx(A_in, B_in, ALPHA, BETA, abnrm=ABNRM, bbnrm=BBNRM, balanc='N', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(ALPHA - ALPHA_rf) <= tol * max(1.0_wp, maxval(abs(ALPHA_rf)))) .and. &
        all(abs(BETA - BETA_rf) <= tol * max(1.0_wp, maxval(abs(BETA_rf)))) .and. &
        abs(ABNRM - ABNRM_rf) <= tol * max(1.0_wp, abs(ABNRM_rf)) .and. &
        abs(BBNRM - BBNRM_rf) <= tol * max(1.0_wp, abs(BBNRM_rf)), &
        "different results for mfi_ggevx (balanc = 'N')")

    ! Error paths
    A_in = A
    B_in = B
    call mfi_ggevx(A_in, B_in(1:N-1,:), ALPHA, BETA, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(A_in == A) .and. all(B_in == B), &
        "short b not rejected by mfi_ggevx or matrices modified")

    call mfi_ggevx(A_in(1:N-1,:), B_in, ALPHA, BETA, info=info_mfi)
    call assert(info_mfi == -1001, "short a not rejected by mfi_ggevx")

    call mfi_ggevx(A_in, B_in, ALPHA, BETA, lscale=LSCALE(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short lscale not rejected by mfi_ggevx")

    call mfi_ggevx(A_in, B_in, ALPHA, BETA, rconde=RCONDE(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short rconde not rejected by mfi_ggevx")

    call mfi_ggevx(A_in, B_in, ALPHA, BETA, vl=VL(1:N-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short vl not rejected by mfi_ggevx")

    call mfi_ggevx(A_in, B_in, ALPHA(1:N-1), BETA, info=info_mfi)
    call assert(info_mfi == -1001, "short eigenvalue array not rejected by mfi_ggevx")

    call mfi_ggevx(A_in, B_in, ALPHA, BETA, rscale=RSCALE(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short rscale not rejected by mfi_ggevx")

    call mfi_ggevx(A_in, B_in, ALPHA, BETA, vr=VR(1:N-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short vr not rejected by mfi_ggevx")

    call mfi_ggevx(A_in, B_in, ALPHA, BETA, rcondv=RCONDV(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short rcondv not rejected by mfi_ggevx")

    call mfi_ggevx(A(1:0,1:0), B(1:0,1:0), ALPHA(1:0), BETA(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_ggevx")

    deallocate(work)
    deallocate(iwork)
    deallocate(rwork)

    call mfi_force_cpu()
end subroutine
subroutine test_zggevx_gpu
    use f77_lapack, only: zggevx, f77_ggevx
    use mfi_blas
    use mfi_lapack, only: mfi_ggevx, mfi_zggevx

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    complex(REAL64) :: A(N,N), A_in(N,N), B(N,N), B_in(N,N)
    complex(REAL64) :: VL(N,N), VL_rf(N,N), VR(N,N), VR_rf(N,N)
    complex(REAL64) :: ALPHA(N), ALPHA_rf(N), BETA(N), BETA_rf(N)
    real(REAL64) :: LSCALE(N), LSCALE_rf(N), RSCALE(N), RSCALE_rf(N)
    real(REAL64) :: RCONDE(N), RCONDE_rf(N), RCONDV(N), RCONDV_rf(N)
    real(REAL64) :: ABNRM, ABNRM_rf, BBNRM, BBNRM_rf, tol
    real(REAL64) :: LSCALE_big(N+1)
    integer :: ILO, ILO_rf, IHI, IHI_rf
    logical :: BWORK(N)
    complex(REAL64), allocatable :: work(:)
    integer, allocatable :: iwork(:)
    real(REAL64), allocatable :: rwork(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    A(1,1) = 3.0_wp
    A(1,2) = 1.0_wp
    A(1,3) = 0.25_wp
    A(2,1) = -1.0_wp
    A(2,2) = 1.0_wp
    A(2,3) = 0.5_wp
    A(3,3) = 2.0_wp
    A(3,4) = 0.75_wp
    A(4,1) = 0.5_wp
    A(4,4) = -1.5_wp
    B = 0.0_wp
    B(1,1) = 1.0_wp
    B(1,2) = 0.1_wp
    B(2,2) = 2.0_wp
    B(2,3) = 0.2_wp
    B(3,3) = 1.5_wp
    B(3,4) = 0.3_wp
    B(4,1) = 0.1_wp
    B(4,4) = 0.5_wp
    A(1,2) = cmplx(1.0_wp, 0.25_wp, wp)
    A(3,2) = cmplx(-0.5_wp, 0.5_wp, wp)
    B(2,1) = cmplx(0.0_wp, 0.1_wp, wp)

    ! Reference: balanc = 'B', both eigenvectors, condition numbers
    A_in = A
    B_in = B
    allocate(work(1))
    allocate(rwork(6*N))
    allocate(iwork(N+2))
    lwork = -1
    call zggevx('B', 'V', 'V', 'B', N, A_in, N, B_in, N, ALPHA_rf, BETA_rf, VL_rf, N, &
                 VR_rf, N, ILO_rf, IHI_rf, LSCALE_rf, RSCALE_rf, ABNRM_rf, BBNRM_rf, &
                 RCONDE_rf, RCONDV_rf, work, lwork, rwork, iwork, BWORK, info)
    call assert(info == 0, "workspace query failed for zggevx")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    B_in = B
    call zggevx('B', 'V', 'V', 'B', N, A_in, N, B_in, N, ALPHA_rf, BETA_rf, VL_rf, N, &
                 VR_rf, N, ILO_rf, IHI_rf, LSCALE_rf, RSCALE_rf, ABNRM_rf, BBNRM_rf, &
                 RCONDE_rf, RCONDV_rf, work, lwork, rwork, iwork, BWORK, info)
    info_rf = info
    call assert(info_rf == 0, "f77 zggevx failed")

    ! mfi: all outputs (sense defaults to 'B')
    A_in = A
    B_in = B
    VL = 0.0_wp
    VR = 0.0_wp
    LSCALE = 0.0_wp
    RSCALE = 0.0_wp
    RCONDE = 0.0_wp
    RCONDV = 0.0_wp
    ABNRM = 0.0_wp
    BBNRM = 0.0_wp
    ILO = 0
    IHI = 0
    ALPHA = 0.0_wp
    BETA = 0.0_wp
    call mfi_ggevx(A_in, B_in, ALPHA, BETA, vl=VL, vr=VR, lscale=LSCALE, rscale=RSCALE, &
                abnrm=ABNRM, bbnrm=BBNRM, rconde=RCONDE, rcondv=RCONDV, ilo=ILO, ihi=IHI, &
                info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ALPHA - ALPHA_rf) <= tol * max(1.0_wp, maxval(abs(ALPHA_rf)))) .and. &
        all(abs(BETA - BETA_rf) <= tol * max(1.0_wp, maxval(abs(BETA_rf)))) .and. &
        all(abs(abs(VL) - abs(VL_rf)) <= tol * max(1.0_wp, maxval(abs(VL_rf)))) .and. &
        all(abs(abs(VR) - abs(VR_rf)) <= tol * max(1.0_wp, maxval(abs(VR_rf)))) .and. &
        all(abs(LSCALE - LSCALE_rf) <= tol * max(1.0_wp, maxval(abs(LSCALE_rf)))) .and. &
        all(abs(RSCALE - RSCALE_rf) <= tol * max(1.0_wp, maxval(abs(RSCALE_rf)))) .and. &
        abs(ABNRM - ABNRM_rf) <= tol * max(1.0_wp, abs(ABNRM_rf)) .and. &
        abs(BBNRM - BBNRM_rf) <= tol * max(1.0_wp, abs(BBNRM_rf)) .and. &
        ILO == ILO_rf .and. IHI == IHI_rf .and. &
        all(abs(RCONDE - RCONDE_rf) <= 10*tol*abs(RCONDE_rf)) .and. &
        all(abs(RCONDV - RCONDV_rf) <= 10*tol*abs(RCONDV_rf)), &
        "different results for mfi_ggevx (full)")

    ! larger output buffers are accepted; only their first n entries are set
    A_in = A
    B_in = B
    LSCALE_big = -1.0_wp
    call mfi_ggevx(A_in, B_in, ALPHA, BETA, lscale=LSCALE_big, info=info_mfi)
    call assert(info_mfi == 0 .and. all(LSCALE_big(1:N) == LSCALE_rf) .and. &
        LSCALE_big(N+1) == -1.0_wp, "larger lscale buffer mishandled by mfi_ggevx")

    ! mfi: condition numbers only (LAPACK computes the vectors internally)
    A_in = A
    B_in = B
    RCONDE = -1.0_wp
    RCONDV = -1.0_wp
    call mfi_ggevx(A_in, B_in, ALPHA, BETA, rconde=RCONDE, rcondv=RCONDV, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(RCONDE - RCONDE_rf) <= 10*tol*abs(RCONDE_rf)) .and. &
        all(abs(RCONDV - RCONDV_rf) <= 10*tol*abs(RCONDV_rf)), &
        "different condition numbers for mfi_ggevx without vectors")

    ! mfi: eigenvalues only (defaults)
    A_in = A
    B_in = B
    call mfi_ggevx(A_in, B_in, ALPHA, BETA, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(ALPHA - ALPHA_rf) <= tol * max(1.0_wp, maxval(abs(ALPHA_rf)))) .and. &
        all(abs(BETA - BETA_rf) <= tol * max(1.0_wp, maxval(abs(BETA_rf)))), &
        "different eigenvalues for mfi_ggevx (defaults)")

    ! mfi: sense = 'N' does not compute the condition numbers (they are zeroed)
    A_in = A
    B_in = B
    RCONDE = -1.0_wp
    RCONDV = -1.0_wp
    call mfi_ggevx(A_in, B_in, ALPHA, BETA, sense='N', rconde=RCONDE, rcondv=RCONDV, info=info_mfi)
    call assert(info_mfi == 0 .and. all(RCONDE == 0.0_wp) .and. all(RCONDV == 0.0_wp), &
        "condition numbers not zeroed for mfi_ggevx with sense = 'N'")

    ! mfi: sense = 'E' (eigenvalue condition numbers; rcondv is zeroed)
    A_in = A
    B_in = B
    RCONDE = -1.0_wp
    RCONDV = -1.0_wp
    call mfi_ggevx(A_in, B_in, ALPHA, BETA, sense='E', rconde=RCONDE, rcondv=RCONDV, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(RCONDE - RCONDE_rf) <= 10*tol*abs(RCONDE_rf)) .and. &
        all(RCONDV == 0.0_wp), &
        "different eigenvalue condition numbers for mfi_ggevx (sense = 'E')")

    ! mfi: sense = 'V' (eigenvector condition numbers; rconde is zeroed)
    A_in = A
    B_in = B
    RCONDE = -1.0_wp
    RCONDV = -1.0_wp
    call mfi_ggevx(A_in, B_in, ALPHA, BETA, sense='V', rconde=RCONDE, rcondv=RCONDV, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(RCONDV - RCONDV_rf) <= 10*tol*abs(RCONDV_rf)) .and. &
        all(RCONDE == 0.0_wp), &
        "different eigenvector condition numbers for mfi_ggevx (sense = 'V')")

    ! Reference without balancing, eigenvalues only
    A_in = A
    B_in = B
    call zggevx('N', 'N', 'N', 'N', N, A_in, N, B_in, N, ALPHA_rf, BETA_rf, VL_rf, N, &
                 VR_rf, N, ILO_rf, IHI_rf, LSCALE_rf, RSCALE_rf, ABNRM_rf, BBNRM_rf, &
                 RCONDE_rf, RCONDV_rf, work, lwork, rwork, iwork, BWORK, info)
    call assert(info == 0, "f77 zggevx failed (balanc = 'N')")
    A_in = A
    B_in = B
    call mfi_ggevx(A_in, B_in, ALPHA, BETA, abnrm=ABNRM, bbnrm=BBNRM, balanc='N', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(ALPHA - ALPHA_rf) <= tol * max(1.0_wp, maxval(abs(ALPHA_rf)))) .and. &
        all(abs(BETA - BETA_rf) <= tol * max(1.0_wp, maxval(abs(BETA_rf)))) .and. &
        abs(ABNRM - ABNRM_rf) <= tol * max(1.0_wp, abs(ABNRM_rf)) .and. &
        abs(BBNRM - BBNRM_rf) <= tol * max(1.0_wp, abs(BBNRM_rf)), &
        "different results for mfi_ggevx (balanc = 'N')")

    ! Error paths
    A_in = A
    B_in = B
    call mfi_ggevx(A_in, B_in(1:N-1,:), ALPHA, BETA, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(A_in == A) .and. all(B_in == B), &
        "short b not rejected by mfi_ggevx or matrices modified")

    call mfi_ggevx(A_in(1:N-1,:), B_in, ALPHA, BETA, info=info_mfi)
    call assert(info_mfi == -1001, "short a not rejected by mfi_ggevx")

    call mfi_ggevx(A_in, B_in, ALPHA, BETA, lscale=LSCALE(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short lscale not rejected by mfi_ggevx")

    call mfi_ggevx(A_in, B_in, ALPHA, BETA, rconde=RCONDE(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short rconde not rejected by mfi_ggevx")

    call mfi_ggevx(A_in, B_in, ALPHA, BETA, vl=VL(1:N-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short vl not rejected by mfi_ggevx")

    call mfi_ggevx(A_in, B_in, ALPHA(1:N-1), BETA, info=info_mfi)
    call assert(info_mfi == -1001, "short eigenvalue array not rejected by mfi_ggevx")

    call mfi_ggevx(A_in, B_in, ALPHA, BETA, rscale=RSCALE(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short rscale not rejected by mfi_ggevx")

    call mfi_ggevx(A_in, B_in, ALPHA, BETA, vr=VR(1:N-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short vr not rejected by mfi_ggevx")

    call mfi_ggevx(A_in, B_in, ALPHA, BETA, rcondv=RCONDV(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short rcondv not rejected by mfi_ggevx")

    call mfi_ggevx(A(1:0,1:0), B(1:0,1:0), ALPHA(1:0), BETA(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_ggevx")

    deallocate(work)
    deallocate(iwork)
    deallocate(rwork)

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


