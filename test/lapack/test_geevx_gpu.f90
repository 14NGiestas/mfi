  program test_geevx_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sgeevx, dgeevx, cgeevx, zgeevx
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
 call test_sgeevx_gpu 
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
        "testing [31ms[0m mfi_geevx ([32mGPU[0m) against [31msgeevx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dgeevx_gpu 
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
        "testing [32md[0m mfi_geevx ([32mGPU[0m) against [32mdgeevx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cgeevx_gpu 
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
        "testing [34mc[0m mfi_geevx ([32mGPU[0m) against [34mcgeevx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zgeevx_gpu 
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
        "testing [33mz[0m mfi_geevx ([32mGPU[0m) against [33mzgeevx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sgeevx_gpu
    use f77_lapack, only: sgeevx, f77_geevx
    use mfi_blas
    use mfi_lapack, only: mfi_geevx, mfi_sgeevx

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    real(REAL32) :: A(N,N), A_in(N,N)
    real(REAL32) :: VL(N,N), VL_rf(N,N), VR(N,N), VR_rf(N,N)
    real(REAL32) :: WR(N), WR_rf(N), WI(N), WI_rf(N)
    real(REAL32) :: SCALE(N), SCALE_rf(N), RCONDE(N), RCONDE_rf(N), RCONDV(N), RCONDV_rf(N)
    real(REAL32) :: SCALE_big(N+1)
    real(REAL32) :: ABNRM, ABNRM_rf, tol
    integer :: ILO, ILO_rf, IHI, IHI_rf
    real(REAL32), allocatable :: work(:)
    integer, allocatable :: iwork(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    A(1,1) = 3.0_wp
    A(1,2) = 1.0_wp
    A(2,1) = -1.0_wp
    A(2,2) = 1.0_wp
    A(3,3) = 2.0_wp
    A(4,4) = -1.5_wp
    A(1,4) = 0.25_wp
    A(4,1) = -0.75_wp
    A(3,4) = 0.75_wp
    A(2,3) = 0.5_wp
    A(3,2) = -0.5_wp

    ! Reference: balanc = 'B', both eigenvectors, condition numbers
    A_in = A
    allocate(iwork(2*N-2))
    allocate(work(1))
    lwork = -1
    call sgeevx('B', 'V', 'V', 'B', N, A_in, N, WR_rf, WI_rf, VL_rf, N, VR_rf, N, ILO_rf, IHI_rf, &
                 SCALE_rf, ABNRM_rf, RCONDE_rf, RCONDV_rf, work, lwork, iwork, info)
    call assert(info == 0, "workspace query failed for sgeevx")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    call sgeevx('B', 'V', 'V', 'B', N, A_in, N, WR_rf, WI_rf, VL_rf, N, VR_rf, N, ILO_rf, IHI_rf, &
                 SCALE_rf, ABNRM_rf, RCONDE_rf, RCONDV_rf, work, lwork, iwork, info)
    info_rf = info
    call assert(info_rf == 0, "f77 sgeevx failed")

    ! mfi: all outputs (sense defaults to 'B')
    A_in = A
    VL = 0.0_wp
    VR = 0.0_wp
    SCALE = 0.0_wp
    RCONDE = 0.0_wp
    RCONDV = 0.0_wp
    ABNRM = 0.0_wp
    ILO = 0
    IHI = 0
    WR = 0.0_wp
    WI = 0.0_wp
    call mfi_geevx(A_in, WR, WI, vl=VL, vr=VR, scale=SCALE, abnrm=ABNRM, rconde=RCONDE, &
                rcondv=RCONDV, ilo=ILO, ihi=IHI, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(WR - WR_rf) <= tol * max(1.0_wp, maxval(abs(WR_rf)))) .and. &
        all(abs(WI - WI_rf) <= tol * max(1.0_wp, maxval(abs(WI_rf)))) .and. &
        all(abs(abs(VL) - abs(VL_rf)) <= tol * max(1.0_wp, maxval(abs(VL_rf)))) .and. &
        all(abs(abs(VR) - abs(VR_rf)) <= tol * max(1.0_wp, maxval(abs(VR_rf)))) .and. &
        all(abs(SCALE - SCALE_rf) <= tol * max(1.0_wp, maxval(abs(SCALE_rf)))) .and. &
        abs(ABNRM - ABNRM_rf) <= tol * max(1.0_wp, abs(ABNRM_rf)) .and. &
        ILO == ILO_rf .and. IHI == IHI_rf .and. &
        all(abs(RCONDE - RCONDE_rf) <= 10*tol*abs(RCONDE_rf)) .and. &
        all(abs(RCONDV - RCONDV_rf) <= 10*tol*abs(RCONDV_rf)), &
        "different results for mfi_geevx (full)")

    ! larger output buffers are accepted; only their first n entries are set
    A_in = A
    SCALE_big = -1.0_wp
    call mfi_geevx(A_in, WR, WI, scale=SCALE_big, info=info_mfi)
    call assert(info_mfi == 0 .and. all(SCALE_big(1:N) == SCALE_rf) .and. SCALE_big(N+1) == -1.0_wp, &
        "larger scale buffer mishandled by mfi_geevx")

    ! mfi: condition numbers only (vectors computed internally)
    A_in = A
    RCONDE = -1.0_wp
    RCONDV = -1.0_wp
    WR = 0.0_wp
    WI = 0.0_wp
    call mfi_geevx(A_in, WR, WI, rconde=RCONDE, rcondv=RCONDV, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(RCONDE - RCONDE_rf) <= 10*tol*abs(RCONDE_rf)) .and. &
        all(abs(RCONDV - RCONDV_rf) <= 10*tol*abs(RCONDV_rf)), &
        "different condition numbers for mfi_geevx without vectors")

    ! mfi: eigenvalues only (defaults)
    A_in = A
    WR = 0.0_wp
    WI = 0.0_wp
    call mfi_geevx(A_in, WR, WI, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(WR - WR_rf) <= tol * max(1.0_wp, maxval(abs(WR_rf)))) .and. &
        all(abs(WI - WI_rf) <= tol * max(1.0_wp, maxval(abs(WI_rf)))), &
        "different eigenvalues for mfi_geevx (defaults)")

    ! mfi: sense = 'N' does not compute the condition numbers (they are zeroed)
    A_in = A
    RCONDE = -1.0_wp
    call mfi_geevx(A_in, WR, WI, sense='N', rconde=RCONDE, info=info_mfi)
    call assert(info_mfi == 0 .and. all(RCONDE == 0.0_wp), &
        "rconde not zeroed for mfi_geevx with sense = 'N'")

    A_in = A
    RCONDV = -1.0_wp
    call mfi_geevx(A_in, WR, WI, sense='N', rcondv=RCONDV, info=info_mfi)
    call assert(info_mfi == 0 .and. all(RCONDV == 0.0_wp), &
        "rcondv not zeroed for mfi_geevx with sense = 'N'")

    ! mfi: sense = 'E' (eigenvalue condition numbers only)
    A_in = A
    RCONDE = -1.0_wp
    call mfi_geevx(A_in, WR, WI, rconde=RCONDE, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(RCONDE - RCONDE_rf) <= 10*tol*abs(RCONDE_rf)), &
        "different eigenvalue condition numbers for mfi_geevx (sense = 'E')")

    ! mfi: sense = 'V' (eigenvector condition numbers only, no eigenvectors)
    A_in = A
    RCONDV = -1.0_wp
    call mfi_geevx(A_in, WR, WI, rcondv=RCONDV, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(RCONDV - RCONDV_rf) <= 10*tol*abs(RCONDV_rf)), &
        "different eigenvector condition numbers for mfi_geevx (sense = 'V')")

    ! Reference without balancing, eigenvalues only
    A_in = A
    call sgeevx('N', 'N', 'N', 'N', N, A_in, N, WR_rf, WI_rf, VL_rf, N, VR_rf, N, ILO_rf, IHI_rf, &
                 SCALE_rf, ABNRM_rf, RCONDE_rf, RCONDV_rf, work, lwork, iwork, info)
    call assert(info == 0, "f77 sgeevx failed (balanc = 'N')")
    A_in = A
    WR = 0.0_wp
    WI = 0.0_wp
    call mfi_geevx(A_in, WR, WI, abnrm=ABNRM, balanc='N', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(WR - WR_rf) <= tol * max(1.0_wp, maxval(abs(WR_rf)))) .and. &
        all(abs(WI - WI_rf) <= tol * max(1.0_wp, maxval(abs(WI_rf)))) .and. &
        abs(ABNRM - ABNRM_rf) <= tol * max(1.0_wp, abs(ABNRM_rf)), &
        "different results for mfi_geevx (balanc = 'N')")

    ! Error paths
    A_in = A
    call mfi_geevx(A_in(1:N-1,:), WR, WI, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(A_in == A), &
        "short a not rejected by mfi_geevx or a modified")

    call mfi_geevx(A_in, WR, WI, vr=VR(1:N-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short vr not rejected by mfi_geevx")

    call mfi_geevx(A_in, WR, WI, rcondv=RCONDV(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short rcondv not rejected by mfi_geevx")

    call mfi_geevx(A_in, WR(1:N-1), WI, info=info_mfi)
    call assert(info_mfi == -1001, "short eigenvalue array not rejected by mfi_geevx")

    call mfi_geevx(A_in, WR, WI, scale=SCALE(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short scale not rejected by mfi_geevx")

    call mfi_geevx(A_in, WR, WI, rconde=RCONDE(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short rconde not rejected by mfi_geevx")

    call mfi_geevx(A_in, WR, WI, vl=VL(1:N-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short vl not rejected by mfi_geevx")

    call mfi_geevx(A(1:0,1:0), WR(1:0), WI(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_geevx")

    deallocate(work)
    deallocate(iwork)

    call mfi_force_cpu()
end subroutine
subroutine test_dgeevx_gpu
    use f77_lapack, only: dgeevx, f77_geevx
    use mfi_blas
    use mfi_lapack, only: mfi_geevx, mfi_dgeevx

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    real(REAL64) :: A(N,N), A_in(N,N)
    real(REAL64) :: VL(N,N), VL_rf(N,N), VR(N,N), VR_rf(N,N)
    real(REAL64) :: WR(N), WR_rf(N), WI(N), WI_rf(N)
    real(REAL64) :: SCALE(N), SCALE_rf(N), RCONDE(N), RCONDE_rf(N), RCONDV(N), RCONDV_rf(N)
    real(REAL64) :: SCALE_big(N+1)
    real(REAL64) :: ABNRM, ABNRM_rf, tol
    integer :: ILO, ILO_rf, IHI, IHI_rf
    real(REAL64), allocatable :: work(:)
    integer, allocatable :: iwork(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    A(1,1) = 3.0_wp
    A(1,2) = 1.0_wp
    A(2,1) = -1.0_wp
    A(2,2) = 1.0_wp
    A(3,3) = 2.0_wp
    A(4,4) = -1.5_wp
    A(1,4) = 0.25_wp
    A(4,1) = -0.75_wp
    A(3,4) = 0.75_wp
    A(2,3) = 0.5_wp
    A(3,2) = -0.5_wp

    ! Reference: balanc = 'B', both eigenvectors, condition numbers
    A_in = A
    allocate(iwork(2*N-2))
    allocate(work(1))
    lwork = -1
    call dgeevx('B', 'V', 'V', 'B', N, A_in, N, WR_rf, WI_rf, VL_rf, N, VR_rf, N, ILO_rf, IHI_rf, &
                 SCALE_rf, ABNRM_rf, RCONDE_rf, RCONDV_rf, work, lwork, iwork, info)
    call assert(info == 0, "workspace query failed for dgeevx")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    call dgeevx('B', 'V', 'V', 'B', N, A_in, N, WR_rf, WI_rf, VL_rf, N, VR_rf, N, ILO_rf, IHI_rf, &
                 SCALE_rf, ABNRM_rf, RCONDE_rf, RCONDV_rf, work, lwork, iwork, info)
    info_rf = info
    call assert(info_rf == 0, "f77 dgeevx failed")

    ! mfi: all outputs (sense defaults to 'B')
    A_in = A
    VL = 0.0_wp
    VR = 0.0_wp
    SCALE = 0.0_wp
    RCONDE = 0.0_wp
    RCONDV = 0.0_wp
    ABNRM = 0.0_wp
    ILO = 0
    IHI = 0
    WR = 0.0_wp
    WI = 0.0_wp
    call mfi_geevx(A_in, WR, WI, vl=VL, vr=VR, scale=SCALE, abnrm=ABNRM, rconde=RCONDE, &
                rcondv=RCONDV, ilo=ILO, ihi=IHI, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(WR - WR_rf) <= tol * max(1.0_wp, maxval(abs(WR_rf)))) .and. &
        all(abs(WI - WI_rf) <= tol * max(1.0_wp, maxval(abs(WI_rf)))) .and. &
        all(abs(abs(VL) - abs(VL_rf)) <= tol * max(1.0_wp, maxval(abs(VL_rf)))) .and. &
        all(abs(abs(VR) - abs(VR_rf)) <= tol * max(1.0_wp, maxval(abs(VR_rf)))) .and. &
        all(abs(SCALE - SCALE_rf) <= tol * max(1.0_wp, maxval(abs(SCALE_rf)))) .and. &
        abs(ABNRM - ABNRM_rf) <= tol * max(1.0_wp, abs(ABNRM_rf)) .and. &
        ILO == ILO_rf .and. IHI == IHI_rf .and. &
        all(abs(RCONDE - RCONDE_rf) <= 10*tol*abs(RCONDE_rf)) .and. &
        all(abs(RCONDV - RCONDV_rf) <= 10*tol*abs(RCONDV_rf)), &
        "different results for mfi_geevx (full)")

    ! larger output buffers are accepted; only their first n entries are set
    A_in = A
    SCALE_big = -1.0_wp
    call mfi_geevx(A_in, WR, WI, scale=SCALE_big, info=info_mfi)
    call assert(info_mfi == 0 .and. all(SCALE_big(1:N) == SCALE_rf) .and. SCALE_big(N+1) == -1.0_wp, &
        "larger scale buffer mishandled by mfi_geevx")

    ! mfi: condition numbers only (vectors computed internally)
    A_in = A
    RCONDE = -1.0_wp
    RCONDV = -1.0_wp
    WR = 0.0_wp
    WI = 0.0_wp
    call mfi_geevx(A_in, WR, WI, rconde=RCONDE, rcondv=RCONDV, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(RCONDE - RCONDE_rf) <= 10*tol*abs(RCONDE_rf)) .and. &
        all(abs(RCONDV - RCONDV_rf) <= 10*tol*abs(RCONDV_rf)), &
        "different condition numbers for mfi_geevx without vectors")

    ! mfi: eigenvalues only (defaults)
    A_in = A
    WR = 0.0_wp
    WI = 0.0_wp
    call mfi_geevx(A_in, WR, WI, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(WR - WR_rf) <= tol * max(1.0_wp, maxval(abs(WR_rf)))) .and. &
        all(abs(WI - WI_rf) <= tol * max(1.0_wp, maxval(abs(WI_rf)))), &
        "different eigenvalues for mfi_geevx (defaults)")

    ! mfi: sense = 'N' does not compute the condition numbers (they are zeroed)
    A_in = A
    RCONDE = -1.0_wp
    call mfi_geevx(A_in, WR, WI, sense='N', rconde=RCONDE, info=info_mfi)
    call assert(info_mfi == 0 .and. all(RCONDE == 0.0_wp), &
        "rconde not zeroed for mfi_geevx with sense = 'N'")

    A_in = A
    RCONDV = -1.0_wp
    call mfi_geevx(A_in, WR, WI, sense='N', rcondv=RCONDV, info=info_mfi)
    call assert(info_mfi == 0 .and. all(RCONDV == 0.0_wp), &
        "rcondv not zeroed for mfi_geevx with sense = 'N'")

    ! mfi: sense = 'E' (eigenvalue condition numbers only)
    A_in = A
    RCONDE = -1.0_wp
    call mfi_geevx(A_in, WR, WI, rconde=RCONDE, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(RCONDE - RCONDE_rf) <= 10*tol*abs(RCONDE_rf)), &
        "different eigenvalue condition numbers for mfi_geevx (sense = 'E')")

    ! mfi: sense = 'V' (eigenvector condition numbers only, no eigenvectors)
    A_in = A
    RCONDV = -1.0_wp
    call mfi_geevx(A_in, WR, WI, rcondv=RCONDV, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(RCONDV - RCONDV_rf) <= 10*tol*abs(RCONDV_rf)), &
        "different eigenvector condition numbers for mfi_geevx (sense = 'V')")

    ! Reference without balancing, eigenvalues only
    A_in = A
    call dgeevx('N', 'N', 'N', 'N', N, A_in, N, WR_rf, WI_rf, VL_rf, N, VR_rf, N, ILO_rf, IHI_rf, &
                 SCALE_rf, ABNRM_rf, RCONDE_rf, RCONDV_rf, work, lwork, iwork, info)
    call assert(info == 0, "f77 dgeevx failed (balanc = 'N')")
    A_in = A
    WR = 0.0_wp
    WI = 0.0_wp
    call mfi_geevx(A_in, WR, WI, abnrm=ABNRM, balanc='N', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(WR - WR_rf) <= tol * max(1.0_wp, maxval(abs(WR_rf)))) .and. &
        all(abs(WI - WI_rf) <= tol * max(1.0_wp, maxval(abs(WI_rf)))) .and. &
        abs(ABNRM - ABNRM_rf) <= tol * max(1.0_wp, abs(ABNRM_rf)), &
        "different results for mfi_geevx (balanc = 'N')")

    ! Error paths
    A_in = A
    call mfi_geevx(A_in(1:N-1,:), WR, WI, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(A_in == A), &
        "short a not rejected by mfi_geevx or a modified")

    call mfi_geevx(A_in, WR, WI, vr=VR(1:N-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short vr not rejected by mfi_geevx")

    call mfi_geevx(A_in, WR, WI, rcondv=RCONDV(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short rcondv not rejected by mfi_geevx")

    call mfi_geevx(A_in, WR(1:N-1), WI, info=info_mfi)
    call assert(info_mfi == -1001, "short eigenvalue array not rejected by mfi_geevx")

    call mfi_geevx(A_in, WR, WI, scale=SCALE(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short scale not rejected by mfi_geevx")

    call mfi_geevx(A_in, WR, WI, rconde=RCONDE(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short rconde not rejected by mfi_geevx")

    call mfi_geevx(A_in, WR, WI, vl=VL(1:N-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short vl not rejected by mfi_geevx")

    call mfi_geevx(A(1:0,1:0), WR(1:0), WI(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_geevx")

    deallocate(work)
    deallocate(iwork)

    call mfi_force_cpu()
end subroutine
subroutine test_cgeevx_gpu
    use f77_lapack, only: cgeevx, f77_geevx
    use mfi_blas
    use mfi_lapack, only: mfi_geevx, mfi_cgeevx

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    complex(REAL32) :: A(N,N), A_in(N,N)
    complex(REAL32) :: VL(N,N), VL_rf(N,N), VR(N,N), VR_rf(N,N)
    complex(REAL32) :: W(N), W_rf(N)
    real(REAL32) :: SCALE(N), SCALE_rf(N), RCONDE(N), RCONDE_rf(N), RCONDV(N), RCONDV_rf(N)
    real(REAL32) :: SCALE_big(N+1)
    real(REAL32) :: ABNRM, ABNRM_rf, tol
    integer :: ILO, ILO_rf, IHI, IHI_rf
    complex(REAL32), allocatable :: work(:)
    real(REAL32), allocatable :: rwork(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    A(1,1) = 3.0_wp
    A(1,2) = 1.0_wp
    A(2,1) = -1.0_wp
    A(2,2) = 1.0_wp
    A(3,3) = 2.0_wp
    A(4,4) = -1.5_wp
    A(1,4) = 0.25_wp
    A(4,1) = -0.75_wp
    A(3,4) = 0.75_wp
    A(2,3) = cmplx(0.5_wp, 0.5_wp, wp)
    A(3,2) = cmplx(-0.5_wp, 0.25_wp, wp)
    A(4,3) = cmplx(0.75_wp, -0.5_wp, wp)

    ! Reference: balanc = 'B', both eigenvectors, condition numbers
    A_in = A
    allocate(rwork(2*N))
    allocate(work(1))
    lwork = -1
    call cgeevx('B', 'V', 'V', 'B', N, A_in, N, W_rf, VL_rf, N, VR_rf, N, ILO_rf, IHI_rf, &
                 SCALE_rf, ABNRM_rf, RCONDE_rf, RCONDV_rf, work, lwork, rwork, info)
    call assert(info == 0, "workspace query failed for cgeevx")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    call cgeevx('B', 'V', 'V', 'B', N, A_in, N, W_rf, VL_rf, N, VR_rf, N, ILO_rf, IHI_rf, &
                 SCALE_rf, ABNRM_rf, RCONDE_rf, RCONDV_rf, work, lwork, rwork, info)
    info_rf = info
    call assert(info_rf == 0, "f77 cgeevx failed")

    ! mfi: all outputs (sense defaults to 'B')
    A_in = A
    VL = 0.0_wp
    VR = 0.0_wp
    SCALE = 0.0_wp
    RCONDE = 0.0_wp
    RCONDV = 0.0_wp
    ABNRM = 0.0_wp
    ILO = 0
    IHI = 0
    W = 0.0_wp
    call mfi_geevx(A_in, W, vl=VL, vr=VR, scale=SCALE, abnrm=ABNRM, rconde=RCONDE, &
                rcondv=RCONDV, ilo=ILO, ihi=IHI, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(abs(VL) - abs(VL_rf)) <= tol * max(1.0_wp, maxval(abs(VL_rf)))) .and. &
        all(abs(abs(VR) - abs(VR_rf)) <= tol * max(1.0_wp, maxval(abs(VR_rf)))) .and. &
        all(abs(SCALE - SCALE_rf) <= tol * max(1.0_wp, maxval(abs(SCALE_rf)))) .and. &
        abs(ABNRM - ABNRM_rf) <= tol * max(1.0_wp, abs(ABNRM_rf)) .and. &
        ILO == ILO_rf .and. IHI == IHI_rf .and. &
        all(abs(RCONDE - RCONDE_rf) <= 10*tol*abs(RCONDE_rf)) .and. &
        all(abs(RCONDV - RCONDV_rf) <= 10*tol*abs(RCONDV_rf)), &
        "different results for mfi_geevx (full)")

    ! larger output buffers are accepted; only their first n entries are set
    A_in = A
    SCALE_big = -1.0_wp
    call mfi_geevx(A_in, W, scale=SCALE_big, info=info_mfi)
    call assert(info_mfi == 0 .and. all(SCALE_big(1:N) == SCALE_rf) .and. SCALE_big(N+1) == -1.0_wp, &
        "larger scale buffer mishandled by mfi_geevx")

    ! mfi: condition numbers only (vectors computed internally)
    A_in = A
    RCONDE = -1.0_wp
    RCONDV = -1.0_wp
    W = 0.0_wp
    call mfi_geevx(A_in, W, rconde=RCONDE, rcondv=RCONDV, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(RCONDE - RCONDE_rf) <= 10*tol*abs(RCONDE_rf)) .and. &
        all(abs(RCONDV - RCONDV_rf) <= 10*tol*abs(RCONDV_rf)), &
        "different condition numbers for mfi_geevx without vectors")

    ! mfi: eigenvalues only (defaults)
    A_in = A
    W = 0.0_wp
    call mfi_geevx(A_in, W, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))), &
        "different eigenvalues for mfi_geevx (defaults)")

    ! mfi: sense = 'N' does not compute the condition numbers (they are zeroed)
    A_in = A
    RCONDE = -1.0_wp
    call mfi_geevx(A_in, W, sense='N', rconde=RCONDE, info=info_mfi)
    call assert(info_mfi == 0 .and. all(RCONDE == 0.0_wp), &
        "rconde not zeroed for mfi_geevx with sense = 'N'")

    A_in = A
    RCONDV = -1.0_wp
    call mfi_geevx(A_in, W, sense='N', rcondv=RCONDV, info=info_mfi)
    call assert(info_mfi == 0 .and. all(RCONDV == 0.0_wp), &
        "rcondv not zeroed for mfi_geevx with sense = 'N'")

    ! mfi: sense = 'E' (eigenvalue condition numbers only)
    A_in = A
    RCONDE = -1.0_wp
    call mfi_geevx(A_in, W, rconde=RCONDE, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(RCONDE - RCONDE_rf) <= 10*tol*abs(RCONDE_rf)), &
        "different eigenvalue condition numbers for mfi_geevx (sense = 'E')")

    ! mfi: sense = 'V' (eigenvector condition numbers only, no eigenvectors)
    A_in = A
    RCONDV = -1.0_wp
    call mfi_geevx(A_in, W, rcondv=RCONDV, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(RCONDV - RCONDV_rf) <= 10*tol*abs(RCONDV_rf)), &
        "different eigenvector condition numbers for mfi_geevx (sense = 'V')")

    ! Reference without balancing, eigenvalues only
    A_in = A
    call cgeevx('N', 'N', 'N', 'N', N, A_in, N, W_rf, VL_rf, N, VR_rf, N, ILO_rf, IHI_rf, &
                 SCALE_rf, ABNRM_rf, RCONDE_rf, RCONDV_rf, work, lwork, rwork, info)
    call assert(info == 0, "f77 cgeevx failed (balanc = 'N')")
    A_in = A
    W = 0.0_wp
    call mfi_geevx(A_in, W, abnrm=ABNRM, balanc='N', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        abs(ABNRM - ABNRM_rf) <= tol * max(1.0_wp, abs(ABNRM_rf)), &
        "different results for mfi_geevx (balanc = 'N')")

    ! Error paths
    A_in = A
    call mfi_geevx(A_in(1:N-1,:), W, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(A_in == A), &
        "short a not rejected by mfi_geevx or a modified")

    call mfi_geevx(A_in, W, vr=VR(1:N-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short vr not rejected by mfi_geevx")

    call mfi_geevx(A_in, W, rcondv=RCONDV(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short rcondv not rejected by mfi_geevx")

    call mfi_geevx(A_in, W(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short eigenvalue array not rejected by mfi_geevx")

    call mfi_geevx(A_in, W, scale=SCALE(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short scale not rejected by mfi_geevx")

    call mfi_geevx(A_in, W, rconde=RCONDE(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short rconde not rejected by mfi_geevx")

    call mfi_geevx(A_in, W, vl=VL(1:N-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short vl not rejected by mfi_geevx")

    call mfi_geevx(A(1:0,1:0), W(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_geevx")

    deallocate(work)
    deallocate(rwork)

    call mfi_force_cpu()
end subroutine
subroutine test_zgeevx_gpu
    use f77_lapack, only: zgeevx, f77_geevx
    use mfi_blas
    use mfi_lapack, only: mfi_geevx, mfi_zgeevx

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    complex(REAL64) :: A(N,N), A_in(N,N)
    complex(REAL64) :: VL(N,N), VL_rf(N,N), VR(N,N), VR_rf(N,N)
    complex(REAL64) :: W(N), W_rf(N)
    real(REAL64) :: SCALE(N), SCALE_rf(N), RCONDE(N), RCONDE_rf(N), RCONDV(N), RCONDV_rf(N)
    real(REAL64) :: SCALE_big(N+1)
    real(REAL64) :: ABNRM, ABNRM_rf, tol
    integer :: ILO, ILO_rf, IHI, IHI_rf
    complex(REAL64), allocatable :: work(:)
    real(REAL64), allocatable :: rwork(:)
    integer :: info, info_rf, info_mfi, lwork

    call mfi_force_gpu()

    tol = sqrt(epsilon(1.0_wp))
    A = 0.0_wp
    A(1,1) = 3.0_wp
    A(1,2) = 1.0_wp
    A(2,1) = -1.0_wp
    A(2,2) = 1.0_wp
    A(3,3) = 2.0_wp
    A(4,4) = -1.5_wp
    A(1,4) = 0.25_wp
    A(4,1) = -0.75_wp
    A(3,4) = 0.75_wp
    A(2,3) = cmplx(0.5_wp, 0.5_wp, wp)
    A(3,2) = cmplx(-0.5_wp, 0.25_wp, wp)
    A(4,3) = cmplx(0.75_wp, -0.5_wp, wp)

    ! Reference: balanc = 'B', both eigenvectors, condition numbers
    A_in = A
    allocate(rwork(2*N))
    allocate(work(1))
    lwork = -1
    call zgeevx('B', 'V', 'V', 'B', N, A_in, N, W_rf, VL_rf, N, VR_rf, N, ILO_rf, IHI_rf, &
                 SCALE_rf, ABNRM_rf, RCONDE_rf, RCONDV_rf, work, lwork, rwork, info)
    call assert(info == 0, "workspace query failed for zgeevx")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    call zgeevx('B', 'V', 'V', 'B', N, A_in, N, W_rf, VL_rf, N, VR_rf, N, ILO_rf, IHI_rf, &
                 SCALE_rf, ABNRM_rf, RCONDE_rf, RCONDV_rf, work, lwork, rwork, info)
    info_rf = info
    call assert(info_rf == 0, "f77 zgeevx failed")

    ! mfi: all outputs (sense defaults to 'B')
    A_in = A
    VL = 0.0_wp
    VR = 0.0_wp
    SCALE = 0.0_wp
    RCONDE = 0.0_wp
    RCONDV = 0.0_wp
    ABNRM = 0.0_wp
    ILO = 0
    IHI = 0
    W = 0.0_wp
    call mfi_geevx(A_in, W, vl=VL, vr=VR, scale=SCALE, abnrm=ABNRM, rconde=RCONDE, &
                rcondv=RCONDV, ilo=ILO, ihi=IHI, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        all(abs(abs(VL) - abs(VL_rf)) <= tol * max(1.0_wp, maxval(abs(VL_rf)))) .and. &
        all(abs(abs(VR) - abs(VR_rf)) <= tol * max(1.0_wp, maxval(abs(VR_rf)))) .and. &
        all(abs(SCALE - SCALE_rf) <= tol * max(1.0_wp, maxval(abs(SCALE_rf)))) .and. &
        abs(ABNRM - ABNRM_rf) <= tol * max(1.0_wp, abs(ABNRM_rf)) .and. &
        ILO == ILO_rf .and. IHI == IHI_rf .and. &
        all(abs(RCONDE - RCONDE_rf) <= 10*tol*abs(RCONDE_rf)) .and. &
        all(abs(RCONDV - RCONDV_rf) <= 10*tol*abs(RCONDV_rf)), &
        "different results for mfi_geevx (full)")

    ! larger output buffers are accepted; only their first n entries are set
    A_in = A
    SCALE_big = -1.0_wp
    call mfi_geevx(A_in, W, scale=SCALE_big, info=info_mfi)
    call assert(info_mfi == 0 .and. all(SCALE_big(1:N) == SCALE_rf) .and. SCALE_big(N+1) == -1.0_wp, &
        "larger scale buffer mishandled by mfi_geevx")

    ! mfi: condition numbers only (vectors computed internally)
    A_in = A
    RCONDE = -1.0_wp
    RCONDV = -1.0_wp
    W = 0.0_wp
    call mfi_geevx(A_in, W, rconde=RCONDE, rcondv=RCONDV, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(RCONDE - RCONDE_rf) <= 10*tol*abs(RCONDE_rf)) .and. &
        all(abs(RCONDV - RCONDV_rf) <= 10*tol*abs(RCONDV_rf)), &
        "different condition numbers for mfi_geevx without vectors")

    ! mfi: eigenvalues only (defaults)
    A_in = A
    W = 0.0_wp
    call mfi_geevx(A_in, W, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))), &
        "different eigenvalues for mfi_geevx (defaults)")

    ! mfi: sense = 'N' does not compute the condition numbers (they are zeroed)
    A_in = A
    RCONDE = -1.0_wp
    call mfi_geevx(A_in, W, sense='N', rconde=RCONDE, info=info_mfi)
    call assert(info_mfi == 0 .and. all(RCONDE == 0.0_wp), &
        "rconde not zeroed for mfi_geevx with sense = 'N'")

    A_in = A
    RCONDV = -1.0_wp
    call mfi_geevx(A_in, W, sense='N', rcondv=RCONDV, info=info_mfi)
    call assert(info_mfi == 0 .and. all(RCONDV == 0.0_wp), &
        "rcondv not zeroed for mfi_geevx with sense = 'N'")

    ! mfi: sense = 'E' (eigenvalue condition numbers only)
    A_in = A
    RCONDE = -1.0_wp
    call mfi_geevx(A_in, W, rconde=RCONDE, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(RCONDE - RCONDE_rf) <= 10*tol*abs(RCONDE_rf)), &
        "different eigenvalue condition numbers for mfi_geevx (sense = 'E')")

    ! mfi: sense = 'V' (eigenvector condition numbers only, no eigenvectors)
    A_in = A
    RCONDV = -1.0_wp
    call mfi_geevx(A_in, W, rcondv=RCONDV, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
        all(abs(RCONDV - RCONDV_rf) <= 10*tol*abs(RCONDV_rf)), &
        "different eigenvector condition numbers for mfi_geevx (sense = 'V')")

    ! Reference without balancing, eigenvalues only
    A_in = A
    call zgeevx('N', 'N', 'N', 'N', N, A_in, N, W_rf, VL_rf, N, VR_rf, N, ILO_rf, IHI_rf, &
                 SCALE_rf, ABNRM_rf, RCONDE_rf, RCONDV_rf, work, lwork, rwork, info)
    call assert(info == 0, "f77 zgeevx failed (balanc = 'N')")
    A_in = A
    W = 0.0_wp
    call mfi_geevx(A_in, W, abnrm=ABNRM, balanc='N', info=info_mfi)
    call assert(info_mfi == 0 .and. &
        all(abs(W - W_rf) <= tol * max(1.0_wp, maxval(abs(W_rf)))) .and. &
        abs(ABNRM - ABNRM_rf) <= tol * max(1.0_wp, abs(ABNRM_rf)), &
        "different results for mfi_geevx (balanc = 'N')")

    ! Error paths
    A_in = A
    call mfi_geevx(A_in(1:N-1,:), W, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(A_in == A), &
        "short a not rejected by mfi_geevx or a modified")

    call mfi_geevx(A_in, W, vr=VR(1:N-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short vr not rejected by mfi_geevx")

    call mfi_geevx(A_in, W, rcondv=RCONDV(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short rcondv not rejected by mfi_geevx")

    call mfi_geevx(A_in, W(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short eigenvalue array not rejected by mfi_geevx")

    call mfi_geevx(A_in, W, scale=SCALE(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short scale not rejected by mfi_geevx")

    call mfi_geevx(A_in, W, rconde=RCONDE(1:N-1), info=info_mfi)
    call assert(info_mfi == -1001, "short rconde not rejected by mfi_geevx")

    call mfi_geevx(A_in, W, vl=VL(1:N-1,:), info=info_mfi)
    call assert(info_mfi == -1001, "short vl not rejected by mfi_geevx")

    call mfi_geevx(A(1:0,1:0), W(1:0), info=info_mfi)
    call assert(info_mfi == 0, "n = 0 not handled by mfi_geevx")

    deallocate(work)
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


