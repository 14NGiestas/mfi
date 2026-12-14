  program test_ggbak_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sggbak, dggbak, cggbak, zggbak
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
 call test_sggbak_gpu 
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
        "testing [31ms[0m mfi_ggbak ([32mGPU[0m) against [31msggbak[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dggbak_gpu 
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
        "testing [32md[0m mfi_ggbak ([32mGPU[0m) against [32mdggbak[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cggbak_gpu 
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
        "testing [34mc[0m mfi_ggbak ([32mGPU[0m) against [34mcggbak[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zggbak_gpu 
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
        "testing [33mz[0m mfi_ggbak ([32mGPU[0m) against [33mzggbak[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sggbak_gpu
    use f77_lapack, only: sggbak
    use mfi_blas
    use mfi_lapack, only: mfi_ggbak, mfi_sggbak

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    real(REAL32) :: V(N,N), V_rf(N,N), V_mfi(N,N)
    real(REAL32) :: LSCALE(N), RSCALE(N)
    integer :: ILO, IHI, info_rf, info_mfi, k
    character :: job

    call mfi_force_gpu()

    ! Valid scales as ?ggbal would return them: a permutation
    ! (lscale outside ilo:ihi holds the swapped index) plus real scalings
    ILO = 2
    IHI = 3
    LSCALE = [1.0_wp, 3.0_wp, 1.0_wp, 2.0_wp]
    RSCALE = [1.0_wp, 1.0_wp, 0.5_wp, 4.0_wp]

    V = 0.0_wp
    do k = 1, N
        V(k,k) = real(k, wp)
    end do

    do k = 1, 8
        job = 'NPSBNPSB'(k:k)
        V_rf = V
        if (k <= 4) then
            call sggbak(job, 'R', N, ILO, IHI, LSCALE, RSCALE, N, V_rf, N, info_rf)
        else
            call sggbak(job, 'L', N, ILO, IHI, LSCALE, RSCALE, N, V_rf, N, info_rf)
        end if
        call assert(info_rf == 0, "f77 sggbak failed for job="//job)
        V_mfi = V
        if (k <= 4) then
            call mfi_sggbak(V_mfi, LSCALE, RSCALE, ILO, IHI, job=job, side='R', info=info_mfi)
        else
            call mfi_sggbak(V_mfi, LSCALE, RSCALE, ILO, IHI, job=job, side='L', info=info_mfi)
        end if
        call assert(info_mfi == info_rf .and. &
                    all(abs(V_mfi - V_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(V_rf)))), &
                    "different results for mfi_sggbak (job="//job//")")
    end do

    ! job='P' actually permutes
    V_rf = V
    call sggbak('P', 'L', N, ILO, IHI, LSCALE, RSCALE, N, V_rf, N, info_rf)
    call assert(.not. all(abs(V_rf - V) < sqrt(epsilon(1.0_wp))), "reference permutation was the identity")

    ! Non-square V: m comes from the second extent
    block
        real(REAL32) :: V2(N,2), V2_rf(N,2), V2_mfi(N,2)
        V2 = 1.0_wp
        V2_rf = V2
        call sggbak('B', 'R', N, ILO, IHI, LSCALE, RSCALE, 2, V2_rf, N, info_rf)
        V2_mfi = V2
        call mfi_sggbak(V2_mfi, LSCALE, RSCALE, ILO, IHI, side='R', info=info_mfi)
        call assert(info_mfi == info_rf .and. &
                    all(abs(V2_mfi - V2_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(V2_rf)))), &
                    "non-square results differ for mfi_sggbak")
    end block

    ! Invalid job and short scales are rejected
    V_mfi = V
    call mfi_sggbak(V_mfi, LSCALE, RSCALE, job='X', info=info_mfi)
    call assert(info_mfi == -1001 .and. all(V_mfi == V), "invalid job not rejected by mfi_sggbak")
    V_mfi = V
    call mfi_sggbak(V_mfi, LSCALE(1:1), RSCALE, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(V_mfi == V), "short lscale not rejected by mfi_sggbak")
    V_mfi = V
    call mfi_sggbak(V_mfi, LSCALE, RSCALE(1:1), info=info_mfi)
    call assert(info_mfi == -1001 .and. all(V_mfi == V), "short rscale not rejected by mfi_sggbak")
    V_mfi = V
    call mfi_sggbak(V_mfi, LSCALE, RSCALE, ilo=3, ihi=1, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(V_mfi == V), "invalid range not rejected by mfi_sggbak")

    call mfi_force_cpu()
end subroutine
subroutine test_dggbak_gpu
    use f77_lapack, only: dggbak
    use mfi_blas
    use mfi_lapack, only: mfi_ggbak, mfi_dggbak

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    real(REAL64) :: V(N,N), V_rf(N,N), V_mfi(N,N)
    real(REAL64) :: LSCALE(N), RSCALE(N)
    integer :: ILO, IHI, info_rf, info_mfi, k
    character :: job

    call mfi_force_gpu()

    ! Valid scales as ?ggbal would return them: a permutation
    ! (lscale outside ilo:ihi holds the swapped index) plus real scalings
    ILO = 2
    IHI = 3
    LSCALE = [1.0_wp, 3.0_wp, 1.0_wp, 2.0_wp]
    RSCALE = [1.0_wp, 1.0_wp, 0.5_wp, 4.0_wp]

    V = 0.0_wp
    do k = 1, N
        V(k,k) = real(k, wp)
    end do

    do k = 1, 8
        job = 'NPSBNPSB'(k:k)
        V_rf = V
        if (k <= 4) then
            call dggbak(job, 'R', N, ILO, IHI, LSCALE, RSCALE, N, V_rf, N, info_rf)
        else
            call dggbak(job, 'L', N, ILO, IHI, LSCALE, RSCALE, N, V_rf, N, info_rf)
        end if
        call assert(info_rf == 0, "f77 dggbak failed for job="//job)
        V_mfi = V
        if (k <= 4) then
            call mfi_dggbak(V_mfi, LSCALE, RSCALE, ILO, IHI, job=job, side='R', info=info_mfi)
        else
            call mfi_dggbak(V_mfi, LSCALE, RSCALE, ILO, IHI, job=job, side='L', info=info_mfi)
        end if
        call assert(info_mfi == info_rf .and. &
                    all(abs(V_mfi - V_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(V_rf)))), &
                    "different results for mfi_dggbak (job="//job//")")
    end do

    ! job='P' actually permutes
    V_rf = V
    call dggbak('P', 'L', N, ILO, IHI, LSCALE, RSCALE, N, V_rf, N, info_rf)
    call assert(.not. all(abs(V_rf - V) < sqrt(epsilon(1.0_wp))), "reference permutation was the identity")

    ! Non-square V: m comes from the second extent
    block
        real(REAL64) :: V2(N,2), V2_rf(N,2), V2_mfi(N,2)
        V2 = 1.0_wp
        V2_rf = V2
        call dggbak('B', 'R', N, ILO, IHI, LSCALE, RSCALE, 2, V2_rf, N, info_rf)
        V2_mfi = V2
        call mfi_dggbak(V2_mfi, LSCALE, RSCALE, ILO, IHI, side='R', info=info_mfi)
        call assert(info_mfi == info_rf .and. &
                    all(abs(V2_mfi - V2_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(V2_rf)))), &
                    "non-square results differ for mfi_dggbak")
    end block

    ! Invalid job and short scales are rejected
    V_mfi = V
    call mfi_dggbak(V_mfi, LSCALE, RSCALE, job='X', info=info_mfi)
    call assert(info_mfi == -1001 .and. all(V_mfi == V), "invalid job not rejected by mfi_dggbak")
    V_mfi = V
    call mfi_dggbak(V_mfi, LSCALE(1:1), RSCALE, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(V_mfi == V), "short lscale not rejected by mfi_dggbak")
    V_mfi = V
    call mfi_dggbak(V_mfi, LSCALE, RSCALE(1:1), info=info_mfi)
    call assert(info_mfi == -1001 .and. all(V_mfi == V), "short rscale not rejected by mfi_dggbak")
    V_mfi = V
    call mfi_dggbak(V_mfi, LSCALE, RSCALE, ilo=3, ihi=1, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(V_mfi == V), "invalid range not rejected by mfi_dggbak")

    call mfi_force_cpu()
end subroutine
subroutine test_cggbak_gpu
    use f77_lapack, only: cggbak
    use mfi_blas
    use mfi_lapack, only: mfi_ggbak, mfi_cggbak

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    complex(REAL32) :: V(N,N), V_rf(N,N), V_mfi(N,N)
    real(REAL32) :: LSCALE(N), RSCALE(N)
    integer :: ILO, IHI, info_rf, info_mfi, k
    character :: job

    call mfi_force_gpu()

    ! Valid scales as ?ggbal would return them: a permutation
    ! (lscale outside ilo:ihi holds the swapped index) plus real scalings
    ILO = 2
    IHI = 3
    LSCALE = [1.0_wp, 3.0_wp, 1.0_wp, 2.0_wp]
    RSCALE = [1.0_wp, 1.0_wp, 0.5_wp, 4.0_wp]

    V = 0.0_wp
    do k = 1, N
        V(k,k) = real(k, wp)
    end do

    do k = 1, 8
        job = 'NPSBNPSB'(k:k)
        V_rf = V
        if (k <= 4) then
            call cggbak(job, 'R', N, ILO, IHI, LSCALE, RSCALE, N, V_rf, N, info_rf)
        else
            call cggbak(job, 'L', N, ILO, IHI, LSCALE, RSCALE, N, V_rf, N, info_rf)
        end if
        call assert(info_rf == 0, "f77 cggbak failed for job="//job)
        V_mfi = V
        if (k <= 4) then
            call mfi_cggbak(V_mfi, LSCALE, RSCALE, ILO, IHI, job=job, side='R', info=info_mfi)
        else
            call mfi_cggbak(V_mfi, LSCALE, RSCALE, ILO, IHI, job=job, side='L', info=info_mfi)
        end if
        call assert(info_mfi == info_rf .and. &
                    all(abs(V_mfi - V_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(V_rf)))), &
                    "different results for mfi_cggbak (job="//job//")")
    end do

    ! job='P' actually permutes
    V_rf = V
    call cggbak('P', 'L', N, ILO, IHI, LSCALE, RSCALE, N, V_rf, N, info_rf)
    call assert(.not. all(abs(V_rf - V) < sqrt(epsilon(1.0_wp))), "reference permutation was the identity")

    ! Non-square V: m comes from the second extent
    block
        complex(REAL32) :: V2(N,2), V2_rf(N,2), V2_mfi(N,2)
        V2 = 1.0_wp
        V2_rf = V2
        call cggbak('B', 'R', N, ILO, IHI, LSCALE, RSCALE, 2, V2_rf, N, info_rf)
        V2_mfi = V2
        call mfi_cggbak(V2_mfi, LSCALE, RSCALE, ILO, IHI, side='R', info=info_mfi)
        call assert(info_mfi == info_rf .and. &
                    all(abs(V2_mfi - V2_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(V2_rf)))), &
                    "non-square results differ for mfi_cggbak")
    end block

    ! Invalid job and short scales are rejected
    V_mfi = V
    call mfi_cggbak(V_mfi, LSCALE, RSCALE, job='X', info=info_mfi)
    call assert(info_mfi == -1001 .and. all(V_mfi == V), "invalid job not rejected by mfi_cggbak")
    V_mfi = V
    call mfi_cggbak(V_mfi, LSCALE(1:1), RSCALE, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(V_mfi == V), "short lscale not rejected by mfi_cggbak")
    V_mfi = V
    call mfi_cggbak(V_mfi, LSCALE, RSCALE(1:1), info=info_mfi)
    call assert(info_mfi == -1001 .and. all(V_mfi == V), "short rscale not rejected by mfi_cggbak")
    V_mfi = V
    call mfi_cggbak(V_mfi, LSCALE, RSCALE, ilo=3, ihi=1, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(V_mfi == V), "invalid range not rejected by mfi_cggbak")

    call mfi_force_cpu()
end subroutine
subroutine test_zggbak_gpu
    use f77_lapack, only: zggbak
    use mfi_blas
    use mfi_lapack, only: mfi_ggbak, mfi_zggbak

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    complex(REAL64) :: V(N,N), V_rf(N,N), V_mfi(N,N)
    real(REAL64) :: LSCALE(N), RSCALE(N)
    integer :: ILO, IHI, info_rf, info_mfi, k
    character :: job

    call mfi_force_gpu()

    ! Valid scales as ?ggbal would return them: a permutation
    ! (lscale outside ilo:ihi holds the swapped index) plus real scalings
    ILO = 2
    IHI = 3
    LSCALE = [1.0_wp, 3.0_wp, 1.0_wp, 2.0_wp]
    RSCALE = [1.0_wp, 1.0_wp, 0.5_wp, 4.0_wp]

    V = 0.0_wp
    do k = 1, N
        V(k,k) = real(k, wp)
    end do

    do k = 1, 8
        job = 'NPSBNPSB'(k:k)
        V_rf = V
        if (k <= 4) then
            call zggbak(job, 'R', N, ILO, IHI, LSCALE, RSCALE, N, V_rf, N, info_rf)
        else
            call zggbak(job, 'L', N, ILO, IHI, LSCALE, RSCALE, N, V_rf, N, info_rf)
        end if
        call assert(info_rf == 0, "f77 zggbak failed for job="//job)
        V_mfi = V
        if (k <= 4) then
            call mfi_zggbak(V_mfi, LSCALE, RSCALE, ILO, IHI, job=job, side='R', info=info_mfi)
        else
            call mfi_zggbak(V_mfi, LSCALE, RSCALE, ILO, IHI, job=job, side='L', info=info_mfi)
        end if
        call assert(info_mfi == info_rf .and. &
                    all(abs(V_mfi - V_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(V_rf)))), &
                    "different results for mfi_zggbak (job="//job//")")
    end do

    ! job='P' actually permutes
    V_rf = V
    call zggbak('P', 'L', N, ILO, IHI, LSCALE, RSCALE, N, V_rf, N, info_rf)
    call assert(.not. all(abs(V_rf - V) < sqrt(epsilon(1.0_wp))), "reference permutation was the identity")

    ! Non-square V: m comes from the second extent
    block
        complex(REAL64) :: V2(N,2), V2_rf(N,2), V2_mfi(N,2)
        V2 = 1.0_wp
        V2_rf = V2
        call zggbak('B', 'R', N, ILO, IHI, LSCALE, RSCALE, 2, V2_rf, N, info_rf)
        V2_mfi = V2
        call mfi_zggbak(V2_mfi, LSCALE, RSCALE, ILO, IHI, side='R', info=info_mfi)
        call assert(info_mfi == info_rf .and. &
                    all(abs(V2_mfi - V2_rf) < sqrt(epsilon(1.0_wp))*max(1.0_wp, maxval(abs(V2_rf)))), &
                    "non-square results differ for mfi_zggbak")
    end block

    ! Invalid job and short scales are rejected
    V_mfi = V
    call mfi_zggbak(V_mfi, LSCALE, RSCALE, job='X', info=info_mfi)
    call assert(info_mfi == -1001 .and. all(V_mfi == V), "invalid job not rejected by mfi_zggbak")
    V_mfi = V
    call mfi_zggbak(V_mfi, LSCALE(1:1), RSCALE, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(V_mfi == V), "short lscale not rejected by mfi_zggbak")
    V_mfi = V
    call mfi_zggbak(V_mfi, LSCALE, RSCALE(1:1), info=info_mfi)
    call assert(info_mfi == -1001 .and. all(V_mfi == V), "short rscale not rejected by mfi_zggbak")
    V_mfi = V
    call mfi_zggbak(V_mfi, LSCALE, RSCALE, ilo=3, ihi=1, info=info_mfi)
    call assert(info_mfi == -1001 .and. all(V_mfi == V), "invalid range not rejected by mfi_zggbak")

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


