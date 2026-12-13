  program test_gebak_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sgebak, dgebak, cgebak, zgebak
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
 call test_sgebak_gpu 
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
        "testing [31ms[0m mfi_gebak ([32mGPU[0m) against [31msgebak[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dgebak_gpu 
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
        "testing [32md[0m mfi_gebak ([32mGPU[0m) against [32mdgebak[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cgebak_gpu 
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
        "testing [34mc[0m mfi_gebak ([32mGPU[0m) against [34mcgebak[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zgebak_gpu 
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
        "testing [33mz[0m mfi_gebak ([32mGPU[0m) against [33mzgebak[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sgebak_gpu
    use f77_lapack, only: sgebak, f77_gebal
    use mfi_blas
    use mfi_lapack, only: mfi_gebak, mfi_sgebak

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    real(REAL32) :: A(N,N), V(N,N), V_rf(N,N), V_mfi(N,N), V_save(N,N)
    real(REAL32) :: SCALE(N)
    integer :: ILO, IHI, info, info_rf, info_mfi, k
    character :: job

    call mfi_force_gpu()

    ! Balance a matrix with an isolated second row (a real permutation)
    ! and a wide magnitude spread (real scaling)
    A = 0.0_wp
    A(2,2) = 5.0_wp
    A(1,1) = 1.0e8_wp; A(3,3) = 1.0_wp; A(4,4) = 1.0e-6_wp
    A(1,3) = 1.0e4_wp; A(3,1) = 1.0e-4_wp; A(3,4) = 1.0e2_wp
    call f77_gebal('B', N, A, N, ILO, IHI, SCALE, info)
    call assert(info == 0, "f77 gebal failed")

    ! A general eigenvector matrix
    V = 0.0_wp
    V(1,1) = 1.0_wp; V(2,2) = 2.0_wp; V(3,3) = 3.0_wp; V(4,4) = 4.0_wp
    V(1,3) = 0.5_wp; V(2,4) = -1.0_wp
    V_save = V

    ! All job modes agree with the reference; 'P' must actually permute
    do k = 1, 4
        job = 'NPSB'(k:k)
        V_rf = V
        call sgebak(job, 'R', N, ILO, IHI, SCALE, N, V_rf, N, info_rf)
        call assert(info_rf == 0, "f77 sgebak failed for job="//job)
        V_mfi = V
        call mfi_sgebak(V_mfi, SCALE, ILO, IHI, job=job, side='R', info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(V_mfi - V_rf) < sqrt(epsilon(1.0_wp))), &
                    "different results for mfi_sgebak (job="//job//")")
        if (job == 'P') then
            call assert(.not. all(abs(V_mfi - V_save) < sqrt(epsilon(1.0_wp))), &
                        "permutation path not exercised for mfi_sgebak")
        end if
    end do

    ! Generic entry with the default side ('L')
    V_rf = V
    call sgebak('B', 'L', N, ILO, IHI, SCALE, N, V_rf, N, info_rf)
    call assert(info_rf == 0, "f77 sgebak failed (side='L')")
    V_mfi = V
    call mfi_gebak(V_mfi, SCALE, ILO, IHI, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(V_mfi - V_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_gebak (default side)")

    ! Non-square V (n x 2): m is not n
    block
        real(REAL32) :: V2(N,2), V2_rf(N,2)
        V2 = 1.0_wp
        V2_rf = V2
        call sgebak('B', 'R', N, ILO, IHI, SCALE, 2, V2_rf, N, info_rf)
        call mfi_sgebak(V2, SCALE, ILO, IHI, side='R', info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(V2 - V2_rf) < sqrt(epsilon(1.0_wp))), &
                    "non-square results differ for mfi_sgebak")
    end block

    ! n=0
    block
        real(REAL32) :: V0(0,0)
        real(REAL32) :: S0(0)
        integer :: info0
        call mfi_sgebak(V0, S0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_sgebak")
    end block

    ! Invalid arguments must be rejected without touching V
    block
        real(REAL32) :: S_bad(1)
        integer :: info0
        S_bad = 0.0_wp
        V_mfi = V
        call mfi_sgebak(V_mfi, SCALE, job='X', info=info0)
        call assert(info0 == -1001 .and. all(V_mfi == V), "invalid job not rejected by mfi_sgebak")
        V_mfi = V
        call mfi_sgebak(V_mfi, S_bad, info=info0)
        call assert(info0 == -1001 .and. all(V_mfi == V), "short scale not rejected by mfi_sgebak")
        V_mfi = V
        call mfi_sgebak(V_mfi, SCALE, ilo=3, ihi=1, info=info0)
        call assert(info0 == -1001, "invalid range not rejected by mfi_sgebak")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dgebak_gpu
    use f77_lapack, only: dgebak, f77_gebal
    use mfi_blas
    use mfi_lapack, only: mfi_gebak, mfi_dgebak

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    real(REAL64) :: A(N,N), V(N,N), V_rf(N,N), V_mfi(N,N), V_save(N,N)
    real(REAL64) :: SCALE(N)
    integer :: ILO, IHI, info, info_rf, info_mfi, k
    character :: job

    call mfi_force_gpu()

    ! Balance a matrix with an isolated second row (a real permutation)
    ! and a wide magnitude spread (real scaling)
    A = 0.0_wp
    A(2,2) = 5.0_wp
    A(1,1) = 1.0e8_wp; A(3,3) = 1.0_wp; A(4,4) = 1.0e-6_wp
    A(1,3) = 1.0e4_wp; A(3,1) = 1.0e-4_wp; A(3,4) = 1.0e2_wp
    call f77_gebal('B', N, A, N, ILO, IHI, SCALE, info)
    call assert(info == 0, "f77 gebal failed")

    ! A general eigenvector matrix
    V = 0.0_wp
    V(1,1) = 1.0_wp; V(2,2) = 2.0_wp; V(3,3) = 3.0_wp; V(4,4) = 4.0_wp
    V(1,3) = 0.5_wp; V(2,4) = -1.0_wp
    V_save = V

    ! All job modes agree with the reference; 'P' must actually permute
    do k = 1, 4
        job = 'NPSB'(k:k)
        V_rf = V
        call dgebak(job, 'R', N, ILO, IHI, SCALE, N, V_rf, N, info_rf)
        call assert(info_rf == 0, "f77 dgebak failed for job="//job)
        V_mfi = V
        call mfi_dgebak(V_mfi, SCALE, ILO, IHI, job=job, side='R', info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(V_mfi - V_rf) < sqrt(epsilon(1.0_wp))), &
                    "different results for mfi_dgebak (job="//job//")")
        if (job == 'P') then
            call assert(.not. all(abs(V_mfi - V_save) < sqrt(epsilon(1.0_wp))), &
                        "permutation path not exercised for mfi_dgebak")
        end if
    end do

    ! Generic entry with the default side ('L')
    V_rf = V
    call dgebak('B', 'L', N, ILO, IHI, SCALE, N, V_rf, N, info_rf)
    call assert(info_rf == 0, "f77 dgebak failed (side='L')")
    V_mfi = V
    call mfi_gebak(V_mfi, SCALE, ILO, IHI, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(V_mfi - V_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_gebak (default side)")

    ! Non-square V (n x 2): m is not n
    block
        real(REAL64) :: V2(N,2), V2_rf(N,2)
        V2 = 1.0_wp
        V2_rf = V2
        call dgebak('B', 'R', N, ILO, IHI, SCALE, 2, V2_rf, N, info_rf)
        call mfi_dgebak(V2, SCALE, ILO, IHI, side='R', info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(V2 - V2_rf) < sqrt(epsilon(1.0_wp))), &
                    "non-square results differ for mfi_dgebak")
    end block

    ! n=0
    block
        real(REAL64) :: V0(0,0)
        real(REAL64) :: S0(0)
        integer :: info0
        call mfi_dgebak(V0, S0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_dgebak")
    end block

    ! Invalid arguments must be rejected without touching V
    block
        real(REAL64) :: S_bad(1)
        integer :: info0
        S_bad = 0.0_wp
        V_mfi = V
        call mfi_dgebak(V_mfi, SCALE, job='X', info=info0)
        call assert(info0 == -1001 .and. all(V_mfi == V), "invalid job not rejected by mfi_dgebak")
        V_mfi = V
        call mfi_dgebak(V_mfi, S_bad, info=info0)
        call assert(info0 == -1001 .and. all(V_mfi == V), "short scale not rejected by mfi_dgebak")
        V_mfi = V
        call mfi_dgebak(V_mfi, SCALE, ilo=3, ihi=1, info=info0)
        call assert(info0 == -1001, "invalid range not rejected by mfi_dgebak")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_cgebak_gpu
    use f77_lapack, only: cgebak, f77_gebal
    use mfi_blas
    use mfi_lapack, only: mfi_gebak, mfi_cgebak

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    complex(REAL32) :: A(N,N), V(N,N), V_rf(N,N), V_mfi(N,N), V_save(N,N)
    real(REAL32) :: SCALE(N)
    integer :: ILO, IHI, info, info_rf, info_mfi, k
    character :: job

    call mfi_force_gpu()

    ! Balance a matrix with an isolated second row (a real permutation)
    ! and a wide magnitude spread (real scaling)
    A = 0.0_wp
    A(2,2) = 5.0_wp
    A(1,1) = 1.0e8_wp; A(3,3) = 1.0_wp; A(4,4) = 1.0e-6_wp
    A(1,3) = 1.0e4_wp; A(3,1) = 1.0e-4_wp; A(3,4) = 1.0e2_wp
    call f77_gebal('B', N, A, N, ILO, IHI, SCALE, info)
    call assert(info == 0, "f77 gebal failed")

    ! A general eigenvector matrix
    V = 0.0_wp
    V(1,1) = 1.0_wp; V(2,2) = 2.0_wp; V(3,3) = 3.0_wp; V(4,4) = 4.0_wp
    V(1,3) = 0.5_wp; V(2,4) = -1.0_wp
    V_save = V

    ! All job modes agree with the reference; 'P' must actually permute
    do k = 1, 4
        job = 'NPSB'(k:k)
        V_rf = V
        call cgebak(job, 'R', N, ILO, IHI, SCALE, N, V_rf, N, info_rf)
        call assert(info_rf == 0, "f77 cgebak failed for job="//job)
        V_mfi = V
        call mfi_cgebak(V_mfi, SCALE, ILO, IHI, job=job, side='R', info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(V_mfi - V_rf) < sqrt(epsilon(1.0_wp))), &
                    "different results for mfi_cgebak (job="//job//")")
        if (job == 'P') then
            call assert(.not. all(abs(V_mfi - V_save) < sqrt(epsilon(1.0_wp))), &
                        "permutation path not exercised for mfi_cgebak")
        end if
    end do

    ! Generic entry with the default side ('L')
    V_rf = V
    call cgebak('B', 'L', N, ILO, IHI, SCALE, N, V_rf, N, info_rf)
    call assert(info_rf == 0, "f77 cgebak failed (side='L')")
    V_mfi = V
    call mfi_gebak(V_mfi, SCALE, ILO, IHI, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(V_mfi - V_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_gebak (default side)")

    ! Non-square V (n x 2): m is not n
    block
        complex(REAL32) :: V2(N,2), V2_rf(N,2)
        V2 = 1.0_wp
        V2_rf = V2
        call cgebak('B', 'R', N, ILO, IHI, SCALE, 2, V2_rf, N, info_rf)
        call mfi_cgebak(V2, SCALE, ILO, IHI, side='R', info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(V2 - V2_rf) < sqrt(epsilon(1.0_wp))), &
                    "non-square results differ for mfi_cgebak")
    end block

    ! n=0
    block
        complex(REAL32) :: V0(0,0)
        real(REAL32) :: S0(0)
        integer :: info0
        call mfi_cgebak(V0, S0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_cgebak")
    end block

    ! Invalid arguments must be rejected without touching V
    block
        real(REAL32) :: S_bad(1)
        integer :: info0
        S_bad = 0.0_wp
        V_mfi = V
        call mfi_cgebak(V_mfi, SCALE, job='X', info=info0)
        call assert(info0 == -1001 .and. all(V_mfi == V), "invalid job not rejected by mfi_cgebak")
        V_mfi = V
        call mfi_cgebak(V_mfi, S_bad, info=info0)
        call assert(info0 == -1001 .and. all(V_mfi == V), "short scale not rejected by mfi_cgebak")
        V_mfi = V
        call mfi_cgebak(V_mfi, SCALE, ilo=3, ihi=1, info=info0)
        call assert(info0 == -1001, "invalid range not rejected by mfi_cgebak")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zgebak_gpu
    use f77_lapack, only: zgebak, f77_gebal
    use mfi_blas
    use mfi_lapack, only: mfi_gebak, mfi_zgebak

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    complex(REAL64) :: A(N,N), V(N,N), V_rf(N,N), V_mfi(N,N), V_save(N,N)
    real(REAL64) :: SCALE(N)
    integer :: ILO, IHI, info, info_rf, info_mfi, k
    character :: job

    call mfi_force_gpu()

    ! Balance a matrix with an isolated second row (a real permutation)
    ! and a wide magnitude spread (real scaling)
    A = 0.0_wp
    A(2,2) = 5.0_wp
    A(1,1) = 1.0e8_wp; A(3,3) = 1.0_wp; A(4,4) = 1.0e-6_wp
    A(1,3) = 1.0e4_wp; A(3,1) = 1.0e-4_wp; A(3,4) = 1.0e2_wp
    call f77_gebal('B', N, A, N, ILO, IHI, SCALE, info)
    call assert(info == 0, "f77 gebal failed")

    ! A general eigenvector matrix
    V = 0.0_wp
    V(1,1) = 1.0_wp; V(2,2) = 2.0_wp; V(3,3) = 3.0_wp; V(4,4) = 4.0_wp
    V(1,3) = 0.5_wp; V(2,4) = -1.0_wp
    V_save = V

    ! All job modes agree with the reference; 'P' must actually permute
    do k = 1, 4
        job = 'NPSB'(k:k)
        V_rf = V
        call zgebak(job, 'R', N, ILO, IHI, SCALE, N, V_rf, N, info_rf)
        call assert(info_rf == 0, "f77 zgebak failed for job="//job)
        V_mfi = V
        call mfi_zgebak(V_mfi, SCALE, ILO, IHI, job=job, side='R', info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(V_mfi - V_rf) < sqrt(epsilon(1.0_wp))), &
                    "different results for mfi_zgebak (job="//job//")")
        if (job == 'P') then
            call assert(.not. all(abs(V_mfi - V_save) < sqrt(epsilon(1.0_wp))), &
                        "permutation path not exercised for mfi_zgebak")
        end if
    end do

    ! Generic entry with the default side ('L')
    V_rf = V
    call zgebak('B', 'L', N, ILO, IHI, SCALE, N, V_rf, N, info_rf)
    call assert(info_rf == 0, "f77 zgebak failed (side='L')")
    V_mfi = V
    call mfi_gebak(V_mfi, SCALE, ILO, IHI, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(V_mfi - V_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_gebak (default side)")

    ! Non-square V (n x 2): m is not n
    block
        complex(REAL64) :: V2(N,2), V2_rf(N,2)
        V2 = 1.0_wp
        V2_rf = V2
        call zgebak('B', 'R', N, ILO, IHI, SCALE, 2, V2_rf, N, info_rf)
        call mfi_zgebak(V2, SCALE, ILO, IHI, side='R', info=info_mfi)
        call assert(info_mfi == info_rf .and. all(abs(V2 - V2_rf) < sqrt(epsilon(1.0_wp))), &
                    "non-square results differ for mfi_zgebak")
    end block

    ! n=0
    block
        complex(REAL64) :: V0(0,0)
        real(REAL64) :: S0(0)
        integer :: info0
        call mfi_zgebak(V0, S0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_zgebak")
    end block

    ! Invalid arguments must be rejected without touching V
    block
        real(REAL64) :: S_bad(1)
        integer :: info0
        S_bad = 0.0_wp
        V_mfi = V
        call mfi_zgebak(V_mfi, SCALE, job='X', info=info0)
        call assert(info0 == -1001 .and. all(V_mfi == V), "invalid job not rejected by mfi_zgebak")
        V_mfi = V
        call mfi_zgebak(V_mfi, S_bad, info=info0)
        call assert(info0 == -1001 .and. all(V_mfi == V), "short scale not rejected by mfi_zgebak")
        V_mfi = V
        call mfi_zgebak(V_mfi, SCALE, ilo=3, ihi=1, info=info0)
        call assert(info0 == -1001, "invalid range not rejected by mfi_zgebak")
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


