  program test_gebal_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sgebal, dgebal, cgebal, zgebal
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
 call test_sgebal_gpu 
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
        "testing [31ms[0m mfi_gebal ([32mGPU[0m) against [31msgebal[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dgebal_gpu 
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
        "testing [32md[0m mfi_gebal ([32mGPU[0m) against [32mdgebal[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cgebal_gpu 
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
        "testing [34mc[0m mfi_gebal ([32mGPU[0m) against [34mcgebal[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zgebal_gpu 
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
        "testing [33mz[0m mfi_gebal ([32mGPU[0m) against [33mzgebal[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sgebal_gpu
    use f77_lapack, only: sgebal
    use mfi_blas
    use mfi_lapack, only: mfi_gebal, mfi_sgebal

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    real(REAL32) :: A(N,N), A_rf(N,N), A_mfi(N,N)
    real(REAL32) :: SCALE(N), SCALE_rf(N), SCALE_mfi(N)
    integer :: ILO_rf, IHI_rf, ILO_mfi, IHI_mfi, info_rf, info_mfi

    call mfi_force_gpu()

    ! General matrix: isolated eigenvalue at the top (ilo = 2) and a wide
    ! magnitude spread (so balancing actually scales)
    A = 0.0_wp
    A(1,1) = 5.0_wp; A(1,2) = 3.0_wp
    A(2,2) = 1.0e8_wp; A(3,3) = 1.0_wp; A(4,4) = 1.0e-6_wp
    A(2,3) = 1.0e4_wp; A(3,2) = 1.0e-4_wp; A(3,4) = 1.0e2_wp

    ! Test f77 interface
    A_rf = A
    call sgebal('B', N, A_rf, N, ILO_rf, IHI_rf, SCALE_rf, info_rf)
    call assert(info_rf == 0, "f77 sgebal failed")
    call assert(ILO_rf == 2, "reference did not isolate the top eigenvalue")
    call assert(any(abs(SCALE_rf - 1.0_wp) > 0.0_wp), "reference did not scale")

    ! Test mfi interface
    A_mfi = A
    call mfi_sgebal(A_mfi, ilo=ILO_mfi, ihi=IHI_mfi, scale=SCALE_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                ILO_mfi == ILO_rf .and. IHI_mfi == IHI_rf .and. &
                all(abs(SCALE_mfi - SCALE_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_sgebal")

    ! Generic entry, scale omitted, job='N' leaves A unchanged
    A_mfi = A
    call mfi_gebal(A_mfi, job='N', info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(A_mfi - A) < sqrt(epsilon(1.0_wp))), &
                "job='N' should not modify A for mfi_gebal")

    ! Every job mode agrees with the reference
    block
        real(REAL32) :: A_j(N,N), A_j_rf(N,N)
        real(REAL32) :: S_j(N), S_j_rf(N)
        integer :: IL_j, IH_j, IL_j_rf, IH_j_rf, info_j, k
        character :: job
        do k = 1, 4
            job = 'NPSB'(k:k)
            A_j_rf = A
            call sgebal(job, N, A_j_rf, N, IL_j_rf, IH_j_rf, S_j_rf, info_j)
            call assert(info_j == 0, "f77 sgebal failed for job="//job)
            A_j = A
            call mfi_sgebal(A_j, job=job, scale=S_j, ilo=IL_j, ihi=IH_j, info=info_j)
            call assert(info_j == 0 .and. IL_j == IL_j_rf .and. IH_j == IH_j_rf .and. &
                        all(abs(S_j - S_j_rf) < sqrt(epsilon(1.0_wp))) .and. &
                        all(abs(A_j - A_j_rf) < sqrt(epsilon(1.0_wp))), &
                        "job mode differs for mfi_sgebal: "//job)
        end do
    end block

    ! n=0
    block
        real(REAL32) :: A0(0,0)
        integer :: ilo0, ihi0, info0
        call mfi_sgebal(A0, ilo=ilo0, ihi=ihi0, info=info0)
        call assert(info0 == 0 .and. ilo0 == 1 .and. ihi0 == 0, &
            "n=0 should succeed for mfi_sgebal")
    end block

    ! Short scale must be rejected (outputs stay defined)
    block
        real(REAL32) :: S_bad(1)
        integer :: info0, ilo0, ihi0
        S_bad = 0.0_wp
        A_mfi = A
        call mfi_sgebal(A_mfi, scale=S_bad, ilo=ilo0, ihi=ihi0, info=info0)
        call assert(info0 == -1001 .and. all(A_mfi == A) .and. ilo0 == 1 .and. ihi0 == N, &
            "short scale not rejected cleanly by mfi_sgebal")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dgebal_gpu
    use f77_lapack, only: dgebal
    use mfi_blas
    use mfi_lapack, only: mfi_gebal, mfi_dgebal

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    real(REAL64) :: A(N,N), A_rf(N,N), A_mfi(N,N)
    real(REAL64) :: SCALE(N), SCALE_rf(N), SCALE_mfi(N)
    integer :: ILO_rf, IHI_rf, ILO_mfi, IHI_mfi, info_rf, info_mfi

    call mfi_force_gpu()

    ! General matrix: isolated eigenvalue at the top (ilo = 2) and a wide
    ! magnitude spread (so balancing actually scales)
    A = 0.0_wp
    A(1,1) = 5.0_wp; A(1,2) = 3.0_wp
    A(2,2) = 1.0e8_wp; A(3,3) = 1.0_wp; A(4,4) = 1.0e-6_wp
    A(2,3) = 1.0e4_wp; A(3,2) = 1.0e-4_wp; A(3,4) = 1.0e2_wp

    ! Test f77 interface
    A_rf = A
    call dgebal('B', N, A_rf, N, ILO_rf, IHI_rf, SCALE_rf, info_rf)
    call assert(info_rf == 0, "f77 dgebal failed")
    call assert(ILO_rf == 2, "reference did not isolate the top eigenvalue")
    call assert(any(abs(SCALE_rf - 1.0_wp) > 0.0_wp), "reference did not scale")

    ! Test mfi interface
    A_mfi = A
    call mfi_dgebal(A_mfi, ilo=ILO_mfi, ihi=IHI_mfi, scale=SCALE_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                ILO_mfi == ILO_rf .and. IHI_mfi == IHI_rf .and. &
                all(abs(SCALE_mfi - SCALE_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dgebal")

    ! Generic entry, scale omitted, job='N' leaves A unchanged
    A_mfi = A
    call mfi_gebal(A_mfi, job='N', info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(A_mfi - A) < sqrt(epsilon(1.0_wp))), &
                "job='N' should not modify A for mfi_gebal")

    ! Every job mode agrees with the reference
    block
        real(REAL64) :: A_j(N,N), A_j_rf(N,N)
        real(REAL64) :: S_j(N), S_j_rf(N)
        integer :: IL_j, IH_j, IL_j_rf, IH_j_rf, info_j, k
        character :: job
        do k = 1, 4
            job = 'NPSB'(k:k)
            A_j_rf = A
            call dgebal(job, N, A_j_rf, N, IL_j_rf, IH_j_rf, S_j_rf, info_j)
            call assert(info_j == 0, "f77 dgebal failed for job="//job)
            A_j = A
            call mfi_dgebal(A_j, job=job, scale=S_j, ilo=IL_j, ihi=IH_j, info=info_j)
            call assert(info_j == 0 .and. IL_j == IL_j_rf .and. IH_j == IH_j_rf .and. &
                        all(abs(S_j - S_j_rf) < sqrt(epsilon(1.0_wp))) .and. &
                        all(abs(A_j - A_j_rf) < sqrt(epsilon(1.0_wp))), &
                        "job mode differs for mfi_dgebal: "//job)
        end do
    end block

    ! n=0
    block
        real(REAL64) :: A0(0,0)
        integer :: ilo0, ihi0, info0
        call mfi_dgebal(A0, ilo=ilo0, ihi=ihi0, info=info0)
        call assert(info0 == 0 .and. ilo0 == 1 .and. ihi0 == 0, &
            "n=0 should succeed for mfi_dgebal")
    end block

    ! Short scale must be rejected (outputs stay defined)
    block
        real(REAL64) :: S_bad(1)
        integer :: info0, ilo0, ihi0
        S_bad = 0.0_wp
        A_mfi = A
        call mfi_dgebal(A_mfi, scale=S_bad, ilo=ilo0, ihi=ihi0, info=info0)
        call assert(info0 == -1001 .and. all(A_mfi == A) .and. ilo0 == 1 .and. ihi0 == N, &
            "short scale not rejected cleanly by mfi_dgebal")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_cgebal_gpu
    use f77_lapack, only: cgebal
    use mfi_blas
    use mfi_lapack, only: mfi_gebal, mfi_cgebal

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    complex(REAL32) :: A(N,N), A_rf(N,N), A_mfi(N,N)
    real(REAL32) :: SCALE(N), SCALE_rf(N), SCALE_mfi(N)
    integer :: ILO_rf, IHI_rf, ILO_mfi, IHI_mfi, info_rf, info_mfi

    call mfi_force_gpu()

    ! General matrix: isolated eigenvalue at the top (ilo = 2) and a wide
    ! magnitude spread (so balancing actually scales)
    A = 0.0_wp
    A(1,1) = 5.0_wp; A(1,2) = 3.0_wp
    A(2,2) = 1.0e8_wp; A(3,3) = 1.0_wp; A(4,4) = 1.0e-6_wp
    A(2,3) = 1.0e4_wp; A(3,2) = 1.0e-4_wp; A(3,4) = 1.0e2_wp

    ! Test f77 interface
    A_rf = A
    call cgebal('B', N, A_rf, N, ILO_rf, IHI_rf, SCALE_rf, info_rf)
    call assert(info_rf == 0, "f77 cgebal failed")
    call assert(ILO_rf == 2, "reference did not isolate the top eigenvalue")
    call assert(any(abs(SCALE_rf - 1.0_wp) > 0.0_wp), "reference did not scale")

    ! Test mfi interface
    A_mfi = A
    call mfi_cgebal(A_mfi, ilo=ILO_mfi, ihi=IHI_mfi, scale=SCALE_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                ILO_mfi == ILO_rf .and. IHI_mfi == IHI_rf .and. &
                all(abs(SCALE_mfi - SCALE_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_cgebal")

    ! Generic entry, scale omitted, job='N' leaves A unchanged
    A_mfi = A
    call mfi_gebal(A_mfi, job='N', info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(A_mfi - A) < sqrt(epsilon(1.0_wp))), &
                "job='N' should not modify A for mfi_gebal")

    ! Every job mode agrees with the reference
    block
        complex(REAL32) :: A_j(N,N), A_j_rf(N,N)
        real(REAL32) :: S_j(N), S_j_rf(N)
        integer :: IL_j, IH_j, IL_j_rf, IH_j_rf, info_j, k
        character :: job
        do k = 1, 4
            job = 'NPSB'(k:k)
            A_j_rf = A
            call cgebal(job, N, A_j_rf, N, IL_j_rf, IH_j_rf, S_j_rf, info_j)
            call assert(info_j == 0, "f77 cgebal failed for job="//job)
            A_j = A
            call mfi_cgebal(A_j, job=job, scale=S_j, ilo=IL_j, ihi=IH_j, info=info_j)
            call assert(info_j == 0 .and. IL_j == IL_j_rf .and. IH_j == IH_j_rf .and. &
                        all(abs(S_j - S_j_rf) < sqrt(epsilon(1.0_wp))) .and. &
                        all(abs(A_j - A_j_rf) < sqrt(epsilon(1.0_wp))), &
                        "job mode differs for mfi_cgebal: "//job)
        end do
    end block

    ! n=0
    block
        complex(REAL32) :: A0(0,0)
        integer :: ilo0, ihi0, info0
        call mfi_cgebal(A0, ilo=ilo0, ihi=ihi0, info=info0)
        call assert(info0 == 0 .and. ilo0 == 1 .and. ihi0 == 0, &
            "n=0 should succeed for mfi_cgebal")
    end block

    ! Short scale must be rejected (outputs stay defined)
    block
        real(REAL32) :: S_bad(1)
        integer :: info0, ilo0, ihi0
        S_bad = 0.0_wp
        A_mfi = A
        call mfi_cgebal(A_mfi, scale=S_bad, ilo=ilo0, ihi=ihi0, info=info0)
        call assert(info0 == -1001 .and. all(A_mfi == A) .and. ilo0 == 1 .and. ihi0 == N, &
            "short scale not rejected cleanly by mfi_cgebal")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zgebal_gpu
    use f77_lapack, only: zgebal
    use mfi_blas
    use mfi_lapack, only: mfi_gebal, mfi_zgebal

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    complex(REAL64) :: A(N,N), A_rf(N,N), A_mfi(N,N)
    real(REAL64) :: SCALE(N), SCALE_rf(N), SCALE_mfi(N)
    integer :: ILO_rf, IHI_rf, ILO_mfi, IHI_mfi, info_rf, info_mfi

    call mfi_force_gpu()

    ! General matrix: isolated eigenvalue at the top (ilo = 2) and a wide
    ! magnitude spread (so balancing actually scales)
    A = 0.0_wp
    A(1,1) = 5.0_wp; A(1,2) = 3.0_wp
    A(2,2) = 1.0e8_wp; A(3,3) = 1.0_wp; A(4,4) = 1.0e-6_wp
    A(2,3) = 1.0e4_wp; A(3,2) = 1.0e-4_wp; A(3,4) = 1.0e2_wp

    ! Test f77 interface
    A_rf = A
    call zgebal('B', N, A_rf, N, ILO_rf, IHI_rf, SCALE_rf, info_rf)
    call assert(info_rf == 0, "f77 zgebal failed")
    call assert(ILO_rf == 2, "reference did not isolate the top eigenvalue")
    call assert(any(abs(SCALE_rf - 1.0_wp) > 0.0_wp), "reference did not scale")

    ! Test mfi interface
    A_mfi = A
    call mfi_zgebal(A_mfi, ilo=ILO_mfi, ihi=IHI_mfi, scale=SCALE_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. &
                ILO_mfi == ILO_rf .and. IHI_mfi == IHI_rf .and. &
                all(abs(SCALE_mfi - SCALE_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_zgebal")

    ! Generic entry, scale omitted, job='N' leaves A unchanged
    A_mfi = A
    call mfi_gebal(A_mfi, job='N', info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(A_mfi - A) < sqrt(epsilon(1.0_wp))), &
                "job='N' should not modify A for mfi_gebal")

    ! Every job mode agrees with the reference
    block
        complex(REAL64) :: A_j(N,N), A_j_rf(N,N)
        real(REAL64) :: S_j(N), S_j_rf(N)
        integer :: IL_j, IH_j, IL_j_rf, IH_j_rf, info_j, k
        character :: job
        do k = 1, 4
            job = 'NPSB'(k:k)
            A_j_rf = A
            call zgebal(job, N, A_j_rf, N, IL_j_rf, IH_j_rf, S_j_rf, info_j)
            call assert(info_j == 0, "f77 zgebal failed for job="//job)
            A_j = A
            call mfi_zgebal(A_j, job=job, scale=S_j, ilo=IL_j, ihi=IH_j, info=info_j)
            call assert(info_j == 0 .and. IL_j == IL_j_rf .and. IH_j == IH_j_rf .and. &
                        all(abs(S_j - S_j_rf) < sqrt(epsilon(1.0_wp))) .and. &
                        all(abs(A_j - A_j_rf) < sqrt(epsilon(1.0_wp))), &
                        "job mode differs for mfi_zgebal: "//job)
        end do
    end block

    ! n=0
    block
        complex(REAL64) :: A0(0,0)
        integer :: ilo0, ihi0, info0
        call mfi_zgebal(A0, ilo=ilo0, ihi=ihi0, info=info0)
        call assert(info0 == 0 .and. ilo0 == 1 .and. ihi0 == 0, &
            "n=0 should succeed for mfi_zgebal")
    end block

    ! Short scale must be rejected (outputs stay defined)
    block
        real(REAL64) :: S_bad(1)
        integer :: info0, ilo0, ihi0
        S_bad = 0.0_wp
        A_mfi = A
        call mfi_zgebal(A_mfi, scale=S_bad, ilo=ilo0, ihi=ihi0, info=info0)
        call assert(info0 == -1001 .and. all(A_mfi == A) .and. ilo0 == 1 .and. ihi0 == N, &
            "short scale not rejected cleanly by mfi_zgebal")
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


