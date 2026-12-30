  program test_ggbal_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sggbal, dggbal, cggbal, zggbal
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
 call test_sggbal_gpu 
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
        "testing [31ms[0m mfi_ggbal ([32mGPU[0m) against [31msggbal[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dggbal_gpu 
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
        "testing [32md[0m mfi_ggbal ([32mGPU[0m) against [32mdggbal[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cggbal_gpu 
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
        "testing [34mc[0m mfi_ggbal ([32mGPU[0m) against [34mcggbal[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zggbal_gpu 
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
        "testing [33mz[0m mfi_ggbal ([32mGPU[0m) against [33mzggbal[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sggbal_gpu
    use f77_lapack, only: sggbal
    use mfi_blas
    use mfi_lapack, only: mfi_ggbal, mfi_sggbal

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    real(REAL32) :: A(N,N), B(N,N), A_rf(N,N), B_rf(N,N), A_mfi(N,N), B_mfi(N,N)
    real(wp) :: LS(N), RS(N), LS_rf(N), RS_rf(N), WORK(6*N)
    integer :: ILO_rf, IHI_rf, ILO_mfi, IHI_mfi, info_rf, info_mfi

    call mfi_force_gpu()

    A = 0.0_wp; B = 0.0_wp
    A(1,1)=1.0_wp; A(1,2)=2.0_wp; A(2,2)=4.0_wp; A(2,3)=1.0_wp; A(3,3)=3.0_wp
    B(1,1)=2.0_wp; B(2,2)=1.0_wp; B(3,3)=5.0_wp

    A_rf=A; B_rf=B
    call sggbal('B', N, A_rf, N, B_rf, N, ILO_rf, IHI_rf, LS_rf, RS_rf, WORK, info_rf)
    call assert(info_rf == 0, "f77 sggbal failed")

    A_mfi=A; B_mfi=B
    call mfi_sggbal(A_mfi, B_mfi, lscale=LS, rscale=RS, ilo=ILO_mfi, ihi=IHI_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. ILO_mfi == ILO_rf .and. IHI_mfi == IHI_rf, &
        "ilo/ihi mismatch mfi_sggbal")
    call assert(all(abs(LS-LS_rf) < sqrt(epsilon(1.0_wp))) .and. all(abs(RS-RS_rf) < sqrt(epsilon(1.0_wp))), &
        "scale mismatch mfi_sggbal")
    call assert(all(abs(A_mfi-A_rf) < 100*epsilon(1.0_wp)*max(1.0_wp,abs(A_rf))) .and. &
                all(abs(B_mfi-B_rf) < 100*epsilon(1.0_wp)*max(1.0_wp,abs(B_rf))), &
        "A/B mismatch mfi_sggbal")

    ! job='N' leaves A,B unchanged
    A_mfi=A; B_mfi=B
    call mfi_ggbal(A_mfi, B_mfi, job='N', info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(A_mfi-A) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(B_mfi-B) < sqrt(epsilon(1.0_wp))), "job='N' should not modify A/B")

    ! all job modes agree with reference
    block
        real(REAL32) :: Aj(N,N), Bj(N,N), Ajr(N,N), Bjr(N,N)
        real(wp) :: LSj(N), RSj(N), LSjr(N), RSjr(N)
        integer :: iloj, ihij, ilojr, ihijr, infoj, k
        character :: job
        do k = 1, 4
            job = 'NPSB'(k:k)
            Ajr=A; Bjr=B
            call sggbal(job, N, Ajr, N, Bjr, N, ilojr, ihijr, LSjr, RSjr, WORK, infoj)
            call assert(infoj == 0, "f77 sggbal failed for job="//job)
            Aj=A; Bj=B
            call mfi_sggbal(Aj, Bj, job=job, lscale=LSj, rscale=RSj, ilo=iloj, ihi=ihij, info=infoj)
            call assert(infoj == 0 .and. iloj == ilojr .and. ihij == ihijr, "ilo/ihi mismatch for job="//job)
            call assert(all(abs(LSj-LSjr) < sqrt(epsilon(1.0_wp))) .and. all(abs(RSj-RSjr) < sqrt(epsilon(1.0_wp))), &
                "scale mismatch for job="//job)
            call assert(all(abs(Aj-Ajr) < 100*epsilon(1.0_wp)*max(1.0_wp,abs(Ajr))) .and. &
                        all(abs(Bj-Bjr) < 100*epsilon(1.0_wp)*max(1.0_wp,abs(Bjr))), "A/B mismatch for job="//job)
        end do
    end block

    ! n=0
    block
        real(REAL32) :: A0(0,0), B0(0,0)
        integer :: ilo0, ihi0, info0
        call mfi_sggbal(A0, B0, ilo=ilo0, ihi=ihi0, info=info0)
        call assert(info0 == 0 .and. ilo0 == 1 .and. ihi0 == 0, "n=0 should succeed for mfi_sggbal")
    end block

    ! short lscale/rscale rejected
    block
        real(wp) :: Sbad(1)
        real(REAL32) :: A2(N,N), B2(N,N)
        integer :: ilo0, ihi0, info0
        Sbad = 0.0_wp; A2=A; B2=B
        call mfi_sggbal(A2, B2, lscale=Sbad, ilo=ilo0, ihi=ihi0, info=info0)
        call assert(info0 == -1001 .and. all(A2 == A) .and. all(B2 == B) .and. ilo0 == 1 .and. ihi0 == N, &
            "short lscale not rejected by mfi_sggbal")
        A2=A; B2=B
        call mfi_sggbal(A2, B2, rscale=Sbad, ilo=ilo0, ihi=ihi0, info=info0)
        call assert(info0 == -1001 .and. all(A2 == A) .and. all(B2 == B) .and. ilo0 == 1 .and. ihi0 == N, &
            "short rscale not rejected by mfi_sggbal")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dggbal_gpu
    use f77_lapack, only: dggbal
    use mfi_blas
    use mfi_lapack, only: mfi_ggbal, mfi_dggbal

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    real(REAL64) :: A(N,N), B(N,N), A_rf(N,N), B_rf(N,N), A_mfi(N,N), B_mfi(N,N)
    real(wp) :: LS(N), RS(N), LS_rf(N), RS_rf(N), WORK(6*N)
    integer :: ILO_rf, IHI_rf, ILO_mfi, IHI_mfi, info_rf, info_mfi

    call mfi_force_gpu()

    A = 0.0_wp; B = 0.0_wp
    A(1,1)=1.0_wp; A(1,2)=2.0_wp; A(2,2)=4.0_wp; A(2,3)=1.0_wp; A(3,3)=3.0_wp
    B(1,1)=2.0_wp; B(2,2)=1.0_wp; B(3,3)=5.0_wp

    A_rf=A; B_rf=B
    call dggbal('B', N, A_rf, N, B_rf, N, ILO_rf, IHI_rf, LS_rf, RS_rf, WORK, info_rf)
    call assert(info_rf == 0, "f77 dggbal failed")

    A_mfi=A; B_mfi=B
    call mfi_dggbal(A_mfi, B_mfi, lscale=LS, rscale=RS, ilo=ILO_mfi, ihi=IHI_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. ILO_mfi == ILO_rf .and. IHI_mfi == IHI_rf, &
        "ilo/ihi mismatch mfi_dggbal")
    call assert(all(abs(LS-LS_rf) < sqrt(epsilon(1.0_wp))) .and. all(abs(RS-RS_rf) < sqrt(epsilon(1.0_wp))), &
        "scale mismatch mfi_dggbal")
    call assert(all(abs(A_mfi-A_rf) < 100*epsilon(1.0_wp)*max(1.0_wp,abs(A_rf))) .and. &
                all(abs(B_mfi-B_rf) < 100*epsilon(1.0_wp)*max(1.0_wp,abs(B_rf))), &
        "A/B mismatch mfi_dggbal")

    ! job='N' leaves A,B unchanged
    A_mfi=A; B_mfi=B
    call mfi_ggbal(A_mfi, B_mfi, job='N', info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(A_mfi-A) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(B_mfi-B) < sqrt(epsilon(1.0_wp))), "job='N' should not modify A/B")

    ! all job modes agree with reference
    block
        real(REAL64) :: Aj(N,N), Bj(N,N), Ajr(N,N), Bjr(N,N)
        real(wp) :: LSj(N), RSj(N), LSjr(N), RSjr(N)
        integer :: iloj, ihij, ilojr, ihijr, infoj, k
        character :: job
        do k = 1, 4
            job = 'NPSB'(k:k)
            Ajr=A; Bjr=B
            call dggbal(job, N, Ajr, N, Bjr, N, ilojr, ihijr, LSjr, RSjr, WORK, infoj)
            call assert(infoj == 0, "f77 dggbal failed for job="//job)
            Aj=A; Bj=B
            call mfi_dggbal(Aj, Bj, job=job, lscale=LSj, rscale=RSj, ilo=iloj, ihi=ihij, info=infoj)
            call assert(infoj == 0 .and. iloj == ilojr .and. ihij == ihijr, "ilo/ihi mismatch for job="//job)
            call assert(all(abs(LSj-LSjr) < sqrt(epsilon(1.0_wp))) .and. all(abs(RSj-RSjr) < sqrt(epsilon(1.0_wp))), &
                "scale mismatch for job="//job)
            call assert(all(abs(Aj-Ajr) < 100*epsilon(1.0_wp)*max(1.0_wp,abs(Ajr))) .and. &
                        all(abs(Bj-Bjr) < 100*epsilon(1.0_wp)*max(1.0_wp,abs(Bjr))), "A/B mismatch for job="//job)
        end do
    end block

    ! n=0
    block
        real(REAL64) :: A0(0,0), B0(0,0)
        integer :: ilo0, ihi0, info0
        call mfi_dggbal(A0, B0, ilo=ilo0, ihi=ihi0, info=info0)
        call assert(info0 == 0 .and. ilo0 == 1 .and. ihi0 == 0, "n=0 should succeed for mfi_dggbal")
    end block

    ! short lscale/rscale rejected
    block
        real(wp) :: Sbad(1)
        real(REAL64) :: A2(N,N), B2(N,N)
        integer :: ilo0, ihi0, info0
        Sbad = 0.0_wp; A2=A; B2=B
        call mfi_dggbal(A2, B2, lscale=Sbad, ilo=ilo0, ihi=ihi0, info=info0)
        call assert(info0 == -1001 .and. all(A2 == A) .and. all(B2 == B) .and. ilo0 == 1 .and. ihi0 == N, &
            "short lscale not rejected by mfi_dggbal")
        A2=A; B2=B
        call mfi_dggbal(A2, B2, rscale=Sbad, ilo=ilo0, ihi=ihi0, info=info0)
        call assert(info0 == -1001 .and. all(A2 == A) .and. all(B2 == B) .and. ilo0 == 1 .and. ihi0 == N, &
            "short rscale not rejected by mfi_dggbal")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_cggbal_gpu
    use f77_lapack, only: cggbal
    use mfi_blas
    use mfi_lapack, only: mfi_ggbal, mfi_cggbal

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    complex(REAL32) :: A(N,N), B(N,N), A_rf(N,N), B_rf(N,N), A_mfi(N,N), B_mfi(N,N)
    real(wp) :: LS(N), RS(N), LS_rf(N), RS_rf(N), WORK(6*N)
    integer :: ILO_rf, IHI_rf, ILO_mfi, IHI_mfi, info_rf, info_mfi

    call mfi_force_gpu()

    A = 0.0_wp; B = 0.0_wp
    A(1,1)=1.0_wp; A(1,2)=2.0_wp; A(2,2)=4.0_wp; A(2,3)=1.0_wp; A(3,3)=3.0_wp
    B(1,1)=2.0_wp; B(2,2)=1.0_wp; B(3,3)=5.0_wp
    A(1,2)=cmplx(2.0_wp,0.5_wp,wp)
    B(3,3)=cmplx(5.0_wp,-1.0_wp,wp)

    A_rf=A; B_rf=B
    call cggbal('B', N, A_rf, N, B_rf, N, ILO_rf, IHI_rf, LS_rf, RS_rf, WORK, info_rf)
    call assert(info_rf == 0, "f77 cggbal failed")

    A_mfi=A; B_mfi=B
    call mfi_cggbal(A_mfi, B_mfi, lscale=LS, rscale=RS, ilo=ILO_mfi, ihi=IHI_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. ILO_mfi == ILO_rf .and. IHI_mfi == IHI_rf, &
        "ilo/ihi mismatch mfi_cggbal")
    call assert(all(abs(LS-LS_rf) < sqrt(epsilon(1.0_wp))) .and. all(abs(RS-RS_rf) < sqrt(epsilon(1.0_wp))), &
        "scale mismatch mfi_cggbal")
    call assert(all(abs(A_mfi-A_rf) < 100*epsilon(1.0_wp)*max(1.0_wp,abs(A_rf))) .and. &
                all(abs(B_mfi-B_rf) < 100*epsilon(1.0_wp)*max(1.0_wp,abs(B_rf))), &
        "A/B mismatch mfi_cggbal")

    ! job='N' leaves A,B unchanged
    A_mfi=A; B_mfi=B
    call mfi_ggbal(A_mfi, B_mfi, job='N', info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(A_mfi-A) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(B_mfi-B) < sqrt(epsilon(1.0_wp))), "job='N' should not modify A/B")

    ! all job modes agree with reference
    block
        complex(REAL32) :: Aj(N,N), Bj(N,N), Ajr(N,N), Bjr(N,N)
        real(wp) :: LSj(N), RSj(N), LSjr(N), RSjr(N)
        integer :: iloj, ihij, ilojr, ihijr, infoj, k
        character :: job
        do k = 1, 4
            job = 'NPSB'(k:k)
            Ajr=A; Bjr=B
            call cggbal(job, N, Ajr, N, Bjr, N, ilojr, ihijr, LSjr, RSjr, WORK, infoj)
            call assert(infoj == 0, "f77 cggbal failed for job="//job)
            Aj=A; Bj=B
            call mfi_cggbal(Aj, Bj, job=job, lscale=LSj, rscale=RSj, ilo=iloj, ihi=ihij, info=infoj)
            call assert(infoj == 0 .and. iloj == ilojr .and. ihij == ihijr, "ilo/ihi mismatch for job="//job)
            call assert(all(abs(LSj-LSjr) < sqrt(epsilon(1.0_wp))) .and. all(abs(RSj-RSjr) < sqrt(epsilon(1.0_wp))), &
                "scale mismatch for job="//job)
            call assert(all(abs(Aj-Ajr) < 100*epsilon(1.0_wp)*max(1.0_wp,abs(Ajr))) .and. &
                        all(abs(Bj-Bjr) < 100*epsilon(1.0_wp)*max(1.0_wp,abs(Bjr))), "A/B mismatch for job="//job)
        end do
    end block

    ! n=0
    block
        complex(REAL32) :: A0(0,0), B0(0,0)
        integer :: ilo0, ihi0, info0
        call mfi_cggbal(A0, B0, ilo=ilo0, ihi=ihi0, info=info0)
        call assert(info0 == 0 .and. ilo0 == 1 .and. ihi0 == 0, "n=0 should succeed for mfi_cggbal")
    end block

    ! short lscale/rscale rejected
    block
        real(wp) :: Sbad(1)
        complex(REAL32) :: A2(N,N), B2(N,N)
        integer :: ilo0, ihi0, info0
        Sbad = 0.0_wp; A2=A; B2=B
        call mfi_cggbal(A2, B2, lscale=Sbad, ilo=ilo0, ihi=ihi0, info=info0)
        call assert(info0 == -1001 .and. all(A2 == A) .and. all(B2 == B) .and. ilo0 == 1 .and. ihi0 == N, &
            "short lscale not rejected by mfi_cggbal")
        A2=A; B2=B
        call mfi_cggbal(A2, B2, rscale=Sbad, ilo=ilo0, ihi=ihi0, info=info0)
        call assert(info0 == -1001 .and. all(A2 == A) .and. all(B2 == B) .and. ilo0 == 1 .and. ihi0 == N, &
            "short rscale not rejected by mfi_cggbal")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zggbal_gpu
    use f77_lapack, only: zggbal
    use mfi_blas
    use mfi_lapack, only: mfi_ggbal, mfi_zggbal

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    complex(REAL64) :: A(N,N), B(N,N), A_rf(N,N), B_rf(N,N), A_mfi(N,N), B_mfi(N,N)
    real(wp) :: LS(N), RS(N), LS_rf(N), RS_rf(N), WORK(6*N)
    integer :: ILO_rf, IHI_rf, ILO_mfi, IHI_mfi, info_rf, info_mfi

    call mfi_force_gpu()

    A = 0.0_wp; B = 0.0_wp
    A(1,1)=1.0_wp; A(1,2)=2.0_wp; A(2,2)=4.0_wp; A(2,3)=1.0_wp; A(3,3)=3.0_wp
    B(1,1)=2.0_wp; B(2,2)=1.0_wp; B(3,3)=5.0_wp
    A(1,2)=cmplx(2.0_wp,0.5_wp,wp)
    B(3,3)=cmplx(5.0_wp,-1.0_wp,wp)

    A_rf=A; B_rf=B
    call zggbal('B', N, A_rf, N, B_rf, N, ILO_rf, IHI_rf, LS_rf, RS_rf, WORK, info_rf)
    call assert(info_rf == 0, "f77 zggbal failed")

    A_mfi=A; B_mfi=B
    call mfi_zggbal(A_mfi, B_mfi, lscale=LS, rscale=RS, ilo=ILO_mfi, ihi=IHI_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. ILO_mfi == ILO_rf .and. IHI_mfi == IHI_rf, &
        "ilo/ihi mismatch mfi_zggbal")
    call assert(all(abs(LS-LS_rf) < sqrt(epsilon(1.0_wp))) .and. all(abs(RS-RS_rf) < sqrt(epsilon(1.0_wp))), &
        "scale mismatch mfi_zggbal")
    call assert(all(abs(A_mfi-A_rf) < 100*epsilon(1.0_wp)*max(1.0_wp,abs(A_rf))) .and. &
                all(abs(B_mfi-B_rf) < 100*epsilon(1.0_wp)*max(1.0_wp,abs(B_rf))), &
        "A/B mismatch mfi_zggbal")

    ! job='N' leaves A,B unchanged
    A_mfi=A; B_mfi=B
    call mfi_ggbal(A_mfi, B_mfi, job='N', info=info_mfi)
    call assert(info_mfi == 0 .and. all(abs(A_mfi-A) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(B_mfi-B) < sqrt(epsilon(1.0_wp))), "job='N' should not modify A/B")

    ! all job modes agree with reference
    block
        complex(REAL64) :: Aj(N,N), Bj(N,N), Ajr(N,N), Bjr(N,N)
        real(wp) :: LSj(N), RSj(N), LSjr(N), RSjr(N)
        integer :: iloj, ihij, ilojr, ihijr, infoj, k
        character :: job
        do k = 1, 4
            job = 'NPSB'(k:k)
            Ajr=A; Bjr=B
            call zggbal(job, N, Ajr, N, Bjr, N, ilojr, ihijr, LSjr, RSjr, WORK, infoj)
            call assert(infoj == 0, "f77 zggbal failed for job="//job)
            Aj=A; Bj=B
            call mfi_zggbal(Aj, Bj, job=job, lscale=LSj, rscale=RSj, ilo=iloj, ihi=ihij, info=infoj)
            call assert(infoj == 0 .and. iloj == ilojr .and. ihij == ihijr, "ilo/ihi mismatch for job="//job)
            call assert(all(abs(LSj-LSjr) < sqrt(epsilon(1.0_wp))) .and. all(abs(RSj-RSjr) < sqrt(epsilon(1.0_wp))), &
                "scale mismatch for job="//job)
            call assert(all(abs(Aj-Ajr) < 100*epsilon(1.0_wp)*max(1.0_wp,abs(Ajr))) .and. &
                        all(abs(Bj-Bjr) < 100*epsilon(1.0_wp)*max(1.0_wp,abs(Bjr))), "A/B mismatch for job="//job)
        end do
    end block

    ! n=0
    block
        complex(REAL64) :: A0(0,0), B0(0,0)
        integer :: ilo0, ihi0, info0
        call mfi_zggbal(A0, B0, ilo=ilo0, ihi=ihi0, info=info0)
        call assert(info0 == 0 .and. ilo0 == 1 .and. ihi0 == 0, "n=0 should succeed for mfi_zggbal")
    end block

    ! short lscale/rscale rejected
    block
        real(wp) :: Sbad(1)
        complex(REAL64) :: A2(N,N), B2(N,N)
        integer :: ilo0, ihi0, info0
        Sbad = 0.0_wp; A2=A; B2=B
        call mfi_zggbal(A2, B2, lscale=Sbad, ilo=ilo0, ihi=ihi0, info=info0)
        call assert(info0 == -1001 .and. all(A2 == A) .and. all(B2 == B) .and. ilo0 == 1 .and. ihi0 == N, &
            "short lscale not rejected by mfi_zggbal")
        A2=A; B2=B
        call mfi_zggbal(A2, B2, rscale=Sbad, ilo=ilo0, ihi=ihi0, info=info0)
        call assert(info0 == -1001 .and. all(A2 == A) .and. all(B2 == B) .and. ilo0 == 1 .and. ihi0 == N, &
            "short rscale not rejected by mfi_zggbal")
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


