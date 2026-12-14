  program test_ggqrf_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sggqrf, dggqrf, cggqrf, zggqrf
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
 call test_sggqrf_gpu 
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
        "testing [31ms[0m mfi_ggqrf ([32mGPU[0m) against [31msggqrf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dggqrf_gpu 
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
        "testing [32md[0m mfi_ggqrf ([32mGPU[0m) against [32mdggqrf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cggqrf_gpu 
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
        "testing [34mc[0m mfi_ggqrf ([32mGPU[0m) against [34mcggqrf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zggqrf_gpu 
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
        "testing [33mz[0m mfi_ggqrf ([32mGPU[0m) against [33mzggqrf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sggqrf_gpu
    use f77_lapack, only: sggqrf
    use mfi_blas
    use mfi_lapack, only: mfi_ggqrf, mfi_sggqrf

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 5, M = 3, P = 2
    integer, parameter :: KTA = min(N,M), KTB = min(N,P)
    integer, parameter :: BR = N, BC = P
    real(REAL32) :: A(N,M), B(BR,BC)
    real(REAL32) :: A_rf(N,M), B_rf(BR,BC), A_mfi(N,M), B_mfi(BR,BC)
    real(REAL32) :: TAUA_rf(KTA), TAUB_rf(KTB), TAUA_mfi(KTA), TAUB_mfi(KTB)
    real(REAL32), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork, i, j
    character(120) :: msg

    call mfi_force_gpu()

    do j = 1, M
        do i = 1, N
            A(i,j) = real(i + 2*j, wp)
        end do
    end do
    do j = 1, BC
        do i = 1, BR
            B(i,j) = real(i - j, wp)
        end do
    end do

    ! Reference
    A_rf = A
    B_rf = B
    allocate(work(1))
    lwork = -1
    call sggqrf(N, M, P, A_rf, N, TAUA_rf, B_rf, BR, TAUB_rf, work, lwork, info)
    call assert(info == 0, "workspace query failed for sggqrf")
    lwork = max(1, int(real(work(1), wp)))
    deallocate(work)
    allocate(work(lwork))
    A_rf = A
    B_rf = B
    call sggqrf(N, M, P, A_rf, N, TAUA_rf, B_rf, BR, TAUB_rf, work, lwork, info_rf)
    call assert(info_rf == 0, "f77 sggqrf failed")
    deallocate(work)

    ! MFI
    A_mfi = A
    B_mfi = B
    call mfi_sggqrf(A_mfi, B_mfi, TAUA_mfi, TAUB_mfi, info=info_mfi)
    write(msg,'("A=",es10.3," B=",es10.3," TA=",es10.3," TB=",es10.3," di=",i0," dr=",i0)') &
        maxval(abs(A_mfi-A_rf)), maxval(abs(B_mfi-B_rf)), maxval(abs(TAUA_mfi-TAUA_rf)), &
        maxval(abs(TAUB_mfi-TAUB_rf)), info_mfi, info_rf
    call assert(info_mfi == info_rf .and. &
                all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(TAUA_mfi - TAUA_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(TAUB_mfi - TAUB_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_sggqrf: "//msg)

    ! Short tau buffers are rejected
    block
        real(REAL32) :: TAU_short(0)
        integer :: info0
        A_mfi = A
        B_mfi = B
        call mfi_sggqrf(A_mfi, B_mfi, taua=TAU_short, info=info0)
        call assert(info0 == -1001 .and. all(A_mfi == A) .and. all(B_mfi == B), &
            "short taua not rejected by mfi_sggqrf")
        A_mfi = A
        B_mfi = B
        call mfi_sggqrf(A_mfi, B_mfi, taub=TAU_short, info=info0)
        call assert(info0 == -1001 .and. all(A_mfi == A) .and. all(B_mfi == B), &
            "short taub not rejected by mfi_sggqrf")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dggqrf_gpu
    use f77_lapack, only: dggqrf
    use mfi_blas
    use mfi_lapack, only: mfi_ggqrf, mfi_dggqrf

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 5, M = 3, P = 2
    integer, parameter :: KTA = min(N,M), KTB = min(N,P)
    integer, parameter :: BR = N, BC = P
    real(REAL64) :: A(N,M), B(BR,BC)
    real(REAL64) :: A_rf(N,M), B_rf(BR,BC), A_mfi(N,M), B_mfi(BR,BC)
    real(REAL64) :: TAUA_rf(KTA), TAUB_rf(KTB), TAUA_mfi(KTA), TAUB_mfi(KTB)
    real(REAL64), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork, i, j
    character(120) :: msg

    call mfi_force_gpu()

    do j = 1, M
        do i = 1, N
            A(i,j) = real(i + 2*j, wp)
        end do
    end do
    do j = 1, BC
        do i = 1, BR
            B(i,j) = real(i - j, wp)
        end do
    end do

    ! Reference
    A_rf = A
    B_rf = B
    allocate(work(1))
    lwork = -1
    call dggqrf(N, M, P, A_rf, N, TAUA_rf, B_rf, BR, TAUB_rf, work, lwork, info)
    call assert(info == 0, "workspace query failed for dggqrf")
    lwork = max(1, int(real(work(1), wp)))
    deallocate(work)
    allocate(work(lwork))
    A_rf = A
    B_rf = B
    call dggqrf(N, M, P, A_rf, N, TAUA_rf, B_rf, BR, TAUB_rf, work, lwork, info_rf)
    call assert(info_rf == 0, "f77 dggqrf failed")
    deallocate(work)

    ! MFI
    A_mfi = A
    B_mfi = B
    call mfi_dggqrf(A_mfi, B_mfi, TAUA_mfi, TAUB_mfi, info=info_mfi)
    write(msg,'("A=",es10.3," B=",es10.3," TA=",es10.3," TB=",es10.3," di=",i0," dr=",i0)') &
        maxval(abs(A_mfi-A_rf)), maxval(abs(B_mfi-B_rf)), maxval(abs(TAUA_mfi-TAUA_rf)), &
        maxval(abs(TAUB_mfi-TAUB_rf)), info_mfi, info_rf
    call assert(info_mfi == info_rf .and. &
                all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(TAUA_mfi - TAUA_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(TAUB_mfi - TAUB_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dggqrf: "//msg)

    ! Short tau buffers are rejected
    block
        real(REAL64) :: TAU_short(0)
        integer :: info0
        A_mfi = A
        B_mfi = B
        call mfi_dggqrf(A_mfi, B_mfi, taua=TAU_short, info=info0)
        call assert(info0 == -1001 .and. all(A_mfi == A) .and. all(B_mfi == B), &
            "short taua not rejected by mfi_dggqrf")
        A_mfi = A
        B_mfi = B
        call mfi_dggqrf(A_mfi, B_mfi, taub=TAU_short, info=info0)
        call assert(info0 == -1001 .and. all(A_mfi == A) .and. all(B_mfi == B), &
            "short taub not rejected by mfi_dggqrf")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_cggqrf_gpu
    use f77_lapack, only: cggqrf
    use mfi_blas
    use mfi_lapack, only: mfi_ggqrf, mfi_cggqrf

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 5, M = 3, P = 2
    integer, parameter :: KTA = min(N,M), KTB = min(N,P)
    integer, parameter :: BR = N, BC = P
    complex(REAL32) :: A(N,M), B(BR,BC)
    complex(REAL32) :: A_rf(N,M), B_rf(BR,BC), A_mfi(N,M), B_mfi(BR,BC)
    complex(REAL32) :: TAUA_rf(KTA), TAUB_rf(KTB), TAUA_mfi(KTA), TAUB_mfi(KTB)
    complex(REAL32), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork, i, j
    character(120) :: msg

    call mfi_force_gpu()

    do j = 1, M
        do i = 1, N
            A(i,j) = cmplx(real(i + 2*j, wp), real(i - j, wp), wp)
        end do
    end do
    do j = 1, BC
        do i = 1, BR
            B(i,j) = cmplx(real(i - j, wp), -real(i + j, wp), wp)
        end do
    end do

    ! Reference
    A_rf = A
    B_rf = B
    allocate(work(1))
    lwork = -1
    call cggqrf(N, M, P, A_rf, N, TAUA_rf, B_rf, BR, TAUB_rf, work, lwork, info)
    call assert(info == 0, "workspace query failed for cggqrf")
    lwork = max(1, int(real(work(1), wp)))
    deallocate(work)
    allocate(work(lwork))
    A_rf = A
    B_rf = B
    call cggqrf(N, M, P, A_rf, N, TAUA_rf, B_rf, BR, TAUB_rf, work, lwork, info_rf)
    call assert(info_rf == 0, "f77 cggqrf failed")
    deallocate(work)

    ! MFI
    A_mfi = A
    B_mfi = B
    call mfi_cggqrf(A_mfi, B_mfi, TAUA_mfi, TAUB_mfi, info=info_mfi)
    write(msg,'("A=",es10.3," B=",es10.3," TA=",es10.3," TB=",es10.3," di=",i0," dr=",i0)') &
        maxval(abs(A_mfi-A_rf)), maxval(abs(B_mfi-B_rf)), maxval(abs(TAUA_mfi-TAUA_rf)), &
        maxval(abs(TAUB_mfi-TAUB_rf)), info_mfi, info_rf
    call assert(info_mfi == info_rf .and. &
                all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(TAUA_mfi - TAUA_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(TAUB_mfi - TAUB_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_cggqrf: "//msg)

    ! Short tau buffers are rejected
    block
        complex(REAL32) :: TAU_short(0)
        integer :: info0
        A_mfi = A
        B_mfi = B
        call mfi_cggqrf(A_mfi, B_mfi, taua=TAU_short, info=info0)
        call assert(info0 == -1001 .and. all(A_mfi == A) .and. all(B_mfi == B), &
            "short taua not rejected by mfi_cggqrf")
        A_mfi = A
        B_mfi = B
        call mfi_cggqrf(A_mfi, B_mfi, taub=TAU_short, info=info0)
        call assert(info0 == -1001 .and. all(A_mfi == A) .and. all(B_mfi == B), &
            "short taub not rejected by mfi_cggqrf")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zggqrf_gpu
    use f77_lapack, only: zggqrf
    use mfi_blas
    use mfi_lapack, only: mfi_ggqrf, mfi_zggqrf

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 5, M = 3, P = 2
    integer, parameter :: KTA = min(N,M), KTB = min(N,P)
    integer, parameter :: BR = N, BC = P
    complex(REAL64) :: A(N,M), B(BR,BC)
    complex(REAL64) :: A_rf(N,M), B_rf(BR,BC), A_mfi(N,M), B_mfi(BR,BC)
    complex(REAL64) :: TAUA_rf(KTA), TAUB_rf(KTB), TAUA_mfi(KTA), TAUB_mfi(KTB)
    complex(REAL64), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork, i, j
    character(120) :: msg

    call mfi_force_gpu()

    do j = 1, M
        do i = 1, N
            A(i,j) = cmplx(real(i + 2*j, wp), real(i - j, wp), wp)
        end do
    end do
    do j = 1, BC
        do i = 1, BR
            B(i,j) = cmplx(real(i - j, wp), -real(i + j, wp), wp)
        end do
    end do

    ! Reference
    A_rf = A
    B_rf = B
    allocate(work(1))
    lwork = -1
    call zggqrf(N, M, P, A_rf, N, TAUA_rf, B_rf, BR, TAUB_rf, work, lwork, info)
    call assert(info == 0, "workspace query failed for zggqrf")
    lwork = max(1, int(real(work(1), wp)))
    deallocate(work)
    allocate(work(lwork))
    A_rf = A
    B_rf = B
    call zggqrf(N, M, P, A_rf, N, TAUA_rf, B_rf, BR, TAUB_rf, work, lwork, info_rf)
    call assert(info_rf == 0, "f77 zggqrf failed")
    deallocate(work)

    ! MFI
    A_mfi = A
    B_mfi = B
    call mfi_zggqrf(A_mfi, B_mfi, TAUA_mfi, TAUB_mfi, info=info_mfi)
    write(msg,'("A=",es10.3," B=",es10.3," TA=",es10.3," TB=",es10.3," di=",i0," dr=",i0)') &
        maxval(abs(A_mfi-A_rf)), maxval(abs(B_mfi-B_rf)), maxval(abs(TAUA_mfi-TAUA_rf)), &
        maxval(abs(TAUB_mfi-TAUB_rf)), info_mfi, info_rf
    call assert(info_mfi == info_rf .and. &
                all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(B_mfi - B_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(TAUA_mfi - TAUA_rf) < sqrt(epsilon(1.0_wp))) .and. &
                all(abs(TAUB_mfi - TAUB_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_zggqrf: "//msg)

    ! Short tau buffers are rejected
    block
        complex(REAL64) :: TAU_short(0)
        integer :: info0
        A_mfi = A
        B_mfi = B
        call mfi_zggqrf(A_mfi, B_mfi, taua=TAU_short, info=info0)
        call assert(info0 == -1001 .and. all(A_mfi == A) .and. all(B_mfi == B), &
            "short taua not rejected by mfi_zggqrf")
        A_mfi = A
        B_mfi = B
        call mfi_zggqrf(A_mfi, B_mfi, taub=TAU_short, info=info0)
        call assert(info0 == -1001 .and. all(A_mfi == A) .and. all(B_mfi == B), &
            "short taub not rejected by mfi_zggqrf")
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


