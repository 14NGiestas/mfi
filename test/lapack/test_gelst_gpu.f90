  program test_gelst_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sgelst, dgelst, cgelst, zgelst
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
 call test_sgelst_gpu 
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
        "testing [31ms[0m mfi_gelst ([32mGPU[0m) against [31msgelst[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dgelst_gpu 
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
        "testing [32md[0m mfi_gelst ([32mGPU[0m) against [32mdgelst[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cgelst_gpu 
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
        "testing [34mc[0m mfi_gelst ([32mGPU[0m) against [34mcgelst[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zgelst_gpu 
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
        "testing [33mz[0m mfi_gelst ([32mGPU[0m) against [33mzgelst[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sgelst_gpu
    use mfi_blas
    integer, parameter :: wp = REAL32
    real(REAL32) :: A_od(4,2), B_od(4,1)
    real(REAL32) :: A_ud(2,4), B_ud(4,1)

    call mfi_force_gpu()

    ! Overdetermined system (QR path), TRANS='N'
    A_od = reshape([1.0_wp, 3.0_wp, 5.0_wp, 7.0_wp, &
                    2.0_wp, 4.0_wp, 6.0_wp, 8.0_wp], [4,2])
    B_od = reshape([1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp], [4,1])
    call check_gels_sgelst(A_od, B_od, 'N')

    ! Transpose (real) / conjugate-transpose (complex): LQ path for M > N
    call check_gels_sgelst(A_od, B_od, 'T')

    ! Underdetermined system (LQ path), B has max(M,N) rows
    A_ud = reshape([1.0_wp, 2.0_wp, &
                    3.0_wp, 4.0_wp, &
                    5.0_wp, 6.0_wp, &
                    7.0_wp, 8.0_wp], [2,4])
    B_ud = reshape([1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp], [4,1])
    call check_gels_sgelst(A_ud, B_ud, 'N')

    call mfi_force_cpu()
end subroutine

subroutine check_gels_sgelst(A, B, trans)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: A(:,:)
    real(REAL32), intent(in) :: B(:,:)
    character, intent(in) :: trans
    real(REAL32) :: A_in(size(A,1),size(A,2)), B_in(size(B,1),size(B,2)), B_rf(size(B,1),size(B,2))
    real(REAL32), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork, m, n, nrhs, lda, ldb

    m = size(A,1)
    n = size(A,2)
    nrhs = size(B,2)
    lda = max(1,m)
    ldb = max(1,size(B,1))

    ! Reference f77 call: workspace query, then actual call
    A_in = A
    B_in = B
    allocate(work(1))
    lwork = -1
    call sgelst(trans, m, n, nrhs, A_in, lda, B_in, ldb, work, lwork, info)
    call assert(info == 0, "workspace query failed for sgelst")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    B_in = B
    call sgelst(trans, m, n, nrhs, A_in, lda, B_in, ldb, work, lwork, info)
    B_rf = B_in
    info_rf = info
    deallocate(work)
    call assert(info_rf == 0, "f77 sgelst failed")

    ! Test mfi interface (short form)
    A_in = A
    B_in = B
    call mfi_sgelst(A_in, B_in, trans=trans, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_sgelst")

    ! Test mfi interface (full form)
    A_in = A
    B_in = B
    call mfi_gelst(A_in, B_in, trans=trans, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_gelst")

    ! Undersized B must be rejected without touching A or B
    block
        real(REAL32) :: A_bad(size(A,1),size(A,2)), B_bad(size(B,1)-1,size(B,2))
        integer :: info_bad
        A_bad = A
        B_bad = 0.0_wp
        call mfi_sgelst(A_bad, B_bad, trans=trans, info=info_bad)
        call assert(info_bad == -1001 .and. all(A_bad == A) .and. all(B_bad == 0.0_wp), &
            "undersized b not rejected by mfi_sgelst")
    end block
end subroutine
subroutine test_dgelst_gpu
    use mfi_blas
    integer, parameter :: wp = REAL64
    real(REAL64) :: A_od(4,2), B_od(4,1)
    real(REAL64) :: A_ud(2,4), B_ud(4,1)

    call mfi_force_gpu()

    ! Overdetermined system (QR path), TRANS='N'
    A_od = reshape([1.0_wp, 3.0_wp, 5.0_wp, 7.0_wp, &
                    2.0_wp, 4.0_wp, 6.0_wp, 8.0_wp], [4,2])
    B_od = reshape([1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp], [4,1])
    call check_gels_dgelst(A_od, B_od, 'N')

    ! Transpose (real) / conjugate-transpose (complex): LQ path for M > N
    call check_gels_dgelst(A_od, B_od, 'T')

    ! Underdetermined system (LQ path), B has max(M,N) rows
    A_ud = reshape([1.0_wp, 2.0_wp, &
                    3.0_wp, 4.0_wp, &
                    5.0_wp, 6.0_wp, &
                    7.0_wp, 8.0_wp], [2,4])
    B_ud = reshape([1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp], [4,1])
    call check_gels_dgelst(A_ud, B_ud, 'N')

    call mfi_force_cpu()
end subroutine

subroutine check_gels_dgelst(A, B, trans)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: A(:,:)
    real(REAL64), intent(in) :: B(:,:)
    character, intent(in) :: trans
    real(REAL64) :: A_in(size(A,1),size(A,2)), B_in(size(B,1),size(B,2)), B_rf(size(B,1),size(B,2))
    real(REAL64), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork, m, n, nrhs, lda, ldb

    m = size(A,1)
    n = size(A,2)
    nrhs = size(B,2)
    lda = max(1,m)
    ldb = max(1,size(B,1))

    ! Reference f77 call: workspace query, then actual call
    A_in = A
    B_in = B
    allocate(work(1))
    lwork = -1
    call dgelst(trans, m, n, nrhs, A_in, lda, B_in, ldb, work, lwork, info)
    call assert(info == 0, "workspace query failed for dgelst")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    B_in = B
    call dgelst(trans, m, n, nrhs, A_in, lda, B_in, ldb, work, lwork, info)
    B_rf = B_in
    info_rf = info
    deallocate(work)
    call assert(info_rf == 0, "f77 dgelst failed")

    ! Test mfi interface (short form)
    A_in = A
    B_in = B
    call mfi_dgelst(A_in, B_in, trans=trans, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dgelst")

    ! Test mfi interface (full form)
    A_in = A
    B_in = B
    call mfi_gelst(A_in, B_in, trans=trans, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_gelst")

    ! Undersized B must be rejected without touching A or B
    block
        real(REAL64) :: A_bad(size(A,1),size(A,2)), B_bad(size(B,1)-1,size(B,2))
        integer :: info_bad
        A_bad = A
        B_bad = 0.0_wp
        call mfi_dgelst(A_bad, B_bad, trans=trans, info=info_bad)
        call assert(info_bad == -1001 .and. all(A_bad == A) .and. all(B_bad == 0.0_wp), &
            "undersized b not rejected by mfi_dgelst")
    end block
end subroutine
subroutine test_cgelst_gpu
    use mfi_blas
    integer, parameter :: wp = REAL32
    complex(REAL32) :: A_od(4,2), B_od(4,1)
    complex(REAL32) :: A_ud(2,4), B_ud(4,1)

    call mfi_force_gpu()

    ! Overdetermined system (QR path), TRANS='N'
    A_od = reshape([1.0_wp, 3.0_wp, 5.0_wp, 7.0_wp, &
                    2.0_wp, 4.0_wp, 6.0_wp, 8.0_wp], [4,2])
    B_od = reshape([1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp], [4,1])
    call check_gels_cgelst(A_od, B_od, 'N')

    ! Transpose (real) / conjugate-transpose (complex): LQ path for M > N
    call check_gels_cgelst(A_od, B_od, 'C')

    ! Underdetermined system (LQ path), B has max(M,N) rows
    A_ud = reshape([1.0_wp, 2.0_wp, &
                    3.0_wp, 4.0_wp, &
                    5.0_wp, 6.0_wp, &
                    7.0_wp, 8.0_wp], [2,4])
    B_ud = reshape([1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp], [4,1])
    call check_gels_cgelst(A_ud, B_ud, 'N')

    call mfi_force_cpu()
end subroutine

subroutine check_gels_cgelst(A, B, trans)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: A(:,:)
    complex(REAL32), intent(in) :: B(:,:)
    character, intent(in) :: trans
    complex(REAL32) :: A_in(size(A,1),size(A,2)), B_in(size(B,1),size(B,2)), B_rf(size(B,1),size(B,2))
    complex(REAL32), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork, m, n, nrhs, lda, ldb

    m = size(A,1)
    n = size(A,2)
    nrhs = size(B,2)
    lda = max(1,m)
    ldb = max(1,size(B,1))

    ! Reference f77 call: workspace query, then actual call
    A_in = A
    B_in = B
    allocate(work(1))
    lwork = -1
    call cgelst(trans, m, n, nrhs, A_in, lda, B_in, ldb, work, lwork, info)
    call assert(info == 0, "workspace query failed for cgelst")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    B_in = B
    call cgelst(trans, m, n, nrhs, A_in, lda, B_in, ldb, work, lwork, info)
    B_rf = B_in
    info_rf = info
    deallocate(work)
    call assert(info_rf == 0, "f77 cgelst failed")

    ! Test mfi interface (short form)
    A_in = A
    B_in = B
    call mfi_cgelst(A_in, B_in, trans=trans, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_cgelst")

    ! Test mfi interface (full form)
    A_in = A
    B_in = B
    call mfi_gelst(A_in, B_in, trans=trans, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_gelst")

    ! Undersized B must be rejected without touching A or B
    block
        complex(REAL32) :: A_bad(size(A,1),size(A,2)), B_bad(size(B,1)-1,size(B,2))
        integer :: info_bad
        A_bad = A
        B_bad = 0.0_wp
        call mfi_cgelst(A_bad, B_bad, trans=trans, info=info_bad)
        call assert(info_bad == -1001 .and. all(A_bad == A) .and. all(B_bad == 0.0_wp), &
            "undersized b not rejected by mfi_cgelst")
    end block
end subroutine
subroutine test_zgelst_gpu
    use mfi_blas
    integer, parameter :: wp = REAL64
    complex(REAL64) :: A_od(4,2), B_od(4,1)
    complex(REAL64) :: A_ud(2,4), B_ud(4,1)

    call mfi_force_gpu()

    ! Overdetermined system (QR path), TRANS='N'
    A_od = reshape([1.0_wp, 3.0_wp, 5.0_wp, 7.0_wp, &
                    2.0_wp, 4.0_wp, 6.0_wp, 8.0_wp], [4,2])
    B_od = reshape([1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp], [4,1])
    call check_gels_zgelst(A_od, B_od, 'N')

    ! Transpose (real) / conjugate-transpose (complex): LQ path for M > N
    call check_gels_zgelst(A_od, B_od, 'C')

    ! Underdetermined system (LQ path), B has max(M,N) rows
    A_ud = reshape([1.0_wp, 2.0_wp, &
                    3.0_wp, 4.0_wp, &
                    5.0_wp, 6.0_wp, &
                    7.0_wp, 8.0_wp], [2,4])
    B_ud = reshape([1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp], [4,1])
    call check_gels_zgelst(A_ud, B_ud, 'N')

    call mfi_force_cpu()
end subroutine

subroutine check_gels_zgelst(A, B, trans)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: A(:,:)
    complex(REAL64), intent(in) :: B(:,:)
    character, intent(in) :: trans
    complex(REAL64) :: A_in(size(A,1),size(A,2)), B_in(size(B,1),size(B,2)), B_rf(size(B,1),size(B,2))
    complex(REAL64), allocatable :: work(:)
    integer :: info, info_rf, info_mfi, lwork, m, n, nrhs, lda, ldb

    m = size(A,1)
    n = size(A,2)
    nrhs = size(B,2)
    lda = max(1,m)
    ldb = max(1,size(B,1))

    ! Reference f77 call: workspace query, then actual call
    A_in = A
    B_in = B
    allocate(work(1))
    lwork = -1
    call zgelst(trans, m, n, nrhs, A_in, lda, B_in, ldb, work, lwork, info)
    call assert(info == 0, "workspace query failed for zgelst")
    lwork = int(real(work(1), wp))
    deallocate(work)
    allocate(work(max(1, lwork)))
    A_in = A
    B_in = B
    call zgelst(trans, m, n, nrhs, A_in, lda, B_in, ldb, work, lwork, info)
    B_rf = B_in
    info_rf = info
    deallocate(work)
    call assert(info_rf == 0, "f77 zgelst failed")

    ! Test mfi interface (short form)
    A_in = A
    B_in = B
    call mfi_zgelst(A_in, B_in, trans=trans, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_zgelst")

    ! Test mfi interface (full form)
    A_in = A
    B_in = B
    call mfi_gelst(A_in, B_in, trans=trans, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(B_in - B_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_gelst")

    ! Undersized B must be rejected without touching A or B
    block
        complex(REAL64) :: A_bad(size(A,1),size(A,2)), B_bad(size(B,1)-1,size(B,2))
        integer :: info_bad
        A_bad = A
        B_bad = 0.0_wp
        call mfi_zgelst(A_bad, B_bad, trans=trans, info=info_bad)
        call assert(info_bad == -1001 .and. all(A_bad == A) .and. all(B_bad == 0.0_wp), &
            "undersized b not rejected by mfi_zgelst")
    end block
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


