  program test_heevx_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: cheevx, zheevx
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
 call test_cheevx_gpu 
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
        "testing [34mc[0m mfi_heevx ([32mGPU[0m) against [34mcheevx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zheevx_gpu 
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
        "testing [33mz[0m mfi_heevx ([32mGPU[0m) against [33mzheevx[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_cheevx_gpu
    use f77_lapack, only: cheevx, f77_heevx
    use mfi_blas
    use mfi_lapack, only: mfi_heevx, mfi_cheevx


    integer, parameter :: wp = REAL32
    integer, parameter :: N = 3
    complex(REAL32) :: A(N,N), A_in(N,N), A_rf(N,N), Z(N,N), Z_rf(N,N)
    complex(REAL32) :: complex_matrix(N,N)  ! For residual computation
    real(REAL32) :: W(N), W_rf(N)
    real(REAL32) :: abstol
    integer :: info, info_rf, info_mfi
    integer :: m, m_rf
    integer :: i  ! Loop counter for residual computation
    integer, allocatable :: iwork(:), ifail(:), ifail_rf(:)
    complex(REAL32), allocatable :: work(:)
    real(REAL32), allocatable :: rwork(:)
    character :: uplo = 'U'
    integer :: il, iu
    real(REAL32) :: vl, vu
    real(wp) :: eigvec_residual  ! For residual check
    logical :: eigenvalues_reasonable  ! For validation

    ! Initialize test matrix A (Hermitian)
    A(1,1) = cmplx(3.0_wp, 0.0_wp, wp)
    A(1,2) = cmplx(1.0_wp, 0.0_wp, wp)
    A(1,3) = cmplx(1.0_wp, 0.0_wp, wp)
    A(2,1) = cmplx(1.0_wp, 0.0_wp, wp)
    A(2,2) = cmplx(3.0_wp, 0.0_wp, wp)
    A(2,3) = cmplx(1.0_wp, 0.0_wp, wp)
    A(3,1) = cmplx(1.0_wp, 0.0_wp, wp)
    A(3,2) = cmplx(1.0_wp, 0.0_wp, wp)
    A(3,3) = cmplx(1.0_wp, 0.0_wp, wp)

    ! Set parameters for eigenvalue selection - for range='A' (all eigenvalues)
    abstol = 0.0_wp
    ! Use default values for unused range parameters
    il = 1  ! Will be used with range 'I' but not 'A'
    iu = N  ! Will be used with range 'I' but not 'A'
    vl = 0.0_wp  ! Will be used with range 'V' but not 'A'
    vu = 0.0_wp  ! Will be used with range 'V' but not 'A'

    ! Allocate arrays
    allocate(iwork(5*N))
    allocate(ifail(N))
    allocate(ifail_rf(N))

    ! Test f77 interface for cheevx - workspace query and then actual call
    allocate(work(1))
    ! RWORK is not set by the workspace query; heevx requires 7*N
    allocate(rwork(7*N))

    ! Initialize A_in before workspace query
    A_in = A

    ! Workspace query
    call cheevx('V', 'A', uplo, N, A_in, N, vl, vu, il, iu, abstol, m, W, Z, N, &
                 work, -1, rwork, iwork, ifail, info)

    if (info == 0) then
        ! Check that workspace sizes are reasonable before proceeding
        block
            integer :: query_work_size
            query_work_size = int(real(work(1), wp))

            if (size(work) < query_work_size .and. query_work_size > 0) then
                if (allocated(work)) deallocate(work)
                allocate(work(max(1, query_work_size)))
            end if
        end block

        ! Reset inputs and run actual computation
        A_in = A
        call cheevx('V', 'A', uplo, N, A_in, N, vl, vu, il, iu, abstol, m, W, Z, N, &
                     work, size(work), rwork, iwork, ifail, info)
        A_rf = A_in
        W_rf = W
        Z_rf = Z
        m_rf = m
        info_rf = info
    else
        if (allocated(work)) deallocate(work)
        if (allocated(rwork)) deallocate(rwork)
        return
    end if

    if (info /= 0) then
        if (allocated(work)) deallocate(work)
        if (allocated(rwork)) deallocate(rwork)
        return
    end if

    ! Test mfi interface (full form) - eigenvalues and eigenvectors
    A_in = A
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_heevx (A_in, W, uplo=uplo, z=Z, info=info_mfi)

    ! The reordered optional outputs can be passed by keyword
    A_in = A
    W = 0.0_wp
    Z = 0.0_wp
    ifail = 0
    call mfi_cheevx(A_in, W, uplo=uplo, abstol=abstol, z=Z, m=m, ifail=ifail, info=info_mfi)
    call assert(info_mfi == 0, "keyword outputs differ for mfi_cheevx")

    ! Compare eigenvalues against the f77 reference
    call assert(maxval(abs(W - W_rf)) < 2.0 * sqrt(epsilon(1.0_REAL32)), 'eigenvalues' // ": mismatch")

    ! Check eigenvalue equation residual: A*Z ≈ W*Z means A*Z - W*Z ≈ 0
    complex_matrix = matmul(A, Z)
    do i = 1, min(size(Z,2), size(W,1))
        complex_matrix(:,i) = complex_matrix(:,i) - Z(:,i) * W(i)
    end do
    eigvec_residual = maxval(abs(complex_matrix))
    call assert(eigvec_residual < 10.0_wp * sqrt(epsilon(1.0_wp)), &
                "heevx eigenvector residual too large")

    ! Also check that the computed eigenvalues are reasonable
    eigenvalues_reasonable = all(abs(W) < abs(maxval(real(A))) * 10.0_wp)
    call assert(eigenvalues_reasonable, "heevx eigenvalues unreasonable")
    call assert(info_mfi == info_rf, "heevx info mismatch")

    ! Cleanup
    deallocate(work, rwork, iwork, ifail, ifail_rf)

end subroutine
subroutine test_zheevx_gpu
    use f77_lapack, only: zheevx, f77_heevx
    use mfi_blas
    use mfi_lapack, only: mfi_heevx, mfi_zheevx


    integer, parameter :: wp = REAL64
    integer, parameter :: N = 3
    complex(REAL64) :: A(N,N), A_in(N,N), A_rf(N,N), Z(N,N), Z_rf(N,N)
    complex(REAL64) :: complex_matrix(N,N)  ! For residual computation
    real(REAL64) :: W(N), W_rf(N)
    real(REAL64) :: abstol
    integer :: info, info_rf, info_mfi
    integer :: m, m_rf
    integer :: i  ! Loop counter for residual computation
    integer, allocatable :: iwork(:), ifail(:), ifail_rf(:)
    complex(REAL64), allocatable :: work(:)
    real(REAL64), allocatable :: rwork(:)
    character :: uplo = 'U'
    integer :: il, iu
    real(REAL64) :: vl, vu
    real(wp) :: eigvec_residual  ! For residual check
    logical :: eigenvalues_reasonable  ! For validation

    ! Initialize test matrix A (Hermitian)
    A(1,1) = cmplx(3.0_wp, 0.0_wp, wp)
    A(1,2) = cmplx(1.0_wp, 0.0_wp, wp)
    A(1,3) = cmplx(1.0_wp, 0.0_wp, wp)
    A(2,1) = cmplx(1.0_wp, 0.0_wp, wp)
    A(2,2) = cmplx(3.0_wp, 0.0_wp, wp)
    A(2,3) = cmplx(1.0_wp, 0.0_wp, wp)
    A(3,1) = cmplx(1.0_wp, 0.0_wp, wp)
    A(3,2) = cmplx(1.0_wp, 0.0_wp, wp)
    A(3,3) = cmplx(1.0_wp, 0.0_wp, wp)

    ! Set parameters for eigenvalue selection - for range='A' (all eigenvalues)
    abstol = 0.0_wp
    ! Use default values for unused range parameters
    il = 1  ! Will be used with range 'I' but not 'A'
    iu = N  ! Will be used with range 'I' but not 'A'
    vl = 0.0_wp  ! Will be used with range 'V' but not 'A'
    vu = 0.0_wp  ! Will be used with range 'V' but not 'A'

    ! Allocate arrays
    allocate(iwork(5*N))
    allocate(ifail(N))
    allocate(ifail_rf(N))

    ! Test f77 interface for zheevx - workspace query and then actual call
    allocate(work(1))
    ! RWORK is not set by the workspace query; heevx requires 7*N
    allocate(rwork(7*N))

    ! Initialize A_in before workspace query
    A_in = A

    ! Workspace query
    call zheevx('V', 'A', uplo, N, A_in, N, vl, vu, il, iu, abstol, m, W, Z, N, &
                 work, -1, rwork, iwork, ifail, info)

    if (info == 0) then
        ! Check that workspace sizes are reasonable before proceeding
        block
            integer :: query_work_size
            query_work_size = int(real(work(1), wp))

            if (size(work) < query_work_size .and. query_work_size > 0) then
                if (allocated(work)) deallocate(work)
                allocate(work(max(1, query_work_size)))
            end if
        end block

        ! Reset inputs and run actual computation
        A_in = A
        call zheevx('V', 'A', uplo, N, A_in, N, vl, vu, il, iu, abstol, m, W, Z, N, &
                     work, size(work), rwork, iwork, ifail, info)
        A_rf = A_in
        W_rf = W
        Z_rf = Z
        m_rf = m
        info_rf = info
    else
        if (allocated(work)) deallocate(work)
        if (allocated(rwork)) deallocate(rwork)
        return
    end if

    if (info /= 0) then
        if (allocated(work)) deallocate(work)
        if (allocated(rwork)) deallocate(rwork)
        return
    end if

    ! Test mfi interface (full form) - eigenvalues and eigenvectors
    A_in = A
    W = 0.0_wp
    Z = 0.0_wp
    call mfi_heevx (A_in, W, uplo=uplo, z=Z, info=info_mfi)

    ! The reordered optional outputs can be passed by keyword
    A_in = A
    W = 0.0_wp
    Z = 0.0_wp
    ifail = 0
    call mfi_zheevx(A_in, W, uplo=uplo, abstol=abstol, z=Z, m=m, ifail=ifail, info=info_mfi)
    call assert(info_mfi == 0, "keyword outputs differ for mfi_zheevx")

    ! Compare eigenvalues against the f77 reference
    call assert(maxval(abs(W - W_rf)) < 2.0 * sqrt(epsilon(1.0_REAL64)), 'eigenvalues' // ": mismatch")

    ! Check eigenvalue equation residual: A*Z ≈ W*Z means A*Z - W*Z ≈ 0
    complex_matrix = matmul(A, Z)
    do i = 1, min(size(Z,2), size(W,1))
        complex_matrix(:,i) = complex_matrix(:,i) - Z(:,i) * W(i)
    end do
    eigvec_residual = maxval(abs(complex_matrix))
    call assert(eigvec_residual < 10.0_wp * sqrt(epsilon(1.0_wp)), &
                "heevx eigenvector residual too large")

    ! Also check that the computed eigenvalues are reasonable
    eigenvalues_reasonable = all(abs(W) < abs(maxval(real(A))) * 10.0_wp)
    call assert(eigenvalues_reasonable, "heevx eigenvalues unreasonable")
    call assert(info_mfi == info_rf, "heevx info mismatch")

    ! Cleanup
    deallocate(work, rwork, iwork, ifail, ifail_rf)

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


