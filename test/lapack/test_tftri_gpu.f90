  program test_tftri_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: stftri, dtftri, ctftri, ztftri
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
 call test_stftri_gpu 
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
        "testing [31ms[0m mfi_tftri ([32mGPU[0m) against [31mstftri[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dtftri_gpu 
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
        "testing [32md[0m mfi_tftri ([32mGPU[0m) against [32mdtftri[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ctftri_gpu 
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
        "testing [34mc[0m mfi_tftri ([32mGPU[0m) against [34mctftri[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ztftri_gpu 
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
        "testing [33mz[0m mfi_tftri ([32mGPU[0m) against [33mztftri[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_stftri_gpu
    use f77_lapack, only: stftri, stpttf
    use mfi_blas
    use mfi_lapack, only: mfi_tftri, mfi_stftri

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NT = N*(N+1)/2
    real(REAL32) :: A(NT), A_rf(NT), A_mfi(NT)
    integer :: info_rf, info_mfi, i, j

    call mfi_force_gpu()

    ! Build a valid non-singular RFP triangular matrix from packed storage
    block
        real(REAL32) :: Pk(NT)
        integer :: kk
        Pk = 0.0_wp
        kk = 1
        do j = 1, N
            do i = 1, j
                Pk(kk) = 0.0_wp
                if (i == j) then
                    Pk(kk) = real(j+1, wp)
                else
                    Pk(kk) = real(j-i, wp)
                end if
                kk = kk + 1
            end do
        end do
        call stpttf('N', 'U', N, Pk, A, info_rf)
        call assert(info_rf == 0, "f77 stpttf failed")
    end block

    A_rf = A
    call stftri('N', 'U', 'N', N, A_rf, info_rf)
    call assert(info_rf == 0, "f77 stftri failed")
    A_mfi = A
    call mfi_stftri(A_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_stftri")

    ! Unit diagonal is forwarded
    A_rf = A
    call stftri('N', 'U', 'U', N, A_rf, info_rf)
    A_mfi = A
    call mfi_tftri(A_mfi, diag='U', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                "diag='U' results differ for mfi_tftri")

    ! A singular RFP matrix (zero diagonal packed entry) reports info > 0
    block
        real(REAL32) :: Pk0(NT), A_z(NT), A_z_rf(NT)
        integer :: info_z, info_z_rf, kk0, jj0, ii0
        Pk0 = 0.0_wp
        kk0 = 1
        do jj0 = 1, N
            do ii0 = 1, jj0
                if (ii0 == jj0 .and. jj0 == 2) then
                    Pk0(kk0) = 0.0_wp
                else
                    Pk0(kk0) = real(ii0 + jj0 + 1, wp)
                end if
                kk0 = kk0 + 1
            end do
        end do
        A_z = 0.0_wp
        call f77_tpttf('N', 'U', N, Pk0, A_z, info_z_rf)
        call assert(info_z_rf == 0, "f77 tpttf failed")
        A_z_rf = A_z
        call stftri('N', 'U', 'N', N, A_z_rf, info_z_rf)
        call assert(info_z_rf > 0, "reference did not flag the singular matrix")
        call mfi_stftri(A_z, info=info_z)
        call assert(info_z == info_z_rf, &
            "singular-input info differs for mfi_stftri")
    end block

    ! Invalid selector is rejected
    call mfi_stftri(A, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_stftri")

    call mfi_force_cpu()
end subroutine
subroutine test_dtftri_gpu
    use f77_lapack, only: dtftri, dtpttf
    use mfi_blas
    use mfi_lapack, only: mfi_tftri, mfi_dtftri

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NT = N*(N+1)/2
    real(REAL64) :: A(NT), A_rf(NT), A_mfi(NT)
    integer :: info_rf, info_mfi, i, j

    call mfi_force_gpu()

    ! Build a valid non-singular RFP triangular matrix from packed storage
    block
        real(REAL64) :: Pk(NT)
        integer :: kk
        Pk = 0.0_wp
        kk = 1
        do j = 1, N
            do i = 1, j
                Pk(kk) = 0.0_wp
                if (i == j) then
                    Pk(kk) = real(j+1, wp)
                else
                    Pk(kk) = real(j-i, wp)
                end if
                kk = kk + 1
            end do
        end do
        call dtpttf('N', 'U', N, Pk, A, info_rf)
        call assert(info_rf == 0, "f77 dtpttf failed")
    end block

    A_rf = A
    call dtftri('N', 'U', 'N', N, A_rf, info_rf)
    call assert(info_rf == 0, "f77 dtftri failed")
    A_mfi = A
    call mfi_dtftri(A_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dtftri")

    ! Unit diagonal is forwarded
    A_rf = A
    call dtftri('N', 'U', 'U', N, A_rf, info_rf)
    A_mfi = A
    call mfi_tftri(A_mfi, diag='U', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                "diag='U' results differ for mfi_tftri")

    ! A singular RFP matrix (zero diagonal packed entry) reports info > 0
    block
        real(REAL64) :: Pk0(NT), A_z(NT), A_z_rf(NT)
        integer :: info_z, info_z_rf, kk0, jj0, ii0
        Pk0 = 0.0_wp
        kk0 = 1
        do jj0 = 1, N
            do ii0 = 1, jj0
                if (ii0 == jj0 .and. jj0 == 2) then
                    Pk0(kk0) = 0.0_wp
                else
                    Pk0(kk0) = real(ii0 + jj0 + 1, wp)
                end if
                kk0 = kk0 + 1
            end do
        end do
        A_z = 0.0_wp
        call f77_tpttf('N', 'U', N, Pk0, A_z, info_z_rf)
        call assert(info_z_rf == 0, "f77 tpttf failed")
        A_z_rf = A_z
        call dtftri('N', 'U', 'N', N, A_z_rf, info_z_rf)
        call assert(info_z_rf > 0, "reference did not flag the singular matrix")
        call mfi_dtftri(A_z, info=info_z)
        call assert(info_z == info_z_rf, &
            "singular-input info differs for mfi_dtftri")
    end block

    ! Invalid selector is rejected
    call mfi_dtftri(A, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_dtftri")

    call mfi_force_cpu()
end subroutine
subroutine test_ctftri_gpu
    use f77_lapack, only: ctftri, ctpttf
    use mfi_blas
    use mfi_lapack, only: mfi_tftri, mfi_ctftri

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NT = N*(N+1)/2
    complex(REAL32) :: A(NT), A_rf(NT), A_mfi(NT)
    integer :: info_rf, info_mfi, i, j

    call mfi_force_gpu()

    ! Build a valid non-singular RFP triangular matrix from packed storage
    block
        complex(REAL32) :: Pk(NT)
        integer :: kk
        Pk = 0.0_wp
        kk = 1
        do j = 1, N
            do i = 1, j
                Pk(kk) = 0.0_wp
                if (i == j) then
                    Pk(kk) = real(j+1, wp)
                else
                    Pk(kk) = cmplx(real(j-i, wp), real(i, wp), wp)
                end if
                kk = kk + 1
            end do
        end do
        call ctpttf('N', 'U', N, Pk, A, info_rf)
        call assert(info_rf == 0, "f77 ctpttf failed")
    end block

    A_rf = A
    call ctftri('N', 'U', 'N', N, A_rf, info_rf)
    call assert(info_rf == 0, "f77 ctftri failed")
    A_mfi = A
    call mfi_ctftri(A_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_ctftri")

    ! Unit diagonal is forwarded
    A_rf = A
    call ctftri('N', 'U', 'U', N, A_rf, info_rf)
    A_mfi = A
    call mfi_tftri(A_mfi, diag='U', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                "diag='U' results differ for mfi_tftri")

    ! A singular RFP matrix (zero diagonal packed entry) reports info > 0
    block
        complex(REAL32) :: Pk0(NT), A_z(NT), A_z_rf(NT)
        integer :: info_z, info_z_rf, kk0, jj0, ii0
        Pk0 = 0.0_wp
        kk0 = 1
        do jj0 = 1, N
            do ii0 = 1, jj0
                if (ii0 == jj0 .and. jj0 == 2) then
                    Pk0(kk0) = 0.0_wp
                else
                    Pk0(kk0) = real(ii0 + jj0 + 1, wp)
                end if
                kk0 = kk0 + 1
            end do
        end do
        A_z = 0.0_wp
        call f77_tpttf('N', 'U', N, Pk0, A_z, info_z_rf)
        call assert(info_z_rf == 0, "f77 tpttf failed")
        A_z_rf = A_z
        call ctftri('N', 'U', 'N', N, A_z_rf, info_z_rf)
        call assert(info_z_rf > 0, "reference did not flag the singular matrix")
        call mfi_ctftri(A_z, info=info_z)
        call assert(info_z == info_z_rf, &
            "singular-input info differs for mfi_ctftri")
    end block

    ! Invalid selector is rejected
    call mfi_ctftri(A, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_ctftri")

    call mfi_force_cpu()
end subroutine
subroutine test_ztftri_gpu
    use f77_lapack, only: ztftri, ztpttf
    use mfi_blas
    use mfi_lapack, only: mfi_tftri, mfi_ztftri

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NT = N*(N+1)/2
    complex(REAL64) :: A(NT), A_rf(NT), A_mfi(NT)
    integer :: info_rf, info_mfi, i, j

    call mfi_force_gpu()

    ! Build a valid non-singular RFP triangular matrix from packed storage
    block
        complex(REAL64) :: Pk(NT)
        integer :: kk
        Pk = 0.0_wp
        kk = 1
        do j = 1, N
            do i = 1, j
                Pk(kk) = 0.0_wp
                if (i == j) then
                    Pk(kk) = real(j+1, wp)
                else
                    Pk(kk) = cmplx(real(j-i, wp), real(i, wp), wp)
                end if
                kk = kk + 1
            end do
        end do
        call ztpttf('N', 'U', N, Pk, A, info_rf)
        call assert(info_rf == 0, "f77 ztpttf failed")
    end block

    A_rf = A
    call ztftri('N', 'U', 'N', N, A_rf, info_rf)
    call assert(info_rf == 0, "f77 ztftri failed")
    A_mfi = A
    call mfi_ztftri(A_mfi, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_ztftri")

    ! Unit diagonal is forwarded
    A_rf = A
    call ztftri('N', 'U', 'U', N, A_rf, info_rf)
    A_mfi = A
    call mfi_tftri(A_mfi, diag='U', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                "diag='U' results differ for mfi_tftri")

    ! A singular RFP matrix (zero diagonal packed entry) reports info > 0
    block
        complex(REAL64) :: Pk0(NT), A_z(NT), A_z_rf(NT)
        integer :: info_z, info_z_rf, kk0, jj0, ii0
        Pk0 = 0.0_wp
        kk0 = 1
        do jj0 = 1, N
            do ii0 = 1, jj0
                if (ii0 == jj0 .and. jj0 == 2) then
                    Pk0(kk0) = 0.0_wp
                else
                    Pk0(kk0) = real(ii0 + jj0 + 1, wp)
                end if
                kk0 = kk0 + 1
            end do
        end do
        A_z = 0.0_wp
        call f77_tpttf('N', 'U', N, Pk0, A_z, info_z_rf)
        call assert(info_z_rf == 0, "f77 tpttf failed")
        A_z_rf = A_z
        call ztftri('N', 'U', 'N', N, A_z_rf, info_z_rf)
        call assert(info_z_rf > 0, "reference did not flag the singular matrix")
        call mfi_ztftri(A_z, info=info_z)
        call assert(info_z == info_z_rf, &
            "singular-input info differs for mfi_ztftri")
    end block

    ! Invalid selector is rejected
    call mfi_ztftri(A, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_ztftri")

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


