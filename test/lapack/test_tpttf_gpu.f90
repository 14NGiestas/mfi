  program test_tpttf_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: stpttf, dtpttf, ctpttf, ztpttf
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
 call test_stpttf_gpu 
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
        "testing [31ms[0m mfi_tpttf ([32mGPU[0m) against [31mstpttf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dtpttf_gpu 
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
        "testing [32md[0m mfi_tpttf ([32mGPU[0m) against [32mdtpttf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ctpttf_gpu 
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
        "testing [34mc[0m mfi_tpttf ([32mGPU[0m) against [34mctpttf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ztpttf_gpu 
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
        "testing [33mz[0m mfi_tpttf ([32mGPU[0m) against [33mztpttf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_stpttf_gpu
    use f77_lapack, only: stpttf, f77_tpttf
    use mfi_blas
    use mfi_lapack, only: mfi_tpttf, mfi_stpttf

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NT = N*(N+1)/2
    real(REAL32) :: Pk(NT), ARF(NT)
    integer :: info_rf, info_mfi, i, j, kk, mode
    character :: tr, ul

    call mfi_force_gpu()

    ! Every storage mode: (N,U), (N,L) and (T,C for real / C for complex, U)
    do mode = 1, 3
        select case (mode)
        case (1)
            tr = 'N'; ul = 'U'
        case (2)
            tr = 'N'; ul = 'L'
        case (3)
            tr = 'T'; ul = 'U'
        end select

        ! A triangular matrix in packed storage
        Pk = 0.0_wp
        kk = 1
        if (ul == 'U') then
            do j = 1, N
                do i = 1, j
                    Pk(kk) = real(i+j, wp)
                    kk = kk + 1
                end do
            end do
        else
            do j = 1, N
                do i = j, N
                    Pk(kk) = real(i+j, wp)
                    kk = kk + 1
                end do
            end do
        end if

        ! RFP form of the packed matrix
        ARF = 0.0_wp
        call f77_tpttf(tr, ul, N, Pk, ARF, info_rf)
        call assert(info_rf == 0, "f77 tpttf failed")

        ! Packed -> RFP
        block
            real(REAL32) :: ARF_mfi(NT)
            ARF_mfi = 0.0_wp
            call mfi_stpttf(Pk, ARF_mfi, transr=tr, uplo=ul, info=info_mfi)
            call assert(info_mfi == 0 .and. all(abs(ARF_mfi - ARF) < sqrt(epsilon(1.0_wp))), &
                        "different results for mfi_stpttf (mode "//tr//ul//")")
        end block
    end do

    ! Invalid selector is rejected
    call mfi_stpttf(Pk, ARF, transr='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid transr not rejected by mfi_stpttf")

    call mfi_force_cpu()
end subroutine
subroutine test_dtpttf_gpu
    use f77_lapack, only: dtpttf, f77_tpttf
    use mfi_blas
    use mfi_lapack, only: mfi_tpttf, mfi_dtpttf

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NT = N*(N+1)/2
    real(REAL64) :: Pk(NT), ARF(NT)
    integer :: info_rf, info_mfi, i, j, kk, mode
    character :: tr, ul

    call mfi_force_gpu()

    ! Every storage mode: (N,U), (N,L) and (T,C for real / C for complex, U)
    do mode = 1, 3
        select case (mode)
        case (1)
            tr = 'N'; ul = 'U'
        case (2)
            tr = 'N'; ul = 'L'
        case (3)
            tr = 'T'; ul = 'U'
        end select

        ! A triangular matrix in packed storage
        Pk = 0.0_wp
        kk = 1
        if (ul == 'U') then
            do j = 1, N
                do i = 1, j
                    Pk(kk) = real(i+j, wp)
                    kk = kk + 1
                end do
            end do
        else
            do j = 1, N
                do i = j, N
                    Pk(kk) = real(i+j, wp)
                    kk = kk + 1
                end do
            end do
        end if

        ! RFP form of the packed matrix
        ARF = 0.0_wp
        call f77_tpttf(tr, ul, N, Pk, ARF, info_rf)
        call assert(info_rf == 0, "f77 tpttf failed")

        ! Packed -> RFP
        block
            real(REAL64) :: ARF_mfi(NT)
            ARF_mfi = 0.0_wp
            call mfi_dtpttf(Pk, ARF_mfi, transr=tr, uplo=ul, info=info_mfi)
            call assert(info_mfi == 0 .and. all(abs(ARF_mfi - ARF) < sqrt(epsilon(1.0_wp))), &
                        "different results for mfi_dtpttf (mode "//tr//ul//")")
        end block
    end do

    ! Invalid selector is rejected
    call mfi_dtpttf(Pk, ARF, transr='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid transr not rejected by mfi_dtpttf")

    call mfi_force_cpu()
end subroutine
subroutine test_ctpttf_gpu
    use f77_lapack, only: ctpttf, f77_tpttf
    use mfi_blas
    use mfi_lapack, only: mfi_tpttf, mfi_ctpttf

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NT = N*(N+1)/2
    complex(REAL32) :: Pk(NT), ARF(NT)
    integer :: info_rf, info_mfi, i, j, kk, mode
    character :: tr, ul

    call mfi_force_gpu()

    ! Every storage mode: (N,U), (N,L) and (T,C for real / C for complex, U)
    do mode = 1, 3
        select case (mode)
        case (1)
            tr = 'N'; ul = 'U'
        case (2)
            tr = 'N'; ul = 'L'
        case (3)
            tr = 'C'; ul = 'U'
        end select

        ! A triangular matrix in packed storage
        Pk = 0.0_wp
        kk = 1
        if (ul == 'U') then
            do j = 1, N
                do i = 1, j
                    Pk(kk) = cmplx(real(i+j, wp), real(i-j, wp), wp)
                    kk = kk + 1
                end do
            end do
        else
            do j = 1, N
                do i = j, N
                    Pk(kk) = cmplx(real(i+j, wp), real(i-j, wp), wp)
                    kk = kk + 1
                end do
            end do
        end if

        ! RFP form of the packed matrix
        ARF = 0.0_wp
        call f77_tpttf(tr, ul, N, Pk, ARF, info_rf)
        call assert(info_rf == 0, "f77 tpttf failed")

        ! Packed -> RFP
        block
            complex(REAL32) :: ARF_mfi(NT)
            ARF_mfi = 0.0_wp
            call mfi_ctpttf(Pk, ARF_mfi, transr=tr, uplo=ul, info=info_mfi)
            call assert(info_mfi == 0 .and. all(abs(ARF_mfi - ARF) < sqrt(epsilon(1.0_wp))), &
                        "different results for mfi_ctpttf (mode "//tr//ul//")")
        end block
    end do

    ! Invalid selector is rejected
    call mfi_ctpttf(Pk, ARF, transr='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid transr not rejected by mfi_ctpttf")

    call mfi_force_cpu()
end subroutine
subroutine test_ztpttf_gpu
    use f77_lapack, only: ztpttf, f77_tpttf
    use mfi_blas
    use mfi_lapack, only: mfi_tpttf, mfi_ztpttf

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NT = N*(N+1)/2
    complex(REAL64) :: Pk(NT), ARF(NT)
    integer :: info_rf, info_mfi, i, j, kk, mode
    character :: tr, ul

    call mfi_force_gpu()

    ! Every storage mode: (N,U), (N,L) and (T,C for real / C for complex, U)
    do mode = 1, 3
        select case (mode)
        case (1)
            tr = 'N'; ul = 'U'
        case (2)
            tr = 'N'; ul = 'L'
        case (3)
            tr = 'C'; ul = 'U'
        end select

        ! A triangular matrix in packed storage
        Pk = 0.0_wp
        kk = 1
        if (ul == 'U') then
            do j = 1, N
                do i = 1, j
                    Pk(kk) = cmplx(real(i+j, wp), real(i-j, wp), wp)
                    kk = kk + 1
                end do
            end do
        else
            do j = 1, N
                do i = j, N
                    Pk(kk) = cmplx(real(i+j, wp), real(i-j, wp), wp)
                    kk = kk + 1
                end do
            end do
        end if

        ! RFP form of the packed matrix
        ARF = 0.0_wp
        call f77_tpttf(tr, ul, N, Pk, ARF, info_rf)
        call assert(info_rf == 0, "f77 tpttf failed")

        ! Packed -> RFP
        block
            complex(REAL64) :: ARF_mfi(NT)
            ARF_mfi = 0.0_wp
            call mfi_ztpttf(Pk, ARF_mfi, transr=tr, uplo=ul, info=info_mfi)
            call assert(info_mfi == 0 .and. all(abs(ARF_mfi - ARF) < sqrt(epsilon(1.0_wp))), &
                        "different results for mfi_ztpttf (mode "//tr//ul//")")
        end block
    end do

    ! Invalid selector is rejected
    call mfi_ztpttf(Pk, ARF, transr='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid transr not rejected by mfi_ztpttf")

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


