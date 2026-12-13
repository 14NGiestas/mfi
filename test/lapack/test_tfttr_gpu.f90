  program test_tfttr_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: stfttr, dtfttr, ctfttr, ztfttr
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
 call test_stfttr_gpu 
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
        "testing [31ms[0m mfi_tfttr ([32mGPU[0m) against [31mstfttr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dtfttr_gpu 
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
        "testing [32md[0m mfi_tfttr ([32mGPU[0m) against [32mdtfttr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ctfttr_gpu 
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
        "testing [34mc[0m mfi_tfttr ([32mGPU[0m) against [34mctfttr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ztfttr_gpu 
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
        "testing [33mz[0m mfi_tfttr ([32mGPU[0m) against [33mztfttr[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_stfttr_gpu
    use f77_lapack, only: stfttr, f77_tpttf
    use mfi_blas
    use mfi_lapack, only: mfi_tfttr, mfi_stfttr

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

        ! RFP -> full
        block
            real(REAL32) :: A(N,N), A_rf(N,N), A_mfi(N,N)
            A_rf = 0.0_wp
            call stfttr(tr, ul, N, ARF, A_rf, N, info_rf)
            call assert(info_rf == 0, "f77 stfttr failed")
            A_mfi = 0.0_wp
            call mfi_stfttr(ARF, A_mfi, transr=tr, uplo=ul, info=info_mfi)
            call assert(info_mfi == info_rf .and. all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                        "different results for mfi_stfttr (mode "//tr//ul//")")
        end block
    end do

    ! Invalid selector is rejected
    block
        real(REAL32) :: A(N,N)
        call mfi_stfttr(ARF, A, transr='X', info=info_mfi)
    end block
    call assert(info_mfi == -1001, "invalid transr not rejected by mfi_stfttr")

    call mfi_force_cpu()
end subroutine
subroutine test_dtfttr_gpu
    use f77_lapack, only: dtfttr, f77_tpttf
    use mfi_blas
    use mfi_lapack, only: mfi_tfttr, mfi_dtfttr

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

        ! RFP -> full
        block
            real(REAL64) :: A(N,N), A_rf(N,N), A_mfi(N,N)
            A_rf = 0.0_wp
            call dtfttr(tr, ul, N, ARF, A_rf, N, info_rf)
            call assert(info_rf == 0, "f77 dtfttr failed")
            A_mfi = 0.0_wp
            call mfi_dtfttr(ARF, A_mfi, transr=tr, uplo=ul, info=info_mfi)
            call assert(info_mfi == info_rf .and. all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                        "different results for mfi_dtfttr (mode "//tr//ul//")")
        end block
    end do

    ! Invalid selector is rejected
    block
        real(REAL64) :: A(N,N)
        call mfi_dtfttr(ARF, A, transr='X', info=info_mfi)
    end block
    call assert(info_mfi == -1001, "invalid transr not rejected by mfi_dtfttr")

    call mfi_force_cpu()
end subroutine
subroutine test_ctfttr_gpu
    use f77_lapack, only: ctfttr, f77_tpttf
    use mfi_blas
    use mfi_lapack, only: mfi_tfttr, mfi_ctfttr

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

        ! RFP -> full
        block
            complex(REAL32) :: A(N,N), A_rf(N,N), A_mfi(N,N)
            A_rf = 0.0_wp
            call ctfttr(tr, ul, N, ARF, A_rf, N, info_rf)
            call assert(info_rf == 0, "f77 ctfttr failed")
            A_mfi = 0.0_wp
            call mfi_ctfttr(ARF, A_mfi, transr=tr, uplo=ul, info=info_mfi)
            call assert(info_mfi == info_rf .and. all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                        "different results for mfi_ctfttr (mode "//tr//ul//")")
        end block
    end do

    ! Invalid selector is rejected
    block
        complex(REAL32) :: A(N,N)
        call mfi_ctfttr(ARF, A, transr='X', info=info_mfi)
    end block
    call assert(info_mfi == -1001, "invalid transr not rejected by mfi_ctfttr")

    call mfi_force_cpu()
end subroutine
subroutine test_ztfttr_gpu
    use f77_lapack, only: ztfttr, f77_tpttf
    use mfi_blas
    use mfi_lapack, only: mfi_tfttr, mfi_ztfttr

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

        ! RFP -> full
        block
            complex(REAL64) :: A(N,N), A_rf(N,N), A_mfi(N,N)
            A_rf = 0.0_wp
            call ztfttr(tr, ul, N, ARF, A_rf, N, info_rf)
            call assert(info_rf == 0, "f77 ztfttr failed")
            A_mfi = 0.0_wp
            call mfi_ztfttr(ARF, A_mfi, transr=tr, uplo=ul, info=info_mfi)
            call assert(info_mfi == info_rf .and. all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                        "different results for mfi_ztfttr (mode "//tr//ul//")")
        end block
    end do

    ! Invalid selector is rejected
    block
        complex(REAL64) :: A(N,N)
        call mfi_ztfttr(ARF, A, transr='X', info=info_mfi)
    end block
    call assert(info_mfi == -1001, "invalid transr not rejected by mfi_ztfttr")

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


