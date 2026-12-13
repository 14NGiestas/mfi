  program test_pftrf_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: spftrf, dpftrf, cpftrf, zpftrf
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
 call test_spftrf_gpu 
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
        "testing [31ms[0m mfi_pftrf ([32mGPU[0m) against [31mspftrf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dpftrf_gpu 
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
        "testing [32md[0m mfi_pftrf ([32mGPU[0m) against [32mdpftrf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_cpftrf_gpu 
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
        "testing [34mc[0m mfi_pftrf ([32mGPU[0m) against [34mcpftrf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zpftrf_gpu 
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
        "testing [33mz[0m mfi_pftrf ([32mGPU[0m) against [33mzpftrf[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_spftrf_gpu
    use f77_lapack, only: spftrf, spptrf
    use mfi_blas
    use mfi_lapack, only: mfi_pftrf, mfi_spftrf

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NT = N*(N+1)/2
    real(REAL32) :: M(N,N), A(NT), A_rf(NT), A_mfi(NT)
    integer :: info_rf, info_mfi, i, j, k, kk
    character :: transr, uplo
    real(REAL32) :: Pk(NT)

    interface
        subroutine stpttf(transr, uplo, n, ap, a, info)
            import :: REAL32
            character, intent(in) :: transr, uplo
            integer, intent(in) :: n
            real(REAL32), intent(in) :: ap(*)
            real(REAL32), intent(out) :: a(*)
            integer, intent(out) :: info
        end subroutine
    end interface

    call mfi_force_gpu()

    ! SPD (Hermitian PD) matrix M
    do j = 1, N
        do i = 1, N
            M(i,j) = 1.0_wp/(i+j)
        end do
        M(j,j) = M(j,j) + real(N, wp)
    end do
    M = matmul(transpose(M), M)

    ! Check every storage mode against the f77 reference
    do k = 1, 3
        select case (k)
        case (1)
            transr = 'N'; uplo = 'U'
        case (2)
            transr = 'N'; uplo = 'L'
        case (3)
            transr = 'T'; uplo = 'U'
        end select
        ! Pack M into Pk (upper or lower triangle)
        Pk = 0.0_wp
        kk = 1
        if (uplo == 'U') then
            do j = 1, N
                do i = 1, j
                    Pk(kk) = M(i,j)
                    kk = kk + 1
                end do
            end do
        else
            do j = 1, N
                do i = j, N
                    Pk(kk) = M(i,j)
                    kk = kk + 1
                end do
            end do
        end if
        call spptrf(uplo, N, Pk, info_rf)
        call assert(info_rf == 0, "f77 spptrf failed")
        A = 0.0_wp
        call stpttf(transr, uplo, N, Pk, A, info_rf)
        call assert(info_rf == 0, "f77 stpttf failed")
        A_rf = A
        call spftrf(transr, uplo, N, A_rf, info_rf)
        call assert(info_rf == 0, "f77 spftrf failed")
        A_mfi = A
        call mfi_spftrf(A_mfi, transr=transr, uplo=uplo, info=info_mfi)
        call assert(info_mfi == info_rf .and. &
                    all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                    "different results for mfi_spftrf (mode "//char(48+k)//")")
    end do

    ! A negative 1x1 matrix is not positive definite
    block
        real(REAL32) :: A_neg(1), A_neg_rf(1)
        integer :: info_n, info_n_rf
        A_neg = -1.0_wp
        A_neg_rf = A_neg
        call spftrf('N', 'U', 1, A_neg_rf, info_n_rf)
        call assert(info_n_rf > 0, "reference did not flag a negative 1x1")
        call mfi_spftrf(A_neg, info=info_n)
        call assert(info_n == info_n_rf, "non-PD input not reported by mfi_spftrf")
    end block

    ! Invalid transr/uplo are rejected, n=0 succeeds
    A = 0.0_wp
    call mfi_spftrf(A, transr='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid transr not rejected by mfi_spftrf")
    call mfi_spftrf(A, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_spftrf")
    block
        real(REAL32) :: A0(0), A1(1)
        integer :: info0
        call mfi_spftrf(A0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_spftrf")
        A1 = 4.0_wp
        call mfi_spftrf(A1, info=info0)
        call assert(info0 == 0 .and. abs(A1(1) - 2.0_wp) < sqrt(epsilon(1.0_wp)), &
            "n=1 should succeed for mfi_spftrf")
    end block

    call mfi_force_cpu()

end subroutine
subroutine test_dpftrf_gpu
    use f77_lapack, only: dpftrf, dpptrf
    use mfi_blas
    use mfi_lapack, only: mfi_pftrf, mfi_dpftrf

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NT = N*(N+1)/2
    real(REAL64) :: M(N,N), A(NT), A_rf(NT), A_mfi(NT)
    integer :: info_rf, info_mfi, i, j, k, kk
    character :: transr, uplo
    real(REAL64) :: Pk(NT)

    interface
        subroutine dtpttf(transr, uplo, n, ap, a, info)
            import :: REAL64
            character, intent(in) :: transr, uplo
            integer, intent(in) :: n
            real(REAL64), intent(in) :: ap(*)
            real(REAL64), intent(out) :: a(*)
            integer, intent(out) :: info
        end subroutine
    end interface

    call mfi_force_gpu()

    ! SPD (Hermitian PD) matrix M
    do j = 1, N
        do i = 1, N
            M(i,j) = 1.0_wp/(i+j)
        end do
        M(j,j) = M(j,j) + real(N, wp)
    end do
    M = matmul(transpose(M), M)

    ! Check every storage mode against the f77 reference
    do k = 1, 3
        select case (k)
        case (1)
            transr = 'N'; uplo = 'U'
        case (2)
            transr = 'N'; uplo = 'L'
        case (3)
            transr = 'T'; uplo = 'U'
        end select
        ! Pack M into Pk (upper or lower triangle)
        Pk = 0.0_wp
        kk = 1
        if (uplo == 'U') then
            do j = 1, N
                do i = 1, j
                    Pk(kk) = M(i,j)
                    kk = kk + 1
                end do
            end do
        else
            do j = 1, N
                do i = j, N
                    Pk(kk) = M(i,j)
                    kk = kk + 1
                end do
            end do
        end if
        call dpptrf(uplo, N, Pk, info_rf)
        call assert(info_rf == 0, "f77 dpptrf failed")
        A = 0.0_wp
        call dtpttf(transr, uplo, N, Pk, A, info_rf)
        call assert(info_rf == 0, "f77 dtpttf failed")
        A_rf = A
        call dpftrf(transr, uplo, N, A_rf, info_rf)
        call assert(info_rf == 0, "f77 dpftrf failed")
        A_mfi = A
        call mfi_dpftrf(A_mfi, transr=transr, uplo=uplo, info=info_mfi)
        call assert(info_mfi == info_rf .and. &
                    all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                    "different results for mfi_dpftrf (mode "//char(48+k)//")")
    end do

    ! A negative 1x1 matrix is not positive definite
    block
        real(REAL64) :: A_neg(1), A_neg_rf(1)
        integer :: info_n, info_n_rf
        A_neg = -1.0_wp
        A_neg_rf = A_neg
        call dpftrf('N', 'U', 1, A_neg_rf, info_n_rf)
        call assert(info_n_rf > 0, "reference did not flag a negative 1x1")
        call mfi_dpftrf(A_neg, info=info_n)
        call assert(info_n == info_n_rf, "non-PD input not reported by mfi_dpftrf")
    end block

    ! Invalid transr/uplo are rejected, n=0 succeeds
    A = 0.0_wp
    call mfi_dpftrf(A, transr='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid transr not rejected by mfi_dpftrf")
    call mfi_dpftrf(A, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_dpftrf")
    block
        real(REAL64) :: A0(0), A1(1)
        integer :: info0
        call mfi_dpftrf(A0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_dpftrf")
        A1 = 4.0_wp
        call mfi_dpftrf(A1, info=info0)
        call assert(info0 == 0 .and. abs(A1(1) - 2.0_wp) < sqrt(epsilon(1.0_wp)), &
            "n=1 should succeed for mfi_dpftrf")
    end block

    call mfi_force_cpu()

end subroutine
subroutine test_cpftrf_gpu
    use f77_lapack, only: cpftrf, cpptrf
    use mfi_blas
    use mfi_lapack, only: mfi_pftrf, mfi_cpftrf

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4, NT = N*(N+1)/2
    complex(REAL32) :: M(N,N), A(NT), A_rf(NT), A_mfi(NT)
    integer :: info_rf, info_mfi, i, j, k, kk
    character :: transr, uplo
    complex(REAL32) :: Pk(NT)

    interface
        subroutine ctpttf(transr, uplo, n, ap, a, info)
            import :: REAL32
            character, intent(in) :: transr, uplo
            integer, intent(in) :: n
            complex(REAL32), intent(in) :: ap(*)
            complex(REAL32), intent(out) :: a(*)
            integer, intent(out) :: info
        end subroutine
    end interface

    call mfi_force_gpu()

    ! SPD (Hermitian PD) matrix M
    do j = 1, N
        do i = 1, N
            M(i,j) = 1.0_wp/(i+j)
        end do
        M(j,j) = M(j,j) + real(N, wp)
    end do
    M = matmul(conjg(transpose(M)), M)

    ! Check every storage mode against the f77 reference
    do k = 1, 3
        select case (k)
        case (1)
            transr = 'N'; uplo = 'U'
        case (2)
            transr = 'N'; uplo = 'L'
        case (3)
            transr = 'C'; uplo = 'U'
        end select
        ! Pack M into Pk (upper or lower triangle)
        Pk = 0.0_wp
        kk = 1
        if (uplo == 'U') then
            do j = 1, N
                do i = 1, j
                    Pk(kk) = M(i,j)
                    kk = kk + 1
                end do
            end do
        else
            do j = 1, N
                do i = j, N
                    Pk(kk) = M(i,j)
                    kk = kk + 1
                end do
            end do
        end if
        call cpptrf(uplo, N, Pk, info_rf)
        call assert(info_rf == 0, "f77 cpptrf failed")
        A = 0.0_wp
        call ctpttf(transr, uplo, N, Pk, A, info_rf)
        call assert(info_rf == 0, "f77 ctpttf failed")
        A_rf = A
        call cpftrf(transr, uplo, N, A_rf, info_rf)
        call assert(info_rf == 0, "f77 cpftrf failed")
        A_mfi = A
        call mfi_cpftrf(A_mfi, transr=transr, uplo=uplo, info=info_mfi)
        call assert(info_mfi == info_rf .and. &
                    all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                    "different results for mfi_cpftrf (mode "//char(48+k)//")")
    end do

    ! A negative 1x1 matrix is not positive definite
    block
        complex(REAL32) :: A_neg(1), A_neg_rf(1)
        integer :: info_n, info_n_rf
        A_neg = -1.0_wp
        A_neg_rf = A_neg
        call cpftrf('N', 'U', 1, A_neg_rf, info_n_rf)
        call assert(info_n_rf > 0, "reference did not flag a negative 1x1")
        call mfi_cpftrf(A_neg, info=info_n)
        call assert(info_n == info_n_rf, "non-PD input not reported by mfi_cpftrf")
    end block

    ! Invalid transr/uplo are rejected, n=0 succeeds
    A = 0.0_wp
    call mfi_cpftrf(A, transr='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid transr not rejected by mfi_cpftrf")
    call mfi_cpftrf(A, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_cpftrf")
    block
        complex(REAL32) :: A0(0), A1(1)
        integer :: info0
        call mfi_cpftrf(A0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_cpftrf")
        A1 = 4.0_wp
        call mfi_cpftrf(A1, info=info0)
        call assert(info0 == 0 .and. abs(A1(1) - 2.0_wp) < sqrt(epsilon(1.0_wp)), &
            "n=1 should succeed for mfi_cpftrf")
    end block

    call mfi_force_cpu()

end subroutine
subroutine test_zpftrf_gpu
    use f77_lapack, only: zpftrf, zpptrf
    use mfi_blas
    use mfi_lapack, only: mfi_pftrf, mfi_zpftrf

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4, NT = N*(N+1)/2
    complex(REAL64) :: M(N,N), A(NT), A_rf(NT), A_mfi(NT)
    integer :: info_rf, info_mfi, i, j, k, kk
    character :: transr, uplo
    complex(REAL64) :: Pk(NT)

    interface
        subroutine ztpttf(transr, uplo, n, ap, a, info)
            import :: REAL64
            character, intent(in) :: transr, uplo
            integer, intent(in) :: n
            complex(REAL64), intent(in) :: ap(*)
            complex(REAL64), intent(out) :: a(*)
            integer, intent(out) :: info
        end subroutine
    end interface

    call mfi_force_gpu()

    ! SPD (Hermitian PD) matrix M
    do j = 1, N
        do i = 1, N
            M(i,j) = 1.0_wp/(i+j)
        end do
        M(j,j) = M(j,j) + real(N, wp)
    end do
    M = matmul(conjg(transpose(M)), M)

    ! Check every storage mode against the f77 reference
    do k = 1, 3
        select case (k)
        case (1)
            transr = 'N'; uplo = 'U'
        case (2)
            transr = 'N'; uplo = 'L'
        case (3)
            transr = 'C'; uplo = 'U'
        end select
        ! Pack M into Pk (upper or lower triangle)
        Pk = 0.0_wp
        kk = 1
        if (uplo == 'U') then
            do j = 1, N
                do i = 1, j
                    Pk(kk) = M(i,j)
                    kk = kk + 1
                end do
            end do
        else
            do j = 1, N
                do i = j, N
                    Pk(kk) = M(i,j)
                    kk = kk + 1
                end do
            end do
        end if
        call zpptrf(uplo, N, Pk, info_rf)
        call assert(info_rf == 0, "f77 zpptrf failed")
        A = 0.0_wp
        call ztpttf(transr, uplo, N, Pk, A, info_rf)
        call assert(info_rf == 0, "f77 ztpttf failed")
        A_rf = A
        call zpftrf(transr, uplo, N, A_rf, info_rf)
        call assert(info_rf == 0, "f77 zpftrf failed")
        A_mfi = A
        call mfi_zpftrf(A_mfi, transr=transr, uplo=uplo, info=info_mfi)
        call assert(info_mfi == info_rf .and. &
                    all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                    "different results for mfi_zpftrf (mode "//char(48+k)//")")
    end do

    ! A negative 1x1 matrix is not positive definite
    block
        complex(REAL64) :: A_neg(1), A_neg_rf(1)
        integer :: info_n, info_n_rf
        A_neg = -1.0_wp
        A_neg_rf = A_neg
        call zpftrf('N', 'U', 1, A_neg_rf, info_n_rf)
        call assert(info_n_rf > 0, "reference did not flag a negative 1x1")
        call mfi_zpftrf(A_neg, info=info_n)
        call assert(info_n == info_n_rf, "non-PD input not reported by mfi_zpftrf")
    end block

    ! Invalid transr/uplo are rejected, n=0 succeeds
    A = 0.0_wp
    call mfi_zpftrf(A, transr='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid transr not rejected by mfi_zpftrf")
    call mfi_zpftrf(A, uplo='X', info=info_mfi)
    call assert(info_mfi == -1001, "invalid uplo not rejected by mfi_zpftrf")
    block
        complex(REAL64) :: A0(0), A1(1)
        integer :: info0
        call mfi_zpftrf(A0, info=info0)
        call assert(info0 == 0, "n=0 should succeed for mfi_zpftrf")
        A1 = 4.0_wp
        call mfi_zpftrf(A1, info=info0)
        call assert(info0 == 0 .and. abs(A1(1) - 2.0_wp) < sqrt(epsilon(1.0_wp)), &
            "n=1 should succeed for mfi_zpftrf")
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


