  program test_lascl_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: slascl, dlascl, clascl, zlascl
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
 call test_slascl_gpu 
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
        "testing [31ms[0m mfi_lascl ([32mGPU[0m) against [31mslascl[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_dlascl_gpu 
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
        "testing [32md[0m mfi_lascl ([32mGPU[0m) against [32mdlascl[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_clascl_gpu 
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
        "testing [34mc[0m mfi_lascl ([32mGPU[0m) against [34mclascl[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_zlascl_gpu 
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
        "testing [33mz[0m mfi_lascl ([32mGPU[0m) against [33mzlascl[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_slascl_gpu
    use f77_lapack, only: slascl
    use mfi_blas
    use mfi_lapack, only: mfi_lascl, mfi_slascl

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 3, N = 3
    real(REAL32) :: A_rf(M,N), A_mfi(M,N)
    integer :: info_rf, info_mfi, i, j

    call mfi_force_gpu()

    A_rf = 0.0_wp
    do j = 1, N
        do i = 1, M
            A_rf(i,j) = real(i+j, wp)
        end do
    end do
    A_mfi = A_rf

    ! Multiply by 4 (cfrom=1, cto=4)
    call slascl('G', 0, 0, 1.0_wp, 4.0_wp, M, N, A_rf, M, info_rf)
    call assert(info_rf == 0, "f77 slascl failed")
    call mfi_slascl(A_mfi, 1.0_wp, 4.0_wp, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_slascl")

    ! mul='M' multiplies by cfrom/cto, i.e. the inverse of the default
    call slascl('G', 0, 0, 1.0_wp, 2.0_wp, M, N, A_rf, M, info_rf)
    A_mfi = A_rf*2.0_wp
    call mfi_lascl(A_mfi, 1.0_wp, 2.0_wp, mul='M', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                "mul='M' results differ for mfi_lascl")

    ! Non-square general matrix: every row is scaled
    block
        real(REAL32) :: A_ns(5,3), A_ns_rf(5,3)
        integer :: info_ns, info_ns_rf, i2, j2
        do j2 = 1, 3
            do i2 = 1, 5
                A_ns(i2,j2) = real(i2+j2, wp)
            end do
        end do
        A_ns_rf = A_ns
        call slascl('G', 0, 0, 1.0_wp, 3.0_wp, 5, 3, A_ns_rf, 5, info_ns_rf)
        call mfi_slascl(A_ns, 1.0_wp, 3.0_wp, info=info_ns)
        call assert(info_ns == info_ns_rf .and. all(abs(A_ns - A_ns_rf) < sqrt(epsilon(1.0_wp))), &
            "non-square results differ for mfi_slascl")
    end block

    ! Invalid selector is reported and leaves a untouched; 'Z' (band) is valid
    A_mfi = A_rf
    call mfi_slascl(A_mfi, 1.0_wp, 2.0_wp, type='X', info=info_mfi)
    call assert(info_mfi == -1001 .and. all(A_mfi == A_rf), "invalid type not reported by mfi_slascl")
    block
        real(REAL32) :: AB_z(4,4), AB_z_rf(4,4)
        integer :: info_z, info_z_rf
        AB_z = 1.0_wp
        AB_z_rf = AB_z
        call slascl('Z', 1, 1, 1.0_wp, 4.0_wp, 4, 4, AB_z_rf, 4, info_z_rf)
        call mfi_slascl(AB_z, 1.0_wp, 4.0_wp, type='Z', kl=1, ku=1, m=4, info=info_z)
        call assert(info_z == 0 .and. info_z_rf == 0 .and. all(abs(AB_z - AB_z_rf) < sqrt(epsilon(1.0_wp))), &
            "band (Z) results differ for mfi_slascl")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_dlascl_gpu
    use f77_lapack, only: dlascl
    use mfi_blas
    use mfi_lapack, only: mfi_lascl, mfi_dlascl

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 3, N = 3
    real(REAL64) :: A_rf(M,N), A_mfi(M,N)
    integer :: info_rf, info_mfi, i, j

    call mfi_force_gpu()

    A_rf = 0.0_wp
    do j = 1, N
        do i = 1, M
            A_rf(i,j) = real(i+j, wp)
        end do
    end do
    A_mfi = A_rf

    ! Multiply by 4 (cfrom=1, cto=4)
    call dlascl('G', 0, 0, 1.0_wp, 4.0_wp, M, N, A_rf, M, info_rf)
    call assert(info_rf == 0, "f77 dlascl failed")
    call mfi_dlascl(A_mfi, 1.0_wp, 4.0_wp, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_dlascl")

    ! mul='M' multiplies by cfrom/cto, i.e. the inverse of the default
    call dlascl('G', 0, 0, 1.0_wp, 2.0_wp, M, N, A_rf, M, info_rf)
    A_mfi = A_rf*2.0_wp
    call mfi_lascl(A_mfi, 1.0_wp, 2.0_wp, mul='M', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                "mul='M' results differ for mfi_lascl")

    ! Non-square general matrix: every row is scaled
    block
        real(REAL64) :: A_ns(5,3), A_ns_rf(5,3)
        integer :: info_ns, info_ns_rf, i2, j2
        do j2 = 1, 3
            do i2 = 1, 5
                A_ns(i2,j2) = real(i2+j2, wp)
            end do
        end do
        A_ns_rf = A_ns
        call dlascl('G', 0, 0, 1.0_wp, 3.0_wp, 5, 3, A_ns_rf, 5, info_ns_rf)
        call mfi_dlascl(A_ns, 1.0_wp, 3.0_wp, info=info_ns)
        call assert(info_ns == info_ns_rf .and. all(abs(A_ns - A_ns_rf) < sqrt(epsilon(1.0_wp))), &
            "non-square results differ for mfi_dlascl")
    end block

    ! Invalid selector is reported and leaves a untouched; 'Z' (band) is valid
    A_mfi = A_rf
    call mfi_dlascl(A_mfi, 1.0_wp, 2.0_wp, type='X', info=info_mfi)
    call assert(info_mfi == -1001 .and. all(A_mfi == A_rf), "invalid type not reported by mfi_dlascl")
    block
        real(REAL64) :: AB_z(4,4), AB_z_rf(4,4)
        integer :: info_z, info_z_rf
        AB_z = 1.0_wp
        AB_z_rf = AB_z
        call dlascl('Z', 1, 1, 1.0_wp, 4.0_wp, 4, 4, AB_z_rf, 4, info_z_rf)
        call mfi_dlascl(AB_z, 1.0_wp, 4.0_wp, type='Z', kl=1, ku=1, m=4, info=info_z)
        call assert(info_z == 0 .and. info_z_rf == 0 .and. all(abs(AB_z - AB_z_rf) < sqrt(epsilon(1.0_wp))), &
            "band (Z) results differ for mfi_dlascl")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_clascl_gpu
    use f77_lapack, only: clascl
    use mfi_blas
    use mfi_lapack, only: mfi_lascl, mfi_clascl

    integer, parameter :: wp = REAL32
    integer, parameter :: M = 3, N = 3
    complex(REAL32) :: A_rf(M,N), A_mfi(M,N)
    integer :: info_rf, info_mfi, i, j

    call mfi_force_gpu()

    A_rf = 0.0_wp
    do j = 1, N
        do i = 1, M
            A_rf(i,j) = cmplx(real(i+j, wp), real(i-j, wp), wp)
        end do
    end do
    A_mfi = A_rf

    ! Multiply by 4 (cfrom=1, cto=4)
    call clascl('G', 0, 0, 1.0_wp, 4.0_wp, M, N, A_rf, M, info_rf)
    call assert(info_rf == 0, "f77 clascl failed")
    call mfi_clascl(A_mfi, 1.0_wp, 4.0_wp, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_clascl")

    ! mul='M' multiplies by cfrom/cto, i.e. the inverse of the default
    call clascl('G', 0, 0, 1.0_wp, 2.0_wp, M, N, A_rf, M, info_rf)
    A_mfi = A_rf*2.0_wp
    call mfi_lascl(A_mfi, 1.0_wp, 2.0_wp, mul='M', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                "mul='M' results differ for mfi_lascl")

    ! Non-square general matrix: every row is scaled
    block
        complex(REAL32) :: A_ns(5,3), A_ns_rf(5,3)
        integer :: info_ns, info_ns_rf, i2, j2
        do j2 = 1, 3
            do i2 = 1, 5
                A_ns(i2,j2) = real(i2+j2, wp)
            end do
        end do
        A_ns_rf = A_ns
        call clascl('G', 0, 0, 1.0_wp, 3.0_wp, 5, 3, A_ns_rf, 5, info_ns_rf)
        call mfi_clascl(A_ns, 1.0_wp, 3.0_wp, info=info_ns)
        call assert(info_ns == info_ns_rf .and. all(abs(A_ns - A_ns_rf) < sqrt(epsilon(1.0_wp))), &
            "non-square results differ for mfi_clascl")
    end block

    ! Invalid selector is reported and leaves a untouched; 'Z' (band) is valid
    A_mfi = A_rf
    call mfi_clascl(A_mfi, 1.0_wp, 2.0_wp, type='X', info=info_mfi)
    call assert(info_mfi == -1001 .and. all(A_mfi == A_rf), "invalid type not reported by mfi_clascl")
    block
        complex(REAL32) :: AB_z(4,4), AB_z_rf(4,4)
        integer :: info_z, info_z_rf
        AB_z = 1.0_wp
        AB_z_rf = AB_z
        call clascl('Z', 1, 1, 1.0_wp, 4.0_wp, 4, 4, AB_z_rf, 4, info_z_rf)
        call mfi_clascl(AB_z, 1.0_wp, 4.0_wp, type='Z', kl=1, ku=1, m=4, info=info_z)
        call assert(info_z == 0 .and. info_z_rf == 0 .and. all(abs(AB_z - AB_z_rf) < sqrt(epsilon(1.0_wp))), &
            "band (Z) results differ for mfi_clascl")
    end block

    call mfi_force_cpu()
end subroutine
subroutine test_zlascl_gpu
    use f77_lapack, only: zlascl
    use mfi_blas
    use mfi_lapack, only: mfi_lascl, mfi_zlascl

    integer, parameter :: wp = REAL64
    integer, parameter :: M = 3, N = 3
    complex(REAL64) :: A_rf(M,N), A_mfi(M,N)
    integer :: info_rf, info_mfi, i, j

    call mfi_force_gpu()

    A_rf = 0.0_wp
    do j = 1, N
        do i = 1, M
            A_rf(i,j) = cmplx(real(i+j, wp), real(i-j, wp), wp)
        end do
    end do
    A_mfi = A_rf

    ! Multiply by 4 (cfrom=1, cto=4)
    call zlascl('G', 0, 0, 1.0_wp, 4.0_wp, M, N, A_rf, M, info_rf)
    call assert(info_rf == 0, "f77 zlascl failed")
    call mfi_zlascl(A_mfi, 1.0_wp, 4.0_wp, info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                "different results for mfi_zlascl")

    ! mul='M' multiplies by cfrom/cto, i.e. the inverse of the default
    call zlascl('G', 0, 0, 1.0_wp, 2.0_wp, M, N, A_rf, M, info_rf)
    A_mfi = A_rf*2.0_wp
    call mfi_lascl(A_mfi, 1.0_wp, 2.0_wp, mul='M', info=info_mfi)
    call assert(info_mfi == info_rf .and. all(abs(A_mfi - A_rf) < sqrt(epsilon(1.0_wp))), &
                "mul='M' results differ for mfi_lascl")

    ! Non-square general matrix: every row is scaled
    block
        complex(REAL64) :: A_ns(5,3), A_ns_rf(5,3)
        integer :: info_ns, info_ns_rf, i2, j2
        do j2 = 1, 3
            do i2 = 1, 5
                A_ns(i2,j2) = real(i2+j2, wp)
            end do
        end do
        A_ns_rf = A_ns
        call zlascl('G', 0, 0, 1.0_wp, 3.0_wp, 5, 3, A_ns_rf, 5, info_ns_rf)
        call mfi_zlascl(A_ns, 1.0_wp, 3.0_wp, info=info_ns)
        call assert(info_ns == info_ns_rf .and. all(abs(A_ns - A_ns_rf) < sqrt(epsilon(1.0_wp))), &
            "non-square results differ for mfi_zlascl")
    end block

    ! Invalid selector is reported and leaves a untouched; 'Z' (band) is valid
    A_mfi = A_rf
    call mfi_zlascl(A_mfi, 1.0_wp, 2.0_wp, type='X', info=info_mfi)
    call assert(info_mfi == -1001 .and. all(A_mfi == A_rf), "invalid type not reported by mfi_zlascl")
    block
        complex(REAL64) :: AB_z(4,4), AB_z_rf(4,4)
        integer :: info_z, info_z_rf
        AB_z = 1.0_wp
        AB_z_rf = AB_z
        call zlascl('Z', 1, 1, 1.0_wp, 4.0_wp, 4, 4, AB_z_rf, 4, info_z_rf)
        call mfi_zlascl(AB_z, 1.0_wp, 4.0_wp, type='Z', kl=1, ku=1, m=4, info=info_z)
        call assert(info_z == 0 .and. info_z_rf == 0 .and. all(abs(AB_z - AB_z_rf) < sqrt(epsilon(1.0_wp))), &
            "band (Z) results differ for mfi_zlascl")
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


