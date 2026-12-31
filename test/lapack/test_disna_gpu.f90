  program test_disna_gpu
  use iso_fortran_env
  use mfi_lapack
  use f77_lapack, only: sdisna, ddisna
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
 call test_sdisna_gpu 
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
        "testing [31ms[0m mfi_disna ([32mGPU[0m) against [31msdisna[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
 call test_ddisna_gpu 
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
        "testing [32md[0m mfi_disna ([32mGPU[0m) against [32mddisna[0m", t_mu, t_ms, t_mn, t_mx, t_n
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
subroutine test_sdisna_gpu
    use f77_lapack, only: sdisna
    use mfi_lapack, only: mfi_disna

    integer, parameter :: wp = REAL32
    integer, parameter :: N = 4
    real(wp) :: d(N), sep_rf(N), sep_mfi(N)
    integer :: info

    d = [1.0_wp, 2.0_wp, 4.0_wp, 7.0_wp]
    sep_rf = 0.0_wp; sep_mfi = 0.0_wp
    call sdisna('E', N, N, d, sep_rf, info)
    call assert(info == 0, "sdisna failed")
    call mfi_disna(d, sep_mfi, job='E', info=info)
    call assert(info == 0, "mfi_disna failed")
    call assert(all(abs(sep_mfi-sep_rf) <= 0.0_wp), "different result for mfi_disna")

    ! default job == 'E'
    sep_mfi = 0.0_wp
    call mfi_disna(d, sep_mfi, info=info)
    call assert(info == 0, "mfi_disna default job failed")
    call assert(all(abs(sep_mfi-sep_rf) <= 0.0_wp), "default job mismatch for mfi_disna")

    block
        real(wp) :: s(3), s_mfi(3), sv(3)
        sv = [3.0_wp, 2.0_wp, 1.0_wp]
        s = 0.0_wp; s_mfi = 0.0_wp
        call sdisna('L', 3, 3, sv, s, info)
        call assert(info == 0, "sdisna (L) failed")
        call mfi_disna(sv, s_mfi, job='L', m=3, n=3, info=info)
        call assert(info == 0, "mfi_disna (L) failed")
        call assert(all(abs(s-s_mfi) <= 0.0_wp), "different result for mfi_disna (L)")

        s = 0.0_wp; s_mfi = 0.0_wp
        call sdisna('R', 3, 3, sv, s, info)
        call assert(info == 0, "sdisna (R) failed")
        call mfi_disna(sv, s_mfi, job='R', m=3, n=3, info=info)
        call assert(info == 0, "mfi_disna (R) failed")
        call assert(all(abs(s-s_mfi) <= 0.0_wp), "different result for mfi_disna (R)")

        ! invalid job
        call mfi_disna(sv, s_mfi, job='X', info=info)
        call assert(info == -1001, "mfi_disna should reject invalid job")

        ! undersized sep
        call mfi_disna(sv, s_mfi(1:2), job='L', m=3, n=3, info=info)
        call assert(info == -1001, "mfi_disna should reject short sep")

        ! undersized d
        call mfi_disna(sv(1:2), s_mfi, job='L', m=3, n=3, info=info)
        call assert(info == -1001, "mfi_disna should reject short d")
    end block
end subroutine
subroutine test_ddisna_gpu
    use f77_lapack, only: ddisna
    use mfi_lapack, only: mfi_disna

    integer, parameter :: wp = REAL64
    integer, parameter :: N = 4
    real(wp) :: d(N), sep_rf(N), sep_mfi(N)
    integer :: info

    d = [1.0_wp, 2.0_wp, 4.0_wp, 7.0_wp]
    sep_rf = 0.0_wp; sep_mfi = 0.0_wp
    call ddisna('E', N, N, d, sep_rf, info)
    call assert(info == 0, "ddisna failed")
    call mfi_disna(d, sep_mfi, job='E', info=info)
    call assert(info == 0, "mfi_disna failed")
    call assert(all(abs(sep_mfi-sep_rf) <= 0.0_wp), "different result for mfi_disna")

    ! default job == 'E'
    sep_mfi = 0.0_wp
    call mfi_disna(d, sep_mfi, info=info)
    call assert(info == 0, "mfi_disna default job failed")
    call assert(all(abs(sep_mfi-sep_rf) <= 0.0_wp), "default job mismatch for mfi_disna")

    block
        real(wp) :: s(3), s_mfi(3), sv(3)
        sv = [3.0_wp, 2.0_wp, 1.0_wp]
        s = 0.0_wp; s_mfi = 0.0_wp
        call ddisna('L', 3, 3, sv, s, info)
        call assert(info == 0, "ddisna (L) failed")
        call mfi_disna(sv, s_mfi, job='L', m=3, n=3, info=info)
        call assert(info == 0, "mfi_disna (L) failed")
        call assert(all(abs(s-s_mfi) <= 0.0_wp), "different result for mfi_disna (L)")

        s = 0.0_wp; s_mfi = 0.0_wp
        call ddisna('R', 3, 3, sv, s, info)
        call assert(info == 0, "ddisna (R) failed")
        call mfi_disna(sv, s_mfi, job='R', m=3, n=3, info=info)
        call assert(info == 0, "mfi_disna (R) failed")
        call assert(all(abs(s-s_mfi) <= 0.0_wp), "different result for mfi_disna (R)")

        ! invalid job
        call mfi_disna(sv, s_mfi, job='X', info=info)
        call assert(info == -1001, "mfi_disna should reject invalid job")

        ! undersized sep
        call mfi_disna(sv, s_mfi(1:2), job='L', m=3, n=3, info=info)
        call assert(info == -1001, "mfi_disna should reject short sep")

        ! undersized d
        call mfi_disna(sv(1:2), s_mfi, job='L', m=3, n=3, info=info)
        call assert(info == -1001, "mfi_disna should reject short d")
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


