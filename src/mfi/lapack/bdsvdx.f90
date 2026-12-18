module mfi_lapack_bdsvdx
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for BDSVDX.
!> Supports s, d.
!> See also:
!> [[f77_bdsvdx:sbdsvdx]], [[f77_bdsvdx:dbdsvdx]].
interface mfi_bdsvdx
    module procedure :: mfi_sbdsvdx
    module procedure :: mfi_dbdsvdx
end interface

contains

!> Modern interface for [[f77_bdsvdx:f77_bdsvdx]].
!> See also: [[mfi_bdsvdx]], [[f77_bdsvdx]].
!> Computes selected singular values and, optionally, singular vectors of a
!> real bidiagonal matrix, where `d` holds the `n` diagonal and `e` the
!> `n-1` off-diagonal elements.
!>
!> The selection follows LAPACK's `range`: all singular values by default,
!> the half-open interval `[vl, vu)` (`vl >= 0`) when `vl`/`vu` are given, or the
!> `il`-th through `iu`-th singular values when `il`/`iu` are given (giving
!> both kinds of bounds is an error). `s` receives the selected values,
!> `z` the singular vectors when present (stacked `[U; V]`, at least
!> `2*n` by `n+1`), and `ns` the number found. `uplo` selects the stored triangle (`'U'` by default).
!>
!> `d` and `e` may have very small entries set to zero. `info` follows
!> the LAPACK convention; MFI's own errors are `-1000` (allocation
!> failure) and `-1001` (invalid wrapper argument). When `info` is absent
!> only MFI's own errors abort the program: LAPACK argument errors and
!> convergence failures are discarded.
pure subroutine mfi_sbdsvdx(d, e, s, uplo, vl, vu, il, iu, z, ns, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: d(:)
    real(REAL32), intent(inout) :: e(:)
    real(REAL32), intent(out) :: s(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    real(REAL32), intent(in),  optional :: vl, vu
    integer,     intent(in),  optional :: il, iu
    real(REAL32), intent(out), optional, target :: z(:,:)
    integer,     intent(out), optional :: ns
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobz, range
    integer :: n, ldz, local_il, local_iu, allocation_status, deallocation_status
    real(REAL32) :: local_vl, local_vu
    integer :: local_ns
    real(REAL32), pointer :: work(:)
    integer,     pointer :: iwork(:)
    local_ns = 0
    work => null()
    iwork => null()
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    n = size(d)
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    if (size(e) < n-1 .or. size(s) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(z)) then
        ! Z holds U and V stacked: (2*n, ns) with ns unknown in advance
        if (n > 0 .and. (size(z,1) < 2*n .or. size(z,2) < n+1)) then
            local_info = -1001
            goto 404
        end if
        jobz = 'V'
        ldz = max(1, size(z,1))
    else
        jobz = 'N'
        ldz = 1
    end if
    if ((present(vl) .or. present(vu)) .and. (present(il) .or. present(iu))) then
        local_info = -1001
        goto 404
    else if (present(vl) .or. present(vu)) then
        range = 'V'
    else if (present(il) .or. present(iu)) then
        range = 'I'
    else
        range = 'A'
    end if
    if (present(il)) then; local_il = il; else; local_il = 1; end if
    if (present(iu)) then; local_iu = iu; else; local_iu = n; end if
    if (present(vl)) then; local_vl = vl; else; local_vl = -huge(0.0_wp); end if
    if (present(vu)) then; local_vu = vu; else; local_vu = huge(0.0_wp); end if
    allocate(work(max(1,14*n)), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(iwork(max(1,12*n)), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    if (present(z)) then
        call f77_bdsvdx(local_uplo, jobz, range, n, d, e, local_vl, local_vu, &
                          local_il, local_iu, local_ns, s, z, ldz, work, iwork, local_info)
    else
        block
            real(REAL32) :: z_dummy(1,1)
            z_dummy = 0.0_wp
            call f77_bdsvdx(local_uplo, jobz, range, n, d, e, local_vl, local_vu, &
                              local_il, local_iu, local_ns, s, z_dummy, ldz, work, &
                              iwork, local_info)
        end block
    end if

    ! Error handling
 404 continue
    if (present(ns)) ns = local_ns
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_bdsvdx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_bdsvdx:f77_bdsvdx]].
!> See also: [[mfi_bdsvdx]], [[f77_bdsvdx]].
!> Computes selected singular values and, optionally, singular vectors of a
!> real bidiagonal matrix, where `d` holds the `n` diagonal and `e` the
!> `n-1` off-diagonal elements.
!>
!> The selection follows LAPACK's `range`: all singular values by default,
!> the half-open interval `[vl, vu)` (`vl >= 0`) when `vl`/`vu` are given, or the
!> `il`-th through `iu`-th singular values when `il`/`iu` are given (giving
!> both kinds of bounds is an error). `s` receives the selected values,
!> `z` the singular vectors when present (stacked `[U; V]`, at least
!> `2*n` by `n+1`), and `ns` the number found. `uplo` selects the stored triangle (`'U'` by default).
!>
!> `d` and `e` may have very small entries set to zero. `info` follows
!> the LAPACK convention; MFI's own errors are `-1000` (allocation
!> failure) and `-1001` (invalid wrapper argument). When `info` is absent
!> only MFI's own errors abort the program: LAPACK argument errors and
!> convergence failures are discarded.
pure subroutine mfi_dbdsvdx(d, e, s, uplo, vl, vu, il, iu, z, ns, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: d(:)
    real(REAL64), intent(inout) :: e(:)
    real(REAL64), intent(out) :: s(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    real(REAL64), intent(in),  optional :: vl, vu
    integer,     intent(in),  optional :: il, iu
    real(REAL64), intent(out), optional, target :: z(:,:)
    integer,     intent(out), optional :: ns
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobz, range
    integer :: n, ldz, local_il, local_iu, allocation_status, deallocation_status
    real(REAL64) :: local_vl, local_vu
    integer :: local_ns
    real(REAL64), pointer :: work(:)
    integer,     pointer :: iwork(:)
    local_ns = 0
    work => null()
    iwork => null()
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    n = size(d)
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    if (size(e) < n-1 .or. size(s) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(z)) then
        ! Z holds U and V stacked: (2*n, ns) with ns unknown in advance
        if (n > 0 .and. (size(z,1) < 2*n .or. size(z,2) < n+1)) then
            local_info = -1001
            goto 404
        end if
        jobz = 'V'
        ldz = max(1, size(z,1))
    else
        jobz = 'N'
        ldz = 1
    end if
    if ((present(vl) .or. present(vu)) .and. (present(il) .or. present(iu))) then
        local_info = -1001
        goto 404
    else if (present(vl) .or. present(vu)) then
        range = 'V'
    else if (present(il) .or. present(iu)) then
        range = 'I'
    else
        range = 'A'
    end if
    if (present(il)) then; local_il = il; else; local_il = 1; end if
    if (present(iu)) then; local_iu = iu; else; local_iu = n; end if
    if (present(vl)) then; local_vl = vl; else; local_vl = -huge(0.0_wp); end if
    if (present(vu)) then; local_vu = vu; else; local_vu = huge(0.0_wp); end if
    allocate(work(max(1,14*n)), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(iwork(max(1,12*n)), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    if (present(z)) then
        call f77_bdsvdx(local_uplo, jobz, range, n, d, e, local_vl, local_vu, &
                          local_il, local_iu, local_ns, s, z, ldz, work, iwork, local_info)
    else
        block
            real(REAL64) :: z_dummy(1,1)
            z_dummy = 0.0_wp
            call f77_bdsvdx(local_uplo, jobz, range, n, d, e, local_vl, local_vu, &
                              local_il, local_iu, local_ns, s, z_dummy, ldz, work, &
                              iwork, local_info)
        end block
    end if

    ! Error handling
 404 continue
    if (present(ns)) ns = local_ns
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_bdsvdx', local_info)
    end if
end subroutine
end module

