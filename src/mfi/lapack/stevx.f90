module mfi_lapack_stevx
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for STEVX.
!> Supports s, d.
!> See also:
!> [[f77_stevx:sstevx]], [[f77_stevx:dstevx]].
interface mfi_stevx
    module procedure :: mfi_sstevx
    module procedure :: mfi_dstevx
end interface

contains

!> Modern interface for [[f77_stevx:f77_stevx]].
!> See also: [[mfi_stevx]], [[f77_stevx]].
!> Computes selected eigenvalues and, optionally, eigenvectors of a real
!> symmetric tridiagonal matrix, where `d` holds the `n` diagonal and `e`
!> the `n-1` off-diagonal elements.
!>
!> The selection follows LAPACK's `range`: all eigenvalues by default,
!> the half-open interval `(vl, vu]` when `vl`/`vu` are given, or the
!> `il`-th through `iu`-th eigenvalues when `il`/`iu` are given (giving
!> both kinds of bounds is an error). `z` (at least `n x n`) returns the
!> eigenvectors when present, `m` the number found, `ifail` the indices
!> that failed to converge.
!>
!> `d` and `e` may be rescaled by LAPACK. `info` follows the LAPACK
!> convention; MFI's own errors are `-1000` (allocation failure) and
!> `-1001` (invalid wrapper argument). When `info` is absent only MFI's
!> own errors abort the program; LAPACK's positive warnings are discarded.
pure subroutine mfi_sstevx(d, e, w, vl, vu, il, iu, abstol, z, m, ifail, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: d(:)
    real(REAL32), intent(inout) :: e(:)
    real(REAL32), intent(out) :: w(:)
    real(REAL32), intent(in),  optional :: vl, vu, abstol
    integer,     intent(in),  optional :: il, iu
    real(REAL32), intent(out), optional, target :: z(:,:)
    integer,     intent(out), optional :: m
    integer,     intent(out), optional, target :: ifail(:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobz, range
    integer :: n, ldz, allocation_status, deallocation_status
    integer :: local_m, local_il, local_iu
    real(REAL32) :: local_vl, local_vu, local_abstol
    real(REAL32), pointer :: work(:)
    integer,     pointer :: iwork(:), local_ifail(:)
    real(REAL32) :: z_dummy(1,1)
    logical :: owned_ifail
    work => null()
    iwork => null()
    local_ifail => null()
    owned_ifail = .false.
    local_m = 0
    n = size(d)
    if (size(e) < n-1 .or. size(w) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(z)) then
        if (n > 0 .and. (size(z,1) < n .or. size(z,2) < n)) then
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
    if (present(abstol)) then; local_abstol = abstol; else; local_abstol = 0.0_wp; end if
    if (present(ifail)) then
        if (size(ifail) < n) then
            local_info = -1001
            goto 404
        end if
        local_ifail => ifail
    else
        allocate(local_ifail(max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
        owned_ifail = .true.
    end if
    allocate(work(max(1,5*n)), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(iwork(max(1,5*n)), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    if (present(z)) then
        call f77_stevx(jobz, range, n, d, e, local_vl, local_vu, local_il, &
                          local_iu, local_abstol, local_m, w, z, ldz, work, iwork, &
                          local_ifail, local_info)
    else
        call f77_stevx(jobz, range, n, d, e, local_vl, local_vu, local_il, &
                          local_iu, local_abstol, local_m, w, z_dummy, ldz, work, &
                          iwork, local_ifail, local_info)
    end if
    if (present(m)) m = local_m

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (owned_ifail .and. associated(local_ifail)) &
        deallocate(local_ifail, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_stevx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_stevx:f77_stevx]].
!> See also: [[mfi_stevx]], [[f77_stevx]].
!> Computes selected eigenvalues and, optionally, eigenvectors of a real
!> symmetric tridiagonal matrix, where `d` holds the `n` diagonal and `e`
!> the `n-1` off-diagonal elements.
!>
!> The selection follows LAPACK's `range`: all eigenvalues by default,
!> the half-open interval `(vl, vu]` when `vl`/`vu` are given, or the
!> `il`-th through `iu`-th eigenvalues when `il`/`iu` are given (giving
!> both kinds of bounds is an error). `z` (at least `n x n`) returns the
!> eigenvectors when present, `m` the number found, `ifail` the indices
!> that failed to converge.
!>
!> `d` and `e` may be rescaled by LAPACK. `info` follows the LAPACK
!> convention; MFI's own errors are `-1000` (allocation failure) and
!> `-1001` (invalid wrapper argument). When `info` is absent only MFI's
!> own errors abort the program; LAPACK's positive warnings are discarded.
pure subroutine mfi_dstevx(d, e, w, vl, vu, il, iu, abstol, z, m, ifail, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: d(:)
    real(REAL64), intent(inout) :: e(:)
    real(REAL64), intent(out) :: w(:)
    real(REAL64), intent(in),  optional :: vl, vu, abstol
    integer,     intent(in),  optional :: il, iu
    real(REAL64), intent(out), optional, target :: z(:,:)
    integer,     intent(out), optional :: m
    integer,     intent(out), optional, target :: ifail(:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobz, range
    integer :: n, ldz, allocation_status, deallocation_status
    integer :: local_m, local_il, local_iu
    real(REAL64) :: local_vl, local_vu, local_abstol
    real(REAL64), pointer :: work(:)
    integer,     pointer :: iwork(:), local_ifail(:)
    real(REAL64) :: z_dummy(1,1)
    logical :: owned_ifail
    work => null()
    iwork => null()
    local_ifail => null()
    owned_ifail = .false.
    local_m = 0
    n = size(d)
    if (size(e) < n-1 .or. size(w) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(z)) then
        if (n > 0 .and. (size(z,1) < n .or. size(z,2) < n)) then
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
    if (present(abstol)) then; local_abstol = abstol; else; local_abstol = 0.0_wp; end if
    if (present(ifail)) then
        if (size(ifail) < n) then
            local_info = -1001
            goto 404
        end if
        local_ifail => ifail
    else
        allocate(local_ifail(max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
        owned_ifail = .true.
    end if
    allocate(work(max(1,5*n)), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(iwork(max(1,5*n)), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    if (present(z)) then
        call f77_stevx(jobz, range, n, d, e, local_vl, local_vu, local_il, &
                          local_iu, local_abstol, local_m, w, z, ldz, work, iwork, &
                          local_ifail, local_info)
    else
        call f77_stevx(jobz, range, n, d, e, local_vl, local_vu, local_il, &
                          local_iu, local_abstol, local_m, w, z_dummy, ldz, work, &
                          iwork, local_ifail, local_info)
    end if
    if (present(m)) m = local_m

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (owned_ifail .and. associated(local_ifail)) &
        deallocate(local_ifail, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_stevx', local_info)
    end if
end subroutine
end module

