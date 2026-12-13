module mfi_lapack_gtcon
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GTCON.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gtcon:sgtcon]], [[f77_gtcon:dgtcon]], [[f77_gtcon:cgtcon]], [[f77_gtcon:zgtcon]].
interface mfi_gtcon
    module procedure :: mfi_sgtcon
    module procedure :: mfi_dgtcon
    module procedure :: mfi_cgtcon
    module procedure :: mfi_zgtcon
end interface

contains

!> Modern interface for [[f77_gtcon:f77_gtcon]].
!> See also: [[mfi_gtcon]], [[f77_gtcon]].
!> Estimates the reciprocal condition number of a general tridiagonal
!> matrix factored by [[mfi_gttrf]]: `dl`, `d`, `du`, `du2` and `ipiv`
!> are its outputs. `anorm` is the norm of the original matrix.
!>
!> `norm` (`'1'` default, `'O'` or `'I'`) selects the norm.
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (short `dl`/`du`/`du2`/`ipiv`).
pure subroutine mfi_sgtcon(dl, d, du, du2, ipiv, anorm, rcond, norm, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: dl(:)
    real(REAL32), intent(in) :: d(:)
    real(REAL32), intent(in) :: du(:)
    real(REAL32), intent(in) :: du2(:)
    integer, intent(in) :: ipiv(:)
    character, intent(in), optional :: norm
    character :: local_norm
    real(REAL32), intent(in) :: anorm
    real(REAL32), intent(out) :: rcond
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, allocation_status, deallocation_status
    real(REAL32), allocatable :: work(:)
    integer, allocatable :: iwork(:)
    n = size(d)
    local_info = 0
    allocation_status = 0
    if (size(dl) < max(0,n-1) .or. size(du) < max(0,n-1) .or. &
        size(du2) < max(0,n-2) .or. size(ipiv) < n) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) allocate(iwork(max(1,n)), stat=allocation_status)
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    if (allocation_status == 0) then
        call f77_gtcon(local_norm, n, dl, d, du, du2, ipiv, anorm, rcond, work, iwork, local_info)
    end if
    if (allocation_status /= 0) local_info = -1000

    ! Error handling
 404 continue
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (allocated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gtcon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gtcon:f77_gtcon]].
!> See also: [[mfi_gtcon]], [[f77_gtcon]].
!> Estimates the reciprocal condition number of a general tridiagonal
!> matrix factored by [[mfi_gttrf]]: `dl`, `d`, `du`, `du2` and `ipiv`
!> are its outputs. `anorm` is the norm of the original matrix.
!>
!> `norm` (`'1'` default, `'O'` or `'I'`) selects the norm.
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (short `dl`/`du`/`du2`/`ipiv`).
pure subroutine mfi_dgtcon(dl, d, du, du2, ipiv, anorm, rcond, norm, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: dl(:)
    real(REAL64), intent(in) :: d(:)
    real(REAL64), intent(in) :: du(:)
    real(REAL64), intent(in) :: du2(:)
    integer, intent(in) :: ipiv(:)
    character, intent(in), optional :: norm
    character :: local_norm
    real(REAL64), intent(in) :: anorm
    real(REAL64), intent(out) :: rcond
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, allocation_status, deallocation_status
    real(REAL64), allocatable :: work(:)
    integer, allocatable :: iwork(:)
    n = size(d)
    local_info = 0
    allocation_status = 0
    if (size(dl) < max(0,n-1) .or. size(du) < max(0,n-1) .or. &
        size(du2) < max(0,n-2) .or. size(ipiv) < n) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) allocate(iwork(max(1,n)), stat=allocation_status)
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    if (allocation_status == 0) then
        call f77_gtcon(local_norm, n, dl, d, du, du2, ipiv, anorm, rcond, work, iwork, local_info)
    end if
    if (allocation_status /= 0) local_info = -1000

    ! Error handling
 404 continue
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (allocated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gtcon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gtcon:f77_gtcon]].
!> See also: [[mfi_gtcon]], [[f77_gtcon]].
!> Estimates the reciprocal condition number of a general tridiagonal
!> matrix factored by [[mfi_gttrf]]: `dl`, `d`, `du`, `du2` and `ipiv`
!> are its outputs. `anorm` is the norm of the original matrix.
!>
!> `norm` (`'1'` default, `'O'` or `'I'`) selects the norm.
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (short `dl`/`du`/`du2`/`ipiv`).
pure subroutine mfi_cgtcon(dl, d, du, du2, ipiv, anorm, rcond, norm, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: dl(:)
    complex(REAL32), intent(in) :: d(:)
    complex(REAL32), intent(in) :: du(:)
    complex(REAL32), intent(in) :: du2(:)
    integer, intent(in) :: ipiv(:)
    character, intent(in), optional :: norm
    character :: local_norm
    real(REAL32), intent(in) :: anorm
    real(REAL32), intent(out) :: rcond
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, allocation_status, deallocation_status
    complex(REAL32), allocatable :: work(:)
    n = size(d)
    local_info = 0
    allocation_status = 0
    if (size(dl) < max(0,n-1) .or. size(du) < max(0,n-1) .or. &
        size(du2) < max(0,n-2) .or. size(ipiv) < n) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    if (allocation_status == 0) then
        call f77_gtcon(local_norm, n, dl, d, du, du2, ipiv, anorm, rcond, work, local_info)
    end if
    if (allocation_status /= 0) local_info = -1000

    ! Error handling
 404 continue
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gtcon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gtcon:f77_gtcon]].
!> See also: [[mfi_gtcon]], [[f77_gtcon]].
!> Estimates the reciprocal condition number of a general tridiagonal
!> matrix factored by [[mfi_gttrf]]: `dl`, `d`, `du`, `du2` and `ipiv`
!> are its outputs. `anorm` is the norm of the original matrix.
!>
!> `norm` (`'1'` default, `'O'` or `'I'`) selects the norm.
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (short `dl`/`du`/`du2`/`ipiv`).
pure subroutine mfi_zgtcon(dl, d, du, du2, ipiv, anorm, rcond, norm, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: dl(:)
    complex(REAL64), intent(in) :: d(:)
    complex(REAL64), intent(in) :: du(:)
    complex(REAL64), intent(in) :: du2(:)
    integer, intent(in) :: ipiv(:)
    character, intent(in), optional :: norm
    character :: local_norm
    real(REAL64), intent(in) :: anorm
    real(REAL64), intent(out) :: rcond
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, allocation_status, deallocation_status
    complex(REAL64), allocatable :: work(:)
    n = size(d)
    local_info = 0
    allocation_status = 0
    if (size(dl) < max(0,n-1) .or. size(du) < max(0,n-1) .or. &
        size(du2) < max(0,n-2) .or. size(ipiv) < n) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    if (allocation_status == 0) then
        call f77_gtcon(local_norm, n, dl, d, du, du2, ipiv, anorm, rcond, work, local_info)
    end if
    if (allocation_status /= 0) local_info = -1000

    ! Error handling
 404 continue
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gtcon', local_info)
    end if
end subroutine
end module

