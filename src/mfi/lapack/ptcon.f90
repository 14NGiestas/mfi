module mfi_lapack_ptcon
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for PTCON.
!> Supports s, d, c, z.
!> See also:
!> [[f77_ptcon:sptcon]], [[f77_ptcon:dptcon]], [[f77_ptcon:cptcon]], [[f77_ptcon:zptcon]].
interface mfi_ptcon
    module procedure :: mfi_sptcon
    module procedure :: mfi_dptcon
    module procedure :: mfi_cptcon
    module procedure :: mfi_zptcon
end interface

contains

!> Modern interface for [[f77_ptcon:f77_ptcon]].
!> See also: [[mfi_ptcon]], [[f77_ptcon]].
!> Estimates the reciprocal condition number of a positive definite
!> tridiagonal matrix factored by `?pttrf`: `d` is the diagonal (real) and
!> `e` the subdiagonal. `anorm` is the norm of the original matrix.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (short `e`).
pure subroutine mfi_sptcon(d, e, anorm, rcond, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: d(:)
    real(REAL32), intent(in) :: e(:)
    real(REAL32), intent(in) :: anorm
    real(REAL32), intent(out) :: rcond
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, allocation_status, deallocation_status
    real(REAL32), allocatable :: work(:)
    n = size(d)
    local_info = 0
    allocation_status = 0
    if (size(e) < max(0,n-1)) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ptcon(n, d, e, anorm, rcond, work, local_info)
    end if
    if (allocation_status /= 0) local_info = -1000

    ! Error handling
 404 continue
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ptcon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ptcon:f77_ptcon]].
!> See also: [[mfi_ptcon]], [[f77_ptcon]].
!> Estimates the reciprocal condition number of a positive definite
!> tridiagonal matrix factored by `?pttrf`: `d` is the diagonal (real) and
!> `e` the subdiagonal. `anorm` is the norm of the original matrix.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (short `e`).
pure subroutine mfi_dptcon(d, e, anorm, rcond, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: d(:)
    real(REAL64), intent(in) :: e(:)
    real(REAL64), intent(in) :: anorm
    real(REAL64), intent(out) :: rcond
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, allocation_status, deallocation_status
    real(REAL64), allocatable :: work(:)
    n = size(d)
    local_info = 0
    allocation_status = 0
    if (size(e) < max(0,n-1)) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ptcon(n, d, e, anorm, rcond, work, local_info)
    end if
    if (allocation_status /= 0) local_info = -1000

    ! Error handling
 404 continue
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ptcon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ptcon:f77_ptcon]].
!> See also: [[mfi_ptcon]], [[f77_ptcon]].
!> Estimates the reciprocal condition number of a positive definite
!> tridiagonal matrix factored by `?pttrf`: `d` is the diagonal (real) and
!> `e` the subdiagonal. `anorm` is the norm of the original matrix.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (short `e`).
pure subroutine mfi_cptcon(d, e, anorm, rcond, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: d(:)
    complex(REAL32), intent(in) :: e(:)
    real(REAL32), intent(in) :: anorm
    real(REAL32), intent(out) :: rcond
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, allocation_status, deallocation_status
    real(REAL32), allocatable :: work(:)
    n = size(d)
    local_info = 0
    allocation_status = 0
    if (size(e) < max(0,n-1)) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ptcon(n, d, e, anorm, rcond, work, local_info)
    end if
    if (allocation_status /= 0) local_info = -1000

    ! Error handling
 404 continue
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ptcon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ptcon:f77_ptcon]].
!> See also: [[mfi_ptcon]], [[f77_ptcon]].
!> Estimates the reciprocal condition number of a positive definite
!> tridiagonal matrix factored by `?pttrf`: `d` is the diagonal (real) and
!> `e` the subdiagonal. `anorm` is the norm of the original matrix.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (short `e`).
pure subroutine mfi_zptcon(d, e, anorm, rcond, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: d(:)
    complex(REAL64), intent(in) :: e(:)
    real(REAL64), intent(in) :: anorm
    real(REAL64), intent(out) :: rcond
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, allocation_status, deallocation_status
    real(REAL64), allocatable :: work(:)
    n = size(d)
    local_info = 0
    allocation_status = 0
    if (size(e) < max(0,n-1)) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ptcon(n, d, e, anorm, rcond, work, local_info)
    end if
    if (allocation_status /= 0) local_info = -1000

    ! Error handling
 404 continue
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ptcon', local_info)
    end if
end subroutine
end module

