module mfi_lapack_steqr
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for STEQR.
!> Supports s, d.
!> See also:
!> [[f77_steqr:ssteqr]], [[f77_steqr:dsteqr]].
interface mfi_steqr
    module procedure :: mfi_ssteqr
    module procedure :: mfi_dsteqr
end interface

contains

!> Modern interface for [[f77_steqr:f77_steqr]].
!> See also: [[mfi_steqr]], [[f77_steqr]].
!> Computes all eigenvalues and, optionally, eigenvectors of a real
!> symmetric tridiagonal matrix (implicit QL/QR), like [[mfi_stev]].
!>
!> When `z` is present it must contain the identity on entry (it is
!> overwritten with the eigenvectors, `compz='I'`); when absent only the
!> eigenvalues are computed (`compz='N'`). Use the f77 interface for the
!> `compz='V'` accumulation mode.
!>
!> `info` follows the LAPACK convention (`> 0`: failed to converge; it is
!> only returned, not raised); MFI's own errors are `-1000` (allocation
!> failure) and `-1001` (short `e`/`z`).
pure subroutine mfi_ssteqr(d, e, z, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: d(:)
    real(REAL32), intent(inout) :: e(:)
    real(REAL32), intent(inout), optional :: z(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldz, allocation_status, deallocation_status
    character :: compz
    real(REAL32) :: s_z(1,1)
    real(REAL32), allocatable :: work(:)
    n = size(d)
    if (size(e) < max(0,n-1)) then
        local_info = -1001
        goto 404
    end if
    if (present(z)) then
        if (n > 0 .and. (size(z,1) < max(1,n) .or. size(z,2) < n)) then
            local_info = -1001
            goto 404
        end if
        compz = 'I'
        ldz = max(1,size(z,1))
    else
        compz = 'N'
        ldz = 1
    end if
    allocate(work(max(1,2*n-2)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
    else if (present(z)) then
        call f77_steqr(compz, n, d, e, z, ldz, work, local_info)
    else
        call f77_steqr(compz, n, d, e, s_z, ldz, work, local_info)
    end if
    if (allocated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
 404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_steqr', local_info)
    end if
end subroutine
!> Modern interface for [[f77_steqr:f77_steqr]].
!> See also: [[mfi_steqr]], [[f77_steqr]].
!> Computes all eigenvalues and, optionally, eigenvectors of a real
!> symmetric tridiagonal matrix (implicit QL/QR), like [[mfi_stev]].
!>
!> When `z` is present it must contain the identity on entry (it is
!> overwritten with the eigenvectors, `compz='I'`); when absent only the
!> eigenvalues are computed (`compz='N'`). Use the f77 interface for the
!> `compz='V'` accumulation mode.
!>
!> `info` follows the LAPACK convention (`> 0`: failed to converge; it is
!> only returned, not raised); MFI's own errors are `-1000` (allocation
!> failure) and `-1001` (short `e`/`z`).
pure subroutine mfi_dsteqr(d, e, z, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: d(:)
    real(REAL64), intent(inout) :: e(:)
    real(REAL64), intent(inout), optional :: z(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldz, allocation_status, deallocation_status
    character :: compz
    real(REAL64) :: s_z(1,1)
    real(REAL64), allocatable :: work(:)
    n = size(d)
    if (size(e) < max(0,n-1)) then
        local_info = -1001
        goto 404
    end if
    if (present(z)) then
        if (n > 0 .and. (size(z,1) < max(1,n) .or. size(z,2) < n)) then
            local_info = -1001
            goto 404
        end if
        compz = 'I'
        ldz = max(1,size(z,1))
    else
        compz = 'N'
        ldz = 1
    end if
    allocate(work(max(1,2*n-2)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
    else if (present(z)) then
        call f77_steqr(compz, n, d, e, z, ldz, work, local_info)
    else
        call f77_steqr(compz, n, d, e, s_z, ldz, work, local_info)
    end if
    if (allocated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
 404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_steqr', local_info)
    end if
end subroutine
end module

