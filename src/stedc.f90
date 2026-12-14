module mfi_lapack_stedc
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for STEDC.
!> Supports s, d.
!> See also:
!> [[f77_stedc:sstedc]], [[f77_stedc:dstedc]].
interface mfi_stedc
    module procedure :: mfi_sstedc
    module procedure :: mfi_dstedc
end interface

contains

!> Modern interface for [[f77_stedc:f77_stedc]].
!> See also: [[mfi_stedc]], [[f77_stedc]].
!> Computes all eigenvalues and, optionally, eigenvectors of a real
!> symmetric tridiagonal matrix with divide and conquer. `d` is the
!> diagonal and `e` the subdiagonal (both real).
!>
!> When `z` is present it is overwritten with the eigenvectors
!> (`compz='I'`); when absent only the eigenvalues are computed
!> (`compz='N'`). Use the f77 interface for `compz='V'`.
!>
!> `info` follows the LAPACK convention (`> 0`: failed to converge, only
!> returned, never raised); MFI's own errors are `-1000` (allocation
!> failure) and `-1001` (short `e`/`z`).
pure subroutine mfi_sstedc(d, e, z, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: d(:)
    real(REAL32), intent(inout) :: e(:)
    real(REAL32), intent(inout), optional :: z(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldz, lwork, liwork, allocation_status, deallocation_status
    character :: compz
    real(REAL32) :: s_z(1,1)
    real(REAL32), allocatable :: work(:)
    integer, allocatable :: iwork(:)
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

    ! Retrieve work array sizes
    allocate(work(1), iwork(1), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    lwork = -1
    liwork = -1
    if (present(z)) then
        call f77_stedc(compz, n, d, e, z, ldz, work, lwork, iwork, liwork, local_info)
    else
        call f77_stedc(compz, n, d, e, s_z, ldz, work, lwork, iwork, liwork, local_info)
    end if
    if (local_info /= 0) then
        deallocate(work, iwork)
        goto 404
    end if
    lwork = max(1, nint(work(1)))
    liwork = max(1, iwork(1))
    deallocate(work, iwork)
    allocate(work(lwork), iwork(liwork), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
    else if (present(z)) then
        call f77_stedc(compz, n, d, e, z, ldz, work, lwork, iwork, liwork, local_info)
    else
        call f77_stedc(compz, n, d, e, s_z, ldz, work, lwork, iwork, liwork, local_info)
    end if
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (allocated(iwork)) deallocate(iwork, stat=deallocation_status)

    ! Error handling
 404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_stedc', local_info)
    end if
end subroutine
!> Modern interface for [[f77_stedc:f77_stedc]].
!> See also: [[mfi_stedc]], [[f77_stedc]].
!> Computes all eigenvalues and, optionally, eigenvectors of a real
!> symmetric tridiagonal matrix with divide and conquer. `d` is the
!> diagonal and `e` the subdiagonal (both real).
!>
!> When `z` is present it is overwritten with the eigenvectors
!> (`compz='I'`); when absent only the eigenvalues are computed
!> (`compz='N'`). Use the f77 interface for `compz='V'`.
!>
!> `info` follows the LAPACK convention (`> 0`: failed to converge, only
!> returned, never raised); MFI's own errors are `-1000` (allocation
!> failure) and `-1001` (short `e`/`z`).
pure subroutine mfi_dstedc(d, e, z, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: d(:)
    real(REAL64), intent(inout) :: e(:)
    real(REAL64), intent(inout), optional :: z(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldz, lwork, liwork, allocation_status, deallocation_status
    character :: compz
    real(REAL64) :: s_z(1,1)
    real(REAL64), allocatable :: work(:)
    integer, allocatable :: iwork(:)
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

    ! Retrieve work array sizes
    allocate(work(1), iwork(1), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    lwork = -1
    liwork = -1
    if (present(z)) then
        call f77_stedc(compz, n, d, e, z, ldz, work, lwork, iwork, liwork, local_info)
    else
        call f77_stedc(compz, n, d, e, s_z, ldz, work, lwork, iwork, liwork, local_info)
    end if
    if (local_info /= 0) then
        deallocate(work, iwork)
        goto 404
    end if
    lwork = max(1, nint(work(1)))
    liwork = max(1, iwork(1))
    deallocate(work, iwork)
    allocate(work(lwork), iwork(liwork), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
    else if (present(z)) then
        call f77_stedc(compz, n, d, e, z, ldz, work, lwork, iwork, liwork, local_info)
    else
        call f77_stedc(compz, n, d, e, s_z, ldz, work, lwork, iwork, liwork, local_info)
    end if
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (allocated(iwork)) deallocate(iwork, stat=deallocation_status)

    ! Error handling
 404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_stedc', local_info)
    end if
end subroutine
end module

