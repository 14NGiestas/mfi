module mfi_lapack_stevd
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for STEVD.
!> Supports s, d.
!> See also:
!> [[f77_stevd:sstevd]], [[f77_stevd:dstevd]].
interface mfi_stevd
    module procedure :: mfi_sstevd
    module procedure :: mfi_dstevd
end interface

contains

!> Modern interface for [[f77_stevd:f77_stevd]].
!> See also: [[mfi_stevd]], [[f77_stevd]].
!> Computes all eigenvalues and, optionally, eigenvectors of a real
!> symmetric tridiagonal matrix with divide and conquer (the driver on top
!> of [[mfi_stedc]]). `d` is the diagonal (eigenvalues on exit) and `e` the
!> subdiagonal (destroyed).
!>
!> When `z` is present it is overwritten with the eigenvectors
!> (`jobz='V'`, LAPACK initializes it); when absent only eigenvalues are
!> computed (`jobz='N'`). `info` follows the LAPACK convention (`> 0`:
!> failed to converge, returned but not raised); MFI's own error is
!> `-1001` (short `e`/`z`).
pure subroutine mfi_sstevd(d, e, z, info)
    real(REAL32), intent(inout) :: d(:)
    real(REAL32), intent(inout) :: e(:)
    real(REAL32), intent(inout), optional :: z(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldz, lwork, liwork, allocation_status, deallocation_status
    character :: local_jobz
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
        ldz = max(1,size(z,1))
        local_jobz = 'V'
    else
        ldz = 1
        local_jobz = 'N'
    end if

    ! Retrieve work array sizes
    allocate(work(1), iwork(1), stat=allocation_status)
    if (allocation_status /= 0) then
        if (allocated(work)) deallocate(work)
        if (allocated(iwork)) deallocate(iwork)
        local_info = -1000
        goto 404
    end if
    lwork = -1
    liwork = -1
    if (present(z)) then
        call f77_stevd(local_jobz, n, d, e, z, ldz, work, lwork, iwork, liwork, local_info)
    else
        call f77_stevd(local_jobz, n, d, e, s_z, ldz, work, lwork, iwork, liwork, local_info)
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
        call f77_stevd(local_jobz, n, d, e, z, ldz, work, lwork, iwork, liwork, local_info)
    else
        call f77_stevd(local_jobz, n, d, e, s_z, ldz, work, lwork, iwork, liwork, local_info)
    end if
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (allocated(iwork)) deallocate(iwork, stat=deallocation_status)

    ! Error handling
 404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_stevd', local_info)
    end if
end subroutine
!> Modern interface for [[f77_stevd:f77_stevd]].
!> See also: [[mfi_stevd]], [[f77_stevd]].
!> Computes all eigenvalues and, optionally, eigenvectors of a real
!> symmetric tridiagonal matrix with divide and conquer (the driver on top
!> of [[mfi_stedc]]). `d` is the diagonal (eigenvalues on exit) and `e` the
!> subdiagonal (destroyed).
!>
!> When `z` is present it is overwritten with the eigenvectors
!> (`jobz='V'`, LAPACK initializes it); when absent only eigenvalues are
!> computed (`jobz='N'`). `info` follows the LAPACK convention (`> 0`:
!> failed to converge, returned but not raised); MFI's own error is
!> `-1001` (short `e`/`z`).
pure subroutine mfi_dstevd(d, e, z, info)
    real(REAL64), intent(inout) :: d(:)
    real(REAL64), intent(inout) :: e(:)
    real(REAL64), intent(inout), optional :: z(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldz, lwork, liwork, allocation_status, deallocation_status
    character :: local_jobz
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
        ldz = max(1,size(z,1))
        local_jobz = 'V'
    else
        ldz = 1
        local_jobz = 'N'
    end if

    ! Retrieve work array sizes
    allocate(work(1), iwork(1), stat=allocation_status)
    if (allocation_status /= 0) then
        if (allocated(work)) deallocate(work)
        if (allocated(iwork)) deallocate(iwork)
        local_info = -1000
        goto 404
    end if
    lwork = -1
    liwork = -1
    if (present(z)) then
        call f77_stevd(local_jobz, n, d, e, z, ldz, work, lwork, iwork, liwork, local_info)
    else
        call f77_stevd(local_jobz, n, d, e, s_z, ldz, work, lwork, iwork, liwork, local_info)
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
        call f77_stevd(local_jobz, n, d, e, z, ldz, work, lwork, iwork, liwork, local_info)
    else
        call f77_stevd(local_jobz, n, d, e, s_z, ldz, work, lwork, iwork, liwork, local_info)
    end if
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (allocated(iwork)) deallocate(iwork, stat=deallocation_status)

    ! Error handling
 404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_stevd', local_info)
    end if
end subroutine
end module

