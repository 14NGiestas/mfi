module mfi_lapack_spcon
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for SPCON.
!> Supports s, d.
!> See also:
!> [[f77_spcon:sspcon]], [[f77_spcon:dspcon]].
interface mfi_spcon
    module procedure :: mfi_sspcon
    module procedure :: mfi_dspcon
end interface

contains

!> Modern interface for [[f77_spcon:f77_spcon]].
!> See also: [[mfi_spcon]], [[f77_spcon]].
!> Estimates the reciprocal condition number (1-norm) of a
!> symmetric/Hermitian indefinite matrix in packed storage, using the
!> factors from the matching `mfi_?ptrf` (`ap` and `ipiv` are its outputs).
!> `anorm` is the 1-norm of the original matrix.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid `uplo` or short `ipiv`).
pure subroutine mfi_sspcon(ap, ipiv, anorm, rcond, uplo, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: ap(:)
    integer, intent(in) :: ipiv(:)
    real(REAL32), intent(in) :: anorm
    real(REAL32), intent(out) :: rcond
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, apn, allocation_status, deallocation_status
    real(REAL32), allocatable :: work(:)
    integer, allocatable :: iwork(:)
    apn = size(ap)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. size(ipiv) < n) then
        local_info = -1001
        goto 404
    end if
    allocation_status = 0
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) &
        allocate(iwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_spcon(local_uplo, n, ap, ipiv, anorm, rcond, work, iwork, local_info)
    else
        local_info = -1000
    end if
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (allocated(iwork)) deallocate(iwork, stat=deallocation_status)
 404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_spcon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_spcon:f77_spcon]].
!> See also: [[mfi_spcon]], [[f77_spcon]].
!> Estimates the reciprocal condition number (1-norm) of a
!> symmetric/Hermitian indefinite matrix in packed storage, using the
!> factors from the matching `mfi_?ptrf` (`ap` and `ipiv` are its outputs).
!> `anorm` is the 1-norm of the original matrix.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid `uplo` or short `ipiv`).
pure subroutine mfi_dspcon(ap, ipiv, anorm, rcond, uplo, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: ap(:)
    integer, intent(in) :: ipiv(:)
    real(REAL64), intent(in) :: anorm
    real(REAL64), intent(out) :: rcond
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, apn, allocation_status, deallocation_status
    real(REAL64), allocatable :: work(:)
    integer, allocatable :: iwork(:)
    apn = size(ap)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. size(ipiv) < n) then
        local_info = -1001
        goto 404
    end if
    allocation_status = 0
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) &
        allocate(iwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_spcon(local_uplo, n, ap, ipiv, anorm, rcond, work, iwork, local_info)
    else
        local_info = -1000
    end if
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (allocated(iwork)) deallocate(iwork, stat=deallocation_status)
 404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_spcon', local_info)
    end if
end subroutine
end module

