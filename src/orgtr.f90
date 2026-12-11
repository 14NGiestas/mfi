module mfi_lapack_orgtr
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for ORGTR.
!> Supports s, d.
!> See also:
!> [[f77_orgtr:sorgtr]], [[f77_orgtr:dorgtr]].
interface mfi_orgtr
    module procedure :: mfi_sorgtr
    module procedure :: mfi_dorgtr
end interface

contains

!> Modern interface for [[f77_orgtr:f77_orgtr]].
!> See also: [[mfi_orgtr]], [[f77_orgtr]].
!> Generates the orthogonal/unitary matrix \( Q \) from the elementary
!> reflectors returned by [[mfi_sytrd]]/[[mfi_hetrd]].
!>
!> `uplo` selects the stored triangle (default `'U'`); `tau` comes from the
!> reduction. `info` follows the LAPACK convention; MFI's own errors are
!> `-1000` (allocation failure) and `-1001` (invalid `uplo` or short `tau`).
pure subroutine mfi_sorgtr(a, tau, uplo, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(in) :: tau(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, lwork, allocation_status, deallocation_status
    real(REAL32), pointer :: work(:)
    real(REAL32) :: s_work(1)
    work => null()
    lda = max(1,size(a,1))
    n = size(a,2)
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    if (size(tau) < max(0,n-1)) then
        local_info = -1001
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_orgtr(local_uplo, n, a, lda, tau, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_orgtr(local_uplo, n, a, lda, tau, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_orgtr', local_info)
    end if
end subroutine
!> Modern interface for [[f77_orgtr:f77_orgtr]].
!> See also: [[mfi_orgtr]], [[f77_orgtr]].
!> Generates the orthogonal/unitary matrix \( Q \) from the elementary
!> reflectors returned by [[mfi_sytrd]]/[[mfi_hetrd]].
!>
!> `uplo` selects the stored triangle (default `'U'`); `tau` comes from the
!> reduction. `info` follows the LAPACK convention; MFI's own errors are
!> `-1000` (allocation failure) and `-1001` (invalid `uplo` or short `tau`).
pure subroutine mfi_dorgtr(a, tau, uplo, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(in) :: tau(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, lwork, allocation_status, deallocation_status
    real(REAL64), pointer :: work(:)
    real(REAL64) :: s_work(1)
    work => null()
    lda = max(1,size(a,1))
    n = size(a,2)
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    if (size(tau) < max(0,n-1)) then
        local_info = -1001
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_orgtr(local_uplo, n, a, lda, tau, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_orgtr(local_uplo, n, a, lda, tau, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_orgtr', local_info)
    end if
end subroutine
end module

