module mfi_lapack_trcon
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for TRCON.
!> Supports s, d, c, z.
!> See also:
!> [[f77_trcon:strcon]], [[f77_trcon:dtrcon]], [[f77_trcon:ctrcon]], [[f77_trcon:ztrcon]].
interface mfi_trcon
    module procedure :: mfi_strcon
    module procedure :: mfi_dtrcon
    module procedure :: mfi_ctrcon
    module procedure :: mfi_ztrcon
end interface

contains

!> Modern interface for [[f77_trcon:f77_trcon]].
!> See also: [[mfi_trcon]], [[f77_trcon]].
!> Estimates the reciprocal of the condition number of a triangular
!> matrix in the 1-norm (`norm='1'`, the default, or `'O'`) or the
!> infinity-norm (`norm='I'`). `uplo` selects the stored triangle
!> (default `'U'`) and `diag` whether the diagonal is unit (default `'N'`).
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (`a` has fewer than `n` rows).
pure subroutine mfi_strcon(a, rcond, norm, uplo, diag, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: a(:,:)
    real(REAL32), intent(out) :: rcond
    character, intent(in), optional :: norm
    character :: local_norm
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, allocation_status, deallocation_status
    real(REAL32), allocatable :: work(:)
    integer, allocatable :: iwork(:)
    n = size(a,2)
    lda = max(1,size(a,1))
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    allocation_status = 0
    if (size(a,1) < n) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,3*n)), stat=allocation_status)
    if (allocation_status == 0) &
        allocate(iwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_trcon(local_norm, local_uplo, local_diag, n, a, lda, rcond, work, iwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (allocated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trcon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trcon:f77_trcon]].
!> See also: [[mfi_trcon]], [[f77_trcon]].
!> Estimates the reciprocal of the condition number of a triangular
!> matrix in the 1-norm (`norm='1'`, the default, or `'O'`) or the
!> infinity-norm (`norm='I'`). `uplo` selects the stored triangle
!> (default `'U'`) and `diag` whether the diagonal is unit (default `'N'`).
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (`a` has fewer than `n` rows).
pure subroutine mfi_dtrcon(a, rcond, norm, uplo, diag, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: a(:,:)
    real(REAL64), intent(out) :: rcond
    character, intent(in), optional :: norm
    character :: local_norm
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, allocation_status, deallocation_status
    real(REAL64), allocatable :: work(:)
    integer, allocatable :: iwork(:)
    n = size(a,2)
    lda = max(1,size(a,1))
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    allocation_status = 0
    if (size(a,1) < n) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,3*n)), stat=allocation_status)
    if (allocation_status == 0) &
        allocate(iwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_trcon(local_norm, local_uplo, local_diag, n, a, lda, rcond, work, iwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (allocated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trcon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trcon:f77_trcon]].
!> See also: [[mfi_trcon]], [[f77_trcon]].
!> Estimates the reciprocal of the condition number of a triangular
!> matrix in the 1-norm (`norm='1'`, the default, or `'O'`) or the
!> infinity-norm (`norm='I'`). `uplo` selects the stored triangle
!> (default `'U'`) and `diag` whether the diagonal is unit (default `'N'`).
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (`a` has fewer than `n` rows).
pure subroutine mfi_ctrcon(a, rcond, norm, uplo, diag, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: a(:,:)
    real(REAL32), intent(out) :: rcond
    character, intent(in), optional :: norm
    character :: local_norm
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, allocation_status, deallocation_status
    complex(REAL32), allocatable :: work(:)
    real(REAL32), allocatable :: rwork(:)
    n = size(a,2)
    lda = max(1,size(a,1))
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    allocation_status = 0
    if (size(a,1) < n) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) &
        allocate(rwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_trcon(local_norm, local_uplo, local_diag, n, a, lda, rcond, work, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (allocated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trcon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trcon:f77_trcon]].
!> See also: [[mfi_trcon]], [[f77_trcon]].
!> Estimates the reciprocal of the condition number of a triangular
!> matrix in the 1-norm (`norm='1'`, the default, or `'O'`) or the
!> infinity-norm (`norm='I'`). `uplo` selects the stored triangle
!> (default `'U'`) and `diag` whether the diagonal is unit (default `'N'`).
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (`a` has fewer than `n` rows).
pure subroutine mfi_ztrcon(a, rcond, norm, uplo, diag, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: a(:,:)
    real(REAL64), intent(out) :: rcond
    character, intent(in), optional :: norm
    character :: local_norm
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, allocation_status, deallocation_status
    complex(REAL64), allocatable :: work(:)
    real(REAL64), allocatable :: rwork(:)
    n = size(a,2)
    lda = max(1,size(a,1))
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    allocation_status = 0
    if (size(a,1) < n) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) &
        allocate(rwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_trcon(local_norm, local_uplo, local_diag, n, a, lda, rcond, work, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (allocated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trcon', local_info)
    end if
end subroutine
end module

