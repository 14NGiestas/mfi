module mfi_lapack_tpcon
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for TPCON.
!> Supports s, d, c, z.
!> See also:
!> [[f77_tpcon:stpcon]], [[f77_tpcon:dtpcon]], [[f77_tpcon:ctpcon]], [[f77_tpcon:ztpcon]].
interface mfi_tpcon
    module procedure :: mfi_stpcon
    module procedure :: mfi_dtpcon
    module procedure :: mfi_ctpcon
    module procedure :: mfi_ztpcon
end interface

contains

!> Modern interface for [[f77_tpcon:f77_tpcon]].
!> See also: [[mfi_tpcon]], [[f77_tpcon]].
!> Estimates the reciprocal of the condition number of a packed
!> triangular matrix in the 1-norm (`norm='1'`, the default, or `'O'`) or the
!> infinity-norm (`norm='I'`). `ap` is the packed triangular matrix (length
!> >= `n*(n+1)/2`); `n` is inferred from `size(ap)`. `uplo` (default `'U'`)
!> selects the stored triangle and `diag` (default `'N'`) whether the diagonal
!> is unit.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1000`
!> (allocation failure).
pure subroutine mfi_stpcon(ap, rcond, norm, uplo, diag, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: ap(:)
    real(REAL32), intent(out) :: rcond
    character, intent(in), optional :: norm
    character :: local_norm
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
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
    if (n == 0) then
        rcond = 1.0_wp
        local_info = 0
    else
        allocation_status = 0
        allocate(work(max(1,3*n)), stat=allocation_status)
        if (allocation_status == 0) &
            allocate(iwork(max(1,n)), stat=allocation_status)
        if (allocation_status == 0) then
            call f77_tpcon(local_norm, local_uplo, local_diag, n, ap, rcond, work, iwork, local_info)
        else
            local_info = -1000
        end if
    end if

    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (allocated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tpcon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_tpcon:f77_tpcon]].
!> See also: [[mfi_tpcon]], [[f77_tpcon]].
!> Estimates the reciprocal of the condition number of a packed
!> triangular matrix in the 1-norm (`norm='1'`, the default, or `'O'`) or the
!> infinity-norm (`norm='I'`). `ap` is the packed triangular matrix (length
!> >= `n*(n+1)/2`); `n` is inferred from `size(ap)`. `uplo` (default `'U'`)
!> selects the stored triangle and `diag` (default `'N'`) whether the diagonal
!> is unit.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1000`
!> (allocation failure).
pure subroutine mfi_dtpcon(ap, rcond, norm, uplo, diag, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: ap(:)
    real(REAL64), intent(out) :: rcond
    character, intent(in), optional :: norm
    character :: local_norm
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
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
    if (n == 0) then
        rcond = 1.0_wp
        local_info = 0
    else
        allocation_status = 0
        allocate(work(max(1,3*n)), stat=allocation_status)
        if (allocation_status == 0) &
            allocate(iwork(max(1,n)), stat=allocation_status)
        if (allocation_status == 0) then
            call f77_tpcon(local_norm, local_uplo, local_diag, n, ap, rcond, work, iwork, local_info)
        else
            local_info = -1000
        end if
    end if

    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (allocated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tpcon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_tpcon:f77_tpcon]].
!> See also: [[mfi_tpcon]], [[f77_tpcon]].
!> Estimates the reciprocal of the condition number of a packed
!> triangular matrix in the 1-norm (`norm='1'`, the default, or `'O'`) or the
!> infinity-norm (`norm='I'`). `ap` is the packed triangular matrix (length
!> >= `n*(n+1)/2`); `n` is inferred from `size(ap)`. `uplo` (default `'U'`)
!> selects the stored triangle and `diag` (default `'N'`) whether the diagonal
!> is unit.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1000`
!> (allocation failure).
pure subroutine mfi_ctpcon(ap, rcond, norm, uplo, diag, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: ap(:)
    real(REAL32), intent(out) :: rcond
    character, intent(in), optional :: norm
    character :: local_norm
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, apn, allocation_status, deallocation_status
    complex(REAL32), allocatable :: work(:)
    real(REAL32), allocatable :: rwork(:)
    apn = size(ap)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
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
    if (n == 0) then
        rcond = 1.0_wp
        local_info = 0
    else
        allocation_status = 0
        allocate(work(max(1,2*n)), stat=allocation_status)
        if (allocation_status == 0) &
            allocate(rwork(max(1,n)), stat=allocation_status)
        if (allocation_status == 0) then
            call f77_tpcon(local_norm, local_uplo, local_diag, n, ap, rcond, work, rwork, local_info)
        else
            local_info = -1000
        end if
    end if

    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (allocated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tpcon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_tpcon:f77_tpcon]].
!> See also: [[mfi_tpcon]], [[f77_tpcon]].
!> Estimates the reciprocal of the condition number of a packed
!> triangular matrix in the 1-norm (`norm='1'`, the default, or `'O'`) or the
!> infinity-norm (`norm='I'`). `ap` is the packed triangular matrix (length
!> >= `n*(n+1)/2`); `n` is inferred from `size(ap)`. `uplo` (default `'U'`)
!> selects the stored triangle and `diag` (default `'N'`) whether the diagonal
!> is unit.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1000`
!> (allocation failure).
pure subroutine mfi_ztpcon(ap, rcond, norm, uplo, diag, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: ap(:)
    real(REAL64), intent(out) :: rcond
    character, intent(in), optional :: norm
    character :: local_norm
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, apn, allocation_status, deallocation_status
    complex(REAL64), allocatable :: work(:)
    real(REAL64), allocatable :: rwork(:)
    apn = size(ap)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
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
    if (n == 0) then
        rcond = 1.0_wp
        local_info = 0
    else
        allocation_status = 0
        allocate(work(max(1,2*n)), stat=allocation_status)
        if (allocation_status == 0) &
            allocate(rwork(max(1,n)), stat=allocation_status)
        if (allocation_status == 0) then
            call f77_tpcon(local_norm, local_uplo, local_diag, n, ap, rcond, work, rwork, local_info)
        else
            local_info = -1000
        end if
    end if

    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (allocated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tpcon', local_info)
    end if
end subroutine
end module

