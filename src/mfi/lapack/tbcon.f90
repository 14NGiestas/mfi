module mfi_lapack_tbcon
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for TBCON.
!> Supports s, d, c, z.
!> See also:
!> [[f77_tbcon:stbcon]], [[f77_tbcon:dtbcon]], [[f77_tbcon:ctbcon]], [[f77_tbcon:ztbcon]].
interface mfi_tbcon
    module procedure :: mfi_stbcon
    module procedure :: mfi_dtbcon
    module procedure :: mfi_ctbcon
    module procedure :: mfi_ztbcon
end interface

contains

!> Modern interface for [[f77_tbcon:f77_tbcon]].
!> See also: [[mfi_tbcon]], [[f77_tbcon]].
!> Estimates the reciprocal of the condition number of a triangular
!> band matrix in the 1-norm (`norm='1'`, the default, or `'O'`) or the
!> infinity-norm (`norm='I'`). `ab` is the triangular band matrix in
!> band storage (`kd+1` rows by `n` columns), with `kd = size(ab,1)-1`
!> and `n = size(ab,2)`. `uplo` (default `'U'`) selects the stored
!> triangle and `diag` (default `'N'`) whether the diagonal is unit.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (an empty band with `n > 0`).
pure subroutine mfi_stbcon(ab, rcond, norm, uplo, diag, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: ab(:,:)
    real(REAL32), intent(out) :: rcond
    character, intent(in), optional :: norm
    character :: local_norm
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, ldab, allocation_status, deallocation_status
    real(REAL32), allocatable :: work(:)
    integer, allocatable :: iwork(:)
    n = size(ab,2)
    kd = size(ab,1)-1
    ldab = max(1,size(ab,1))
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
    else if (kd < 0) then
        local_info = -1001
    else
        allocation_status = 0
        allocate(work(max(1,3*n)), stat=allocation_status)
        if (allocation_status == 0) &
            allocate(iwork(max(1,n)), stat=allocation_status)
        if (allocation_status == 0) then
            call f77_tbcon(local_norm, local_uplo, local_diag, n, kd, ab, ldab, rcond, work, iwork, local_info)
        else
            local_info = -1000
        end if
        if (allocated(work)) deallocate(work, stat=deallocation_status)
        if (allocated(iwork)) deallocate(iwork, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tbcon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_tbcon:f77_tbcon]].
!> See also: [[mfi_tbcon]], [[f77_tbcon]].
!> Estimates the reciprocal of the condition number of a triangular
!> band matrix in the 1-norm (`norm='1'`, the default, or `'O'`) or the
!> infinity-norm (`norm='I'`). `ab` is the triangular band matrix in
!> band storage (`kd+1` rows by `n` columns), with `kd = size(ab,1)-1`
!> and `n = size(ab,2)`. `uplo` (default `'U'`) selects the stored
!> triangle and `diag` (default `'N'`) whether the diagonal is unit.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (an empty band with `n > 0`).
pure subroutine mfi_dtbcon(ab, rcond, norm, uplo, diag, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: ab(:,:)
    real(REAL64), intent(out) :: rcond
    character, intent(in), optional :: norm
    character :: local_norm
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, ldab, allocation_status, deallocation_status
    real(REAL64), allocatable :: work(:)
    integer, allocatable :: iwork(:)
    n = size(ab,2)
    kd = size(ab,1)-1
    ldab = max(1,size(ab,1))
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
    else if (kd < 0) then
        local_info = -1001
    else
        allocation_status = 0
        allocate(work(max(1,3*n)), stat=allocation_status)
        if (allocation_status == 0) &
            allocate(iwork(max(1,n)), stat=allocation_status)
        if (allocation_status == 0) then
            call f77_tbcon(local_norm, local_uplo, local_diag, n, kd, ab, ldab, rcond, work, iwork, local_info)
        else
            local_info = -1000
        end if
        if (allocated(work)) deallocate(work, stat=deallocation_status)
        if (allocated(iwork)) deallocate(iwork, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tbcon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_tbcon:f77_tbcon]].
!> See also: [[mfi_tbcon]], [[f77_tbcon]].
!> Estimates the reciprocal of the condition number of a triangular
!> band matrix in the 1-norm (`norm='1'`, the default, or `'O'`) or the
!> infinity-norm (`norm='I'`). `ab` is the triangular band matrix in
!> band storage (`kd+1` rows by `n` columns), with `kd = size(ab,1)-1`
!> and `n = size(ab,2)`. `uplo` (default `'U'`) selects the stored
!> triangle and `diag` (default `'N'`) whether the diagonal is unit.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (an empty band with `n > 0`).
pure subroutine mfi_ctbcon(ab, rcond, norm, uplo, diag, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: ab(:,:)
    real(REAL32), intent(out) :: rcond
    character, intent(in), optional :: norm
    character :: local_norm
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, ldab, allocation_status, deallocation_status
    complex(REAL32), allocatable :: work(:)
    real(REAL32), allocatable :: rwork(:)
    n = size(ab,2)
    kd = size(ab,1)-1
    ldab = max(1,size(ab,1))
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
    else if (kd < 0) then
        local_info = -1001
    else
        allocation_status = 0
        allocate(work(max(1,2*n)), stat=allocation_status)
        if (allocation_status == 0) &
            allocate(rwork(max(1,n)), stat=allocation_status)
        if (allocation_status == 0) then
            call f77_tbcon(local_norm, local_uplo, local_diag, n, kd, ab, ldab, rcond, work, rwork, local_info)
        else
            local_info = -1000
        end if
        if (allocated(work)) deallocate(work, stat=deallocation_status)
        if (allocated(rwork)) deallocate(rwork, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tbcon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_tbcon:f77_tbcon]].
!> See also: [[mfi_tbcon]], [[f77_tbcon]].
!> Estimates the reciprocal of the condition number of a triangular
!> band matrix in the 1-norm (`norm='1'`, the default, or `'O'`) or the
!> infinity-norm (`norm='I'`). `ab` is the triangular band matrix in
!> band storage (`kd+1` rows by `n` columns), with `kd = size(ab,1)-1`
!> and `n = size(ab,2)`. `uplo` (default `'U'`) selects the stored
!> triangle and `diag` (default `'N'`) whether the diagonal is unit.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (an empty band with `n > 0`).
pure subroutine mfi_ztbcon(ab, rcond, norm, uplo, diag, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: ab(:,:)
    real(REAL64), intent(out) :: rcond
    character, intent(in), optional :: norm
    character :: local_norm
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, ldab, allocation_status, deallocation_status
    complex(REAL64), allocatable :: work(:)
    real(REAL64), allocatable :: rwork(:)
    n = size(ab,2)
    kd = size(ab,1)-1
    ldab = max(1,size(ab,1))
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
    else if (kd < 0) then
        local_info = -1001
    else
        allocation_status = 0
        allocate(work(max(1,2*n)), stat=allocation_status)
        if (allocation_status == 0) &
            allocate(rwork(max(1,n)), stat=allocation_status)
        if (allocation_status == 0) then
            call f77_tbcon(local_norm, local_uplo, local_diag, n, kd, ab, ldab, rcond, work, rwork, local_info)
        else
            local_info = -1000
        end if
        if (allocated(work)) deallocate(work, stat=deallocation_status)
        if (allocated(rwork)) deallocate(rwork, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tbcon', local_info)
    end if
end subroutine
end module

