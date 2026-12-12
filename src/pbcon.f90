module mfi_lapack_pbcon
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for PBCON.
!> Supports s, d, c, z.
!> See also:
!> [[f77_pbcon:spbcon]], [[f77_pbcon:dpbcon]], [[f77_pbcon:cpbcon]], [[f77_pbcon:zpbcon]].
interface mfi_pbcon
    module procedure :: mfi_spbcon
    module procedure :: mfi_dpbcon
    module procedure :: mfi_cpbcon
    module procedure :: mfi_zpbcon
end interface

contains

!> Modern interface for [[f77_pbcon:f77_pbcon]].
!> See also: [[mfi_pbcon]], [[f77_pbcon]].
!> Estimates the reciprocal condition number of a positive definite band
!> matrix (in the 1-norm) from its Cholesky factors (`ab`, band storage
!> `(kd+1, n)` with `kd = size(ab,1)-1`, as produced by [[mfi_pbtrf]]).
!> `anorm` is the 1-norm of the original matrix.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1000`
!> (allocation failure).
pure subroutine mfi_spbcon(ab, anorm, rcond, uplo, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: ab(:,:)
    real(REAL32), intent(in) :: anorm
    real(REAL32), intent(out) :: rcond
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, ldab, allocation_status, deallocation_status
    real(REAL32), allocatable :: work(:)
    integer, allocatable :: iwork(:)
    n = size(ab,2)
    kd = size(ab,1) - 1
    ldab = max(1,size(ab,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    allocation_status = 0
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        rcond = 1.0_wp
        local_info = 0
        goto 404
    end if
    allocate(work(max(1,3*n)), stat=allocation_status)
    if (allocation_status == 0) &
        allocate(iwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_pbcon(local_uplo, n, kd, ab, ldab, anorm, rcond, work, iwork, local_info)
    else
        local_info = -1000
    end if
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (allocated(iwork)) deallocate(iwork, stat=deallocation_status)
 404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbcon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pbcon:f77_pbcon]].
!> See also: [[mfi_pbcon]], [[f77_pbcon]].
!> Estimates the reciprocal condition number of a positive definite band
!> matrix (in the 1-norm) from its Cholesky factors (`ab`, band storage
!> `(kd+1, n)` with `kd = size(ab,1)-1`, as produced by [[mfi_pbtrf]]).
!> `anorm` is the 1-norm of the original matrix.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1000`
!> (allocation failure).
pure subroutine mfi_dpbcon(ab, anorm, rcond, uplo, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: ab(:,:)
    real(REAL64), intent(in) :: anorm
    real(REAL64), intent(out) :: rcond
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, ldab, allocation_status, deallocation_status
    real(REAL64), allocatable :: work(:)
    integer, allocatable :: iwork(:)
    n = size(ab,2)
    kd = size(ab,1) - 1
    ldab = max(1,size(ab,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    allocation_status = 0
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        rcond = 1.0_wp
        local_info = 0
        goto 404
    end if
    allocate(work(max(1,3*n)), stat=allocation_status)
    if (allocation_status == 0) &
        allocate(iwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_pbcon(local_uplo, n, kd, ab, ldab, anorm, rcond, work, iwork, local_info)
    else
        local_info = -1000
    end if
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (allocated(iwork)) deallocate(iwork, stat=deallocation_status)
 404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbcon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pbcon:f77_pbcon]].
!> See also: [[mfi_pbcon]], [[f77_pbcon]].
!> Estimates the reciprocal condition number of a positive definite band
!> matrix (in the 1-norm) from its Cholesky factors (`ab`, band storage
!> `(kd+1, n)` with `kd = size(ab,1)-1`, as produced by [[mfi_pbtrf]]).
!> `anorm` is the 1-norm of the original matrix.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1000`
!> (allocation failure).
pure subroutine mfi_cpbcon(ab, anorm, rcond, uplo, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: ab(:,:)
    real(REAL32), intent(in) :: anorm
    real(REAL32), intent(out) :: rcond
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, ldab, allocation_status, deallocation_status
    complex(REAL32), allocatable :: work(:)
    real(REAL32), allocatable :: rwork(:)
    n = size(ab,2)
    kd = size(ab,1) - 1
    ldab = max(1,size(ab,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    allocation_status = 0
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        rcond = 1.0_wp
        local_info = 0
        goto 404
    end if
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) &
        allocate(rwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_pbcon(local_uplo, n, kd, ab, ldab, anorm, rcond, work, rwork, local_info)
    else
        local_info = -1000
    end if
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (allocated(rwork)) deallocate(rwork, stat=deallocation_status)
 404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbcon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pbcon:f77_pbcon]].
!> See also: [[mfi_pbcon]], [[f77_pbcon]].
!> Estimates the reciprocal condition number of a positive definite band
!> matrix (in the 1-norm) from its Cholesky factors (`ab`, band storage
!> `(kd+1, n)` with `kd = size(ab,1)-1`, as produced by [[mfi_pbtrf]]).
!> `anorm` is the 1-norm of the original matrix.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1000`
!> (allocation failure).
pure subroutine mfi_zpbcon(ab, anorm, rcond, uplo, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: ab(:,:)
    real(REAL64), intent(in) :: anorm
    real(REAL64), intent(out) :: rcond
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, ldab, allocation_status, deallocation_status
    complex(REAL64), allocatable :: work(:)
    real(REAL64), allocatable :: rwork(:)
    n = size(ab,2)
    kd = size(ab,1) - 1
    ldab = max(1,size(ab,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    allocation_status = 0
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        rcond = 1.0_wp
        local_info = 0
        goto 404
    end if
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) &
        allocate(rwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_pbcon(local_uplo, n, kd, ab, ldab, anorm, rcond, work, rwork, local_info)
    else
        local_info = -1000
    end if
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (allocated(rwork)) deallocate(rwork, stat=deallocation_status)
 404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbcon', local_info)
    end if
end subroutine
end module

