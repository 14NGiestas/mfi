module mfi_lapack_gecon
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GECON.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gecon:sgecon]], [[f77_gecon:dgecon]], [[f77_gecon:cgecon]], [[f77_gecon:zgecon]].
interface mfi_gecon
    module procedure :: mfi_sgecon
    module procedure :: mfi_dgecon
    module procedure :: mfi_cgecon
    module procedure :: mfi_zgecon
end interface

contains

!> Modern interface for [[f77_gecon:f77_gecon]].
!> See also: [[mfi_gecon]], [[f77_gecon]].
!> Estimates the reciprocal of the condition number of a general matrix
!> in the 1-norm (`norm='1'`, the default, or `'O'`) or the infinity-norm
!> (`norm='I'`), using the LU factorization computed by `?getrf` (A must
!> already be factored). `anorm` is the norm of the original matrix.
!
!> When `a` has more rows than columns, only its leading `n x n` block is
!> used (as in LAPACK95).
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1000`
!> (allocation failure).
pure subroutine mfi_sgecon(a, anorm, rcond, norm, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: a(:,:)
    real(REAL32), intent(in) :: anorm
    real(REAL32), intent(out) :: rcond
    character, intent(in), optional :: norm
    character :: local_norm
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
    allocation_status = 0
    allocate(work(max(1,4*n)), stat=allocation_status)
    if (allocation_status == 0) &
        allocate(iwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gecon(local_norm, n, a, lda, anorm, rcond, work, iwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (allocated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gecon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gecon:f77_gecon]].
!> See also: [[mfi_gecon]], [[f77_gecon]].
!> Estimates the reciprocal of the condition number of a general matrix
!> in the 1-norm (`norm='1'`, the default, or `'O'`) or the infinity-norm
!> (`norm='I'`), using the LU factorization computed by `?getrf` (A must
!> already be factored). `anorm` is the norm of the original matrix.
!
!> When `a` has more rows than columns, only its leading `n x n` block is
!> used (as in LAPACK95).
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1000`
!> (allocation failure).
pure subroutine mfi_dgecon(a, anorm, rcond, norm, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: a(:,:)
    real(REAL64), intent(in) :: anorm
    real(REAL64), intent(out) :: rcond
    character, intent(in), optional :: norm
    character :: local_norm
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
    allocation_status = 0
    allocate(work(max(1,4*n)), stat=allocation_status)
    if (allocation_status == 0) &
        allocate(iwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gecon(local_norm, n, a, lda, anorm, rcond, work, iwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (allocated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gecon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gecon:f77_gecon]].
!> See also: [[mfi_gecon]], [[f77_gecon]].
!> Estimates the reciprocal of the condition number of a general matrix
!> in the 1-norm (`norm='1'`, the default, or `'O'`) or the infinity-norm
!> (`norm='I'`), using the LU factorization computed by `?getrf` (A must
!> already be factored). `anorm` is the norm of the original matrix.
!
!> When `a` has more rows than columns, only its leading `n x n` block is
!> used (as in LAPACK95).
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1000`
!> (allocation failure).
pure subroutine mfi_cgecon(a, anorm, rcond, norm, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: a(:,:)
    real(REAL32), intent(in) :: anorm
    real(REAL32), intent(out) :: rcond
    character, intent(in), optional :: norm
    character :: local_norm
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
    allocation_status = 0
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) &
        allocate(rwork(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gecon(local_norm, n, a, lda, anorm, rcond, work, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (allocated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gecon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gecon:f77_gecon]].
!> See also: [[mfi_gecon]], [[f77_gecon]].
!> Estimates the reciprocal of the condition number of a general matrix
!> in the 1-norm (`norm='1'`, the default, or `'O'`) or the infinity-norm
!> (`norm='I'`), using the LU factorization computed by `?getrf` (A must
!> already be factored). `anorm` is the norm of the original matrix.
!
!> When `a` has more rows than columns, only its leading `n x n` block is
!> used (as in LAPACK95).
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1000`
!> (allocation failure).
pure subroutine mfi_zgecon(a, anorm, rcond, norm, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: a(:,:)
    real(REAL64), intent(in) :: anorm
    real(REAL64), intent(out) :: rcond
    character, intent(in), optional :: norm
    character :: local_norm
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
    allocation_status = 0
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) &
        allocate(rwork(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gecon(local_norm, n, a, lda, anorm, rcond, work, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (allocated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gecon', local_info)
    end if
end subroutine
end module

