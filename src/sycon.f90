module mfi_lapack_sycon
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for SYCON.
!> Supports s, d.
!> See also:
!> [[f77_sycon:ssycon]], [[f77_sycon:dsycon]].
interface mfi_sycon
    module procedure :: mfi_ssycon
    module procedure :: mfi_dsycon
end interface

contains

!> Modern interface for [[f77_sycon:f77_sycon]].
!> See also: [[mfi_sycon]], [[f77_sycon]].
!> Estimates the reciprocal condition number of a symmetric/Hermitian
!> matrix using the factorization from `?sytrf`/`?hetrf` (`a` and `ipiv`
!> are its outputs). `anorm` is the 1-norm (or infinity-norm) of the
!> original matrix before factorization; `?sycon`/`?hecon` have no norm
!> argument of their own.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1000`
!> (allocation failure).
pure subroutine mfi_ssycon(a, ipiv, anorm, rcond, uplo, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: a(:,:)
    integer, intent(in) :: ipiv(:)
    real(REAL32), intent(in) :: anorm
    real(REAL32), intent(out) :: rcond
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, allocation_status, deallocation_status
    real(REAL32), allocatable :: work(:)
    integer, allocatable :: iwork(:)
    n = size(a,2)
    lda = max(1,size(a,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) allocate(iwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_sycon(local_uplo, n, a, lda, ipiv, anorm, rcond, work, iwork, local_info)
    else
        local_info = -1000
    end if
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (allocated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_sycon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_sycon:f77_sycon]].
!> See also: [[mfi_sycon]], [[f77_sycon]].
!> Estimates the reciprocal condition number of a symmetric/Hermitian
!> matrix using the factorization from `?sytrf`/`?hetrf` (`a` and `ipiv`
!> are its outputs). `anorm` is the 1-norm (or infinity-norm) of the
!> original matrix before factorization; `?sycon`/`?hecon` have no norm
!> argument of their own.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1000`
!> (allocation failure).
pure subroutine mfi_dsycon(a, ipiv, anorm, rcond, uplo, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: a(:,:)
    integer, intent(in) :: ipiv(:)
    real(REAL64), intent(in) :: anorm
    real(REAL64), intent(out) :: rcond
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, allocation_status, deallocation_status
    real(REAL64), allocatable :: work(:)
    integer, allocatable :: iwork(:)
    n = size(a,2)
    lda = max(1,size(a,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) allocate(iwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_sycon(local_uplo, n, a, lda, ipiv, anorm, rcond, work, iwork, local_info)
    else
        local_info = -1000
    end if
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (allocated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_sycon', local_info)
    end if
end subroutine
end module

