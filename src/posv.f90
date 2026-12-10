module mfi_lapack_posv
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for POSV.
!> Supports s, d, c, z.
!> See also:
!> [[f77_posv:sposv]], [[f77_posv:dposv]], [[f77_posv:cposv]], [[f77_posv:zposv]].
interface mfi_posv
    module procedure :: mfi_sposv
    module procedure :: mfi_dposv
    module procedure :: mfi_cposv
    module procedure :: mfi_zposv
end interface

contains

!> Modern interface for [[f77_posv:f77_posv]].
!> See also: [[mfi_posv]], [[f77_posv]].
!> Solves the linear system \( A X = B \) for a symmetric/Hermitian
!> positive definite matrix A.
pure subroutine mfi_sposv(a, b, uplo, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldb
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    n = size(a,2)
    nrhs = size(b,2)
    if (size(b,1) < max(1,n)) then
        local_info = -1001
    else
        call f77_posv(local_uplo,n,nrhs,a,lda,b,ldb,local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_posv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_posv:f77_posv]].
!> See also: [[mfi_posv]], [[f77_posv]].
!> Solves the linear system \( A X = B \) for a symmetric/Hermitian
!> positive definite matrix A.
pure subroutine mfi_dposv(a, b, uplo, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldb
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    n = size(a,2)
    nrhs = size(b,2)
    if (size(b,1) < max(1,n)) then
        local_info = -1001
    else
        call f77_posv(local_uplo,n,nrhs,a,lda,b,ldb,local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_posv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_posv:f77_posv]].
!> See also: [[mfi_posv]], [[f77_posv]].
!> Solves the linear system \( A X = B \) for a symmetric/Hermitian
!> positive definite matrix A.
pure subroutine mfi_cposv(a, b, uplo, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldb
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    n = size(a,2)
    nrhs = size(b,2)
    if (size(b,1) < max(1,n)) then
        local_info = -1001
    else
        call f77_posv(local_uplo,n,nrhs,a,lda,b,ldb,local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_posv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_posv:f77_posv]].
!> See also: [[mfi_posv]], [[f77_posv]].
!> Solves the linear system \( A X = B \) for a symmetric/Hermitian
!> positive definite matrix A.
pure subroutine mfi_zposv(a, b, uplo, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldb
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    n = size(a,2)
    nrhs = size(b,2)
    if (size(b,1) < max(1,n)) then
        local_info = -1001
    else
        call f77_posv(local_uplo,n,nrhs,a,lda,b,ldb,local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_posv', local_info)
    end if
end subroutine
end module

