module mfi_lapack_sytri
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for SYTRI.
!> Supports s, d.
!> See also:
!> [[f77_sytri:ssytri]], [[f77_sytri:dsytri]].
interface mfi_sytri
    module procedure :: mfi_ssytri
    module procedure :: mfi_dsytri
end interface

contains

!> Modern interface for [[f77_sytri:f77_sytri]].
!> See also: [[mfi_sytri]], [[f77_sytri]].
!> Computes the inverse of a symmetric/Hermitian indefinite matrix using
!> the factors from [[mfi_sytrf]]/[[mfi_hetrf]] (`a` and `ipiv` are their
!> outputs). Only the triangle selected by `uplo` (`'U'` default) is used
!> and updated.
!>
!> `info` follows the LAPACK convention (`> 0`: D(i,i) is exactly zero,
!> the matrix is singular); MFI's errors are `-1000` (allocation failure)
!> and `-1001` (invalid `uplo`, short `ipiv` or `a` with fewer than `n`
!> rows).
pure subroutine mfi_ssytri(a, ipiv, uplo, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    integer, intent(in) :: ipiv(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, allocation_status
    real(REAL32), allocatable :: work(:)
    n = size(a,2)
    lda = max(1,size(a,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. size(ipiv) < n .or. size(a,1) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        allocate(work(2*max(1,n)), stat=allocation_status)
        if (allocation_status == 0) then
            call f77_sytri(local_uplo, n, a, lda, ipiv, work, local_info)
            deallocate(work)
        else
            local_info = -1000
        end if
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_sytri', local_info)
    end if
end subroutine
!> Modern interface for [[f77_sytri:f77_sytri]].
!> See also: [[mfi_sytri]], [[f77_sytri]].
!> Computes the inverse of a symmetric/Hermitian indefinite matrix using
!> the factors from [[mfi_sytrf]]/[[mfi_hetrf]] (`a` and `ipiv` are their
!> outputs). Only the triangle selected by `uplo` (`'U'` default) is used
!> and updated.
!>
!> `info` follows the LAPACK convention (`> 0`: D(i,i) is exactly zero,
!> the matrix is singular); MFI's errors are `-1000` (allocation failure)
!> and `-1001` (invalid `uplo`, short `ipiv` or `a` with fewer than `n`
!> rows).
pure subroutine mfi_dsytri(a, ipiv, uplo, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    integer, intent(in) :: ipiv(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, allocation_status
    real(REAL64), allocatable :: work(:)
    n = size(a,2)
    lda = max(1,size(a,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. size(ipiv) < n .or. size(a,1) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        allocate(work(2*max(1,n)), stat=allocation_status)
        if (allocation_status == 0) then
            call f77_sytri(local_uplo, n, a, lda, ipiv, work, local_info)
            deallocate(work)
        else
            local_info = -1000
        end if
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_sytri', local_info)
    end if
end subroutine
end module

