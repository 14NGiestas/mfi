module mfi_lapack_hetf2
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for HETF2.
!> Supports c, z.
!> See also:
!> [[f77_hetf2:chetf2]], [[f77_hetf2:zhetf2]].
interface mfi_hetf2
    module procedure :: mfi_chetf2
    module procedure :: mfi_zhetf2
end interface

contains

!> Modern interface for [[f77_hetf2:f77_hetf2]].
!> See also: [[mfi_hetf2]], [[f77_hetf2]].
!> Computes the Bunch-Kaufman factorization \( A = U D U^T \)
!> (\( U D U^H \) for complex types, or the \( L D L^T \)/\( L D L^H \)
!> form) of a symmetric/Hermitian indefinite matrix with
!> `?sytrf`-style interchanges, storing the factors in `a` and the
!> pivots in `ipiv` (at least `n`).
!>
!> `uplo` (default `'U'`) selects the stored triangle.
!>
!> `info` follows the LAPACK convention (`> 0`: `D(i,i)` is zero, so the
!> matrix is singular); MFI's own error is `-1001` (invalid wrapper
!> argument).
pure subroutine mfi_chetf2(a, ipiv, uplo, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    integer, intent(out) :: ipiv(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    n = size(a,2)
    lda = max(1,size(a,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (size(a,1) < n .or. size(ipiv) < n) then
        local_info = -1001
    else if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_hetf2(local_uplo, n, a, lda, ipiv, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_hetf2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_hetf2:f77_hetf2]].
!> See also: [[mfi_hetf2]], [[f77_hetf2]].
!> Computes the Bunch-Kaufman factorization \( A = U D U^T \)
!> (\( U D U^H \) for complex types, or the \( L D L^T \)/\( L D L^H \)
!> form) of a symmetric/Hermitian indefinite matrix with
!> `?sytrf`-style interchanges, storing the factors in `a` and the
!> pivots in `ipiv` (at least `n`).
!>
!> `uplo` (default `'U'`) selects the stored triangle.
!>
!> `info` follows the LAPACK convention (`> 0`: `D(i,i)` is zero, so the
!> matrix is singular); MFI's own error is `-1001` (invalid wrapper
!> argument).
pure subroutine mfi_zhetf2(a, ipiv, uplo, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    integer, intent(out) :: ipiv(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    n = size(a,2)
    lda = max(1,size(a,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (size(a,1) < n .or. size(ipiv) < n) then
        local_info = -1001
    else if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_hetf2(local_uplo, n, a, lda, ipiv, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_hetf2', local_info)
    end if
end subroutine
end module

