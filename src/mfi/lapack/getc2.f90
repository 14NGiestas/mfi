module mfi_lapack_getc2
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GETC2.
!> Supports s, d, c, z.
!> See also:
!> [[f77_getc2:sgetc2]], [[f77_getc2:dgetc2]], [[f77_getc2:cgetc2]], [[f77_getc2:zgetc2]].
interface mfi_getc2
    module procedure :: mfi_sgetc2
    module procedure :: mfi_dgetc2
    module procedure :: mfi_cgetc2
    module procedure :: mfi_zgetc2
end interface

contains

!> Modern interface for [[f77_getc2:f77_getc2]].
!> See also: [[mfi_getc2]], [[f77_getc2]].
!> Computes the LU factorization with complete pivoting of a square matrix,
!> \( P A Q = L U \), storing the factors in `a` and the row/column
!> permutations in `ipiv`/`jpiv` (at least `n` each).
!>
!> `info` follows the LAPACK convention (`> 0`: `U(info,info)` was
!> perturbed to `smin` because it would overflow in a solve, so the matrix
!> is nearly singular); MFI's own error is `-1001` (invalid wrapper
!> argument).
pure subroutine mfi_sgetc2(a, ipiv, jpiv, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    integer, intent(out) :: ipiv(:)
    integer, intent(out) :: jpiv(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    n = size(a,2)
    lda = max(1,size(a,1))
    if (size(a,1) < n .or. size(ipiv) < n .or. size(jpiv) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_getc2(n, a, lda, ipiv, jpiv, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_getc2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_getc2:f77_getc2]].
!> See also: [[mfi_getc2]], [[f77_getc2]].
!> Computes the LU factorization with complete pivoting of a square matrix,
!> \( P A Q = L U \), storing the factors in `a` and the row/column
!> permutations in `ipiv`/`jpiv` (at least `n` each).
!>
!> `info` follows the LAPACK convention (`> 0`: `U(info,info)` was
!> perturbed to `smin` because it would overflow in a solve, so the matrix
!> is nearly singular); MFI's own error is `-1001` (invalid wrapper
!> argument).
pure subroutine mfi_dgetc2(a, ipiv, jpiv, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    integer, intent(out) :: ipiv(:)
    integer, intent(out) :: jpiv(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    n = size(a,2)
    lda = max(1,size(a,1))
    if (size(a,1) < n .or. size(ipiv) < n .or. size(jpiv) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_getc2(n, a, lda, ipiv, jpiv, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_getc2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_getc2:f77_getc2]].
!> See also: [[mfi_getc2]], [[f77_getc2]].
!> Computes the LU factorization with complete pivoting of a square matrix,
!> \( P A Q = L U \), storing the factors in `a` and the row/column
!> permutations in `ipiv`/`jpiv` (at least `n` each).
!>
!> `info` follows the LAPACK convention (`> 0`: `U(info,info)` was
!> perturbed to `smin` because it would overflow in a solve, so the matrix
!> is nearly singular); MFI's own error is `-1001` (invalid wrapper
!> argument).
pure subroutine mfi_cgetc2(a, ipiv, jpiv, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    integer, intent(out) :: ipiv(:)
    integer, intent(out) :: jpiv(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    n = size(a,2)
    lda = max(1,size(a,1))
    if (size(a,1) < n .or. size(ipiv) < n .or. size(jpiv) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_getc2(n, a, lda, ipiv, jpiv, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_getc2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_getc2:f77_getc2]].
!> See also: [[mfi_getc2]], [[f77_getc2]].
!> Computes the LU factorization with complete pivoting of a square matrix,
!> \( P A Q = L U \), storing the factors in `a` and the row/column
!> permutations in `ipiv`/`jpiv` (at least `n` each).
!>
!> `info` follows the LAPACK convention (`> 0`: `U(info,info)` was
!> perturbed to `smin` because it would overflow in a solve, so the matrix
!> is nearly singular); MFI's own error is `-1001` (invalid wrapper
!> argument).
pure subroutine mfi_zgetc2(a, ipiv, jpiv, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    integer, intent(out) :: ipiv(:)
    integer, intent(out) :: jpiv(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    n = size(a,2)
    lda = max(1,size(a,1))
    if (size(a,1) < n .or. size(ipiv) < n .or. size(jpiv) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_getc2(n, a, lda, ipiv, jpiv, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_getc2', local_info)
    end if
end subroutine
end module

