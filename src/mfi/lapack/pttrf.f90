module mfi_lapack_pttrf
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for PTTRF.
!> Supports s, d, c, z.
!> See also:
!> [[f77_pttrf:spttrf]], [[f77_pttrf:dpttrf]], [[f77_pttrf:cpttrf]], [[f77_pttrf:zpttrf]].
interface mfi_pttrf
    module procedure :: mfi_spttrf
    module procedure :: mfi_dpttrf
    module procedure :: mfi_cpttrf
    module procedure :: mfi_zpttrf
end interface

contains

!> Modern interface for [[f77_pttrf:f77_pttrf]].
!> See also: [[mfi_pttrf]], [[f77_pttrf]].
!> Computes the Cholesky factorization \( A = L D L^T \) ( \( L D L^H \) for
!> complex types) of a positive
!> definite tridiagonal matrix: `d` holds the diagonal, `e` the
!> subdiagonal (real for real types, complex for complex ones).
!>
!> `info` follows the LAPACK convention (`> 0`: the leading minor of that
!> order is not positive definite); MFI's own error is `-1001` when `e` has
!> fewer than `max(0, n-1)` elements.
pure subroutine mfi_spttrf(d, e, info)
    real(REAL32), intent(inout) :: d(:)
    real(REAL32), intent(inout) :: e(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n
    n = size(d)
    if (size(e) < max(0,n-1)) then
        local_info = -1001
    else
        call f77_pttrf(n, d, e, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pttrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pttrf:f77_pttrf]].
!> See also: [[mfi_pttrf]], [[f77_pttrf]].
!> Computes the Cholesky factorization \( A = L D L^T \) ( \( L D L^H \) for
!> complex types) of a positive
!> definite tridiagonal matrix: `d` holds the diagonal, `e` the
!> subdiagonal (real for real types, complex for complex ones).
!>
!> `info` follows the LAPACK convention (`> 0`: the leading minor of that
!> order is not positive definite); MFI's own error is `-1001` when `e` has
!> fewer than `max(0, n-1)` elements.
pure subroutine mfi_dpttrf(d, e, info)
    real(REAL64), intent(inout) :: d(:)
    real(REAL64), intent(inout) :: e(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n
    n = size(d)
    if (size(e) < max(0,n-1)) then
        local_info = -1001
    else
        call f77_pttrf(n, d, e, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pttrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pttrf:f77_pttrf]].
!> See also: [[mfi_pttrf]], [[f77_pttrf]].
!> Computes the Cholesky factorization \( A = L D L^T \) ( \( L D L^H \) for
!> complex types) of a positive
!> definite tridiagonal matrix: `d` holds the diagonal, `e` the
!> subdiagonal (real for real types, complex for complex ones).
!>
!> `info` follows the LAPACK convention (`> 0`: the leading minor of that
!> order is not positive definite); MFI's own error is `-1001` when `e` has
!> fewer than `max(0, n-1)` elements.
pure subroutine mfi_cpttrf(d, e, info)
    real(REAL32), intent(inout) :: d(:)
    complex(REAL32), intent(inout) :: e(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n
    n = size(d)
    if (size(e) < max(0,n-1)) then
        local_info = -1001
    else
        call f77_pttrf(n, d, e, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pttrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pttrf:f77_pttrf]].
!> See also: [[mfi_pttrf]], [[f77_pttrf]].
!> Computes the Cholesky factorization \( A = L D L^T \) ( \( L D L^H \) for
!> complex types) of a positive
!> definite tridiagonal matrix: `d` holds the diagonal, `e` the
!> subdiagonal (real for real types, complex for complex ones).
!>
!> `info` follows the LAPACK convention (`> 0`: the leading minor of that
!> order is not positive definite); MFI's own error is `-1001` when `e` has
!> fewer than `max(0, n-1)` elements.
pure subroutine mfi_zpttrf(d, e, info)
    real(REAL64), intent(inout) :: d(:)
    complex(REAL64), intent(inout) :: e(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n
    n = size(d)
    if (size(e) < max(0,n-1)) then
        local_info = -1001
    else
        call f77_pttrf(n, d, e, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pttrf', local_info)
    end if
end subroutine
end module

