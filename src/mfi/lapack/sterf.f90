module mfi_lapack_sterf
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for STERF.
!> Supports s, d.
!> See also:
!> [[f77_sterf:ssterf]], [[f77_sterf:dsterf]].
interface mfi_sterf
    module procedure :: mfi_ssterf
    module procedure :: mfi_dsterf
end interface

contains

!> Modern interface for [[f77_sterf:f77_sterf]].
!> See also: [[mfi_sterf]], [[f77_sterf]].
!> Computes all eigenvalues of a real symmetric tridiagonal matrix
!> (no eigenvectors). `d` is the diagonal (on exit the eigenvalues in
!> ascending order); `e` is the subdiagonal and is used as workspace
!> (destroyed on exit).
!>
!> `info` follows the LAPACK convention (`> 0`: failed to converge, only
!> returned, never raised); MFI's own error is `-1001` (short `e`).
pure subroutine mfi_ssterf(d, e, info)
    real(REAL32), intent(inout) :: d(:)
    real(REAL32), intent(inout) :: e(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n
    n = size(d)
    if (size(e) < max(0,n-1)) then
        local_info = -1001
    else
        call f77_sterf(n, d, e, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_sterf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_sterf:f77_sterf]].
!> See also: [[mfi_sterf]], [[f77_sterf]].
!> Computes all eigenvalues of a real symmetric tridiagonal matrix
!> (no eigenvectors). `d` is the diagonal (on exit the eigenvalues in
!> ascending order); `e` is the subdiagonal and is used as workspace
!> (destroyed on exit).
!>
!> `info` follows the LAPACK convention (`> 0`: failed to converge, only
!> returned, never raised); MFI's own error is `-1001` (short `e`).
pure subroutine mfi_dsterf(d, e, info)
    real(REAL64), intent(inout) :: d(:)
    real(REAL64), intent(inout) :: e(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n
    n = size(d)
    if (size(e) < max(0,n-1)) then
        local_info = -1001
    else
        call f77_sterf(n, d, e, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_sterf', local_info)
    end if
end subroutine
end module

