module mfi_lapack_gttrs
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GTTRS.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gttrs:sgttrs]], [[f77_gttrs:dgttrs]], [[f77_gttrs:cgttrs]], [[f77_gttrs:zgttrs]].
interface mfi_gttrs
    module procedure :: mfi_sgttrs
    module procedure :: mfi_dgttrs
    module procedure :: mfi_cgttrs
    module procedure :: mfi_zgttrs
end interface

contains

!> Modern interface for [[f77_gttrs:f77_gttrs]].
!> See also: [[mfi_gttrs]], [[f77_gttrs]].
!> Solves \( A X = B \) (`trans='N'`, the default), \( A^T X = B \)
!> (`trans='T'`, or `'C'` for real types) or \( A^H X = B \) (`'C'` for
!> complex types) using the factors from [[mfi_gttrf]].
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (buffer too short).
pure subroutine mfi_sgttrs(dl, d, du, du2, ipiv, b, trans, info)
    real(REAL32), intent(in) :: dl(:)
    real(REAL32), intent(in) :: d(:)
    real(REAL32), intent(in) :: du(:)
    real(REAL32), intent(in) :: du2(:)
    integer, intent(in) :: ipiv(:)
    real(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    n = size(d)
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    if (size(dl) < max(0,n-1) .or. size(du) < max(0,n-1) .or. &
        size(du2) < max(0,n-2) .or. size(ipiv) < n .or. size(b,1) < max(1,n)) then
        local_info = -1001
    else
        call f77_gttrs(local_trans, n, nrhs, dl, d, du, du2, ipiv, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gttrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gttrs:f77_gttrs]].
!> See also: [[mfi_gttrs]], [[f77_gttrs]].
!> Solves \( A X = B \) (`trans='N'`, the default), \( A^T X = B \)
!> (`trans='T'`, or `'C'` for real types) or \( A^H X = B \) (`'C'` for
!> complex types) using the factors from [[mfi_gttrf]].
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (buffer too short).
pure subroutine mfi_dgttrs(dl, d, du, du2, ipiv, b, trans, info)
    real(REAL64), intent(in) :: dl(:)
    real(REAL64), intent(in) :: d(:)
    real(REAL64), intent(in) :: du(:)
    real(REAL64), intent(in) :: du2(:)
    integer, intent(in) :: ipiv(:)
    real(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    n = size(d)
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    if (size(dl) < max(0,n-1) .or. size(du) < max(0,n-1) .or. &
        size(du2) < max(0,n-2) .or. size(ipiv) < n .or. size(b,1) < max(1,n)) then
        local_info = -1001
    else
        call f77_gttrs(local_trans, n, nrhs, dl, d, du, du2, ipiv, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gttrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gttrs:f77_gttrs]].
!> See also: [[mfi_gttrs]], [[f77_gttrs]].
!> Solves \( A X = B \) (`trans='N'`, the default), \( A^T X = B \)
!> (`trans='T'`, or `'C'` for real types) or \( A^H X = B \) (`'C'` for
!> complex types) using the factors from [[mfi_gttrf]].
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (buffer too short).
pure subroutine mfi_cgttrs(dl, d, du, du2, ipiv, b, trans, info)
    complex(REAL32), intent(in) :: dl(:)
    complex(REAL32), intent(in) :: d(:)
    complex(REAL32), intent(in) :: du(:)
    complex(REAL32), intent(in) :: du2(:)
    integer, intent(in) :: ipiv(:)
    complex(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    n = size(d)
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    if (size(dl) < max(0,n-1) .or. size(du) < max(0,n-1) .or. &
        size(du2) < max(0,n-2) .or. size(ipiv) < n .or. size(b,1) < max(1,n)) then
        local_info = -1001
    else
        call f77_gttrs(local_trans, n, nrhs, dl, d, du, du2, ipiv, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gttrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gttrs:f77_gttrs]].
!> See also: [[mfi_gttrs]], [[f77_gttrs]].
!> Solves \( A X = B \) (`trans='N'`, the default), \( A^T X = B \)
!> (`trans='T'`, or `'C'` for real types) or \( A^H X = B \) (`'C'` for
!> complex types) using the factors from [[mfi_gttrf]].
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (buffer too short).
pure subroutine mfi_zgttrs(dl, d, du, du2, ipiv, b, trans, info)
    complex(REAL64), intent(in) :: dl(:)
    complex(REAL64), intent(in) :: d(:)
    complex(REAL64), intent(in) :: du(:)
    complex(REAL64), intent(in) :: du2(:)
    integer, intent(in) :: ipiv(:)
    complex(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    n = size(d)
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    if (size(dl) < max(0,n-1) .or. size(du) < max(0,n-1) .or. &
        size(du2) < max(0,n-2) .or. size(ipiv) < n .or. size(b,1) < max(1,n)) then
        local_info = -1001
    else
        call f77_gttrs(local_trans, n, nrhs, dl, d, du, du2, ipiv, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gttrs', local_info)
    end if
end subroutine
end module

