module mfi_lapack_pttrs
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for PTTRS.
!> Supports s, d, c, z.
!> See also:
!> [[f77_pttrs:spttrs]], [[f77_pttrs:dpttrs]], [[f77_pttrs:cpttrs]], [[f77_pttrs:zpttrs]].
interface mfi_pttrs
    module procedure :: mfi_spttrs
    module procedure :: mfi_dpttrs
    module procedure :: mfi_cpttrs
    module procedure :: mfi_zpttrs
end interface

contains

!> Modern interface for [[f77_pttrs:f77_pttrs]].
!> See also: [[mfi_pttrs]], [[f77_pttrs]].
!> Solves the tridiagonal system \( A X = B \) using the factors from
!> [[mfi_pttrf]]. `d` is real for all types, `e` real (s/d) or complex
!> (c/z). For complex types `uplo` (default `'U'`) selects the factor form.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (short `e` or `b`).
pure subroutine mfi_spttrs(d, e, b, info)
    real(REAL32), intent(in) :: d(:)
    real(REAL32), intent(in) :: e(:)
    real(REAL32), intent(inout) :: b(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb
    n = size(d)
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    if (size(e) < max(0,n-1) .or. size(b,1) < max(1,n)) then
        local_info = -1001
    else
        call f77_pttrs(n, nrhs, d, e, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pttrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pttrs:f77_pttrs]].
!> See also: [[mfi_pttrs]], [[f77_pttrs]].
!> Solves the tridiagonal system \( A X = B \) using the factors from
!> [[mfi_pttrf]]. `d` is real for all types, `e` real (s/d) or complex
!> (c/z). For complex types `uplo` (default `'U'`) selects the factor form.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (short `e` or `b`).
pure subroutine mfi_dpttrs(d, e, b, info)
    real(REAL64), intent(in) :: d(:)
    real(REAL64), intent(in) :: e(:)
    real(REAL64), intent(inout) :: b(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb
    n = size(d)
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    if (size(e) < max(0,n-1) .or. size(b,1) < max(1,n)) then
        local_info = -1001
    else
        call f77_pttrs(n, nrhs, d, e, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pttrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pttrs:f77_pttrs]].
!> See also: [[mfi_pttrs]], [[f77_pttrs]].
!> Solves the tridiagonal system \( A X = B \) using the factors from
!> [[mfi_pttrf]]. `d` is real for all types, `e` real (s/d) or complex
!> (c/z). For complex types `uplo` (default `'U'`) selects the factor form.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (short `e` or `b`).
pure subroutine mfi_cpttrs(d, e, b, uplo, info)
    real(REAL32), intent(in) :: d(:)
    complex(REAL32), intent(in) :: e(:)
    complex(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    n = size(d)
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    if (size(e) < max(0,n-1) .or. size(b,1) < max(1,n)) then
        local_info = -1001
    else
        call f77_pttrs(local_uplo, n, nrhs, d, e, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pttrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pttrs:f77_pttrs]].
!> See also: [[mfi_pttrs]], [[f77_pttrs]].
!> Solves the tridiagonal system \( A X = B \) using the factors from
!> [[mfi_pttrf]]. `d` is real for all types, `e` real (s/d) or complex
!> (c/z). For complex types `uplo` (default `'U'`) selects the factor form.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (short `e` or `b`).
pure subroutine mfi_zpttrs(d, e, b, uplo, info)
    real(REAL64), intent(in) :: d(:)
    complex(REAL64), intent(in) :: e(:)
    complex(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    n = size(d)
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    if (size(e) < max(0,n-1) .or. size(b,1) < max(1,n)) then
        local_info = -1001
    else
        call f77_pttrs(local_uplo, n, nrhs, d, e, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pttrs', local_info)
    end if
end subroutine
end module

