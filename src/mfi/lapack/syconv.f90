module mfi_lapack_syconv
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for SYCONV.
!> Supports s, d, c, z.
!> See also:
!> [[f77_syconv:ssyconv]], [[f77_syconv:dsyconv]], [[f77_syconv:csyconv]], [[f77_syconv:zsyconv]].
interface mfi_syconv
    module procedure :: mfi_ssyconv
    module procedure :: mfi_dsyconv
    module procedure :: mfi_csyconv
    module procedure :: mfi_zsyconv
end interface

contains

!> Modern interface for [[f77_syconv:f77_syconv]].
!> See also: [[mfi_syconv]], [[f77_syconv]].
!> Converts the factorization produced by `?sytrf`/`?hetrf` (interchange
!> format with pivots `ipiv`) into the L D L^T form (`way='C'`, the
!> default) or reverts it back (`way='R'`).
!>
!> `a` holds the factor on entry and is converted in place. `e` (at
!> least `n`) receives the off-diagonal entries of the 2x2 blocks of D
!> for `way='C'` and must hold them on entry for `way='R'` (the
!> conversion is not reversible without it). `ipiv` (at least `n`) is
!> not modified. `uplo` (default `'U'`) selects the factorized triangle.
!>
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own error is `-1001` (invalid wrapper argument).
pure subroutine mfi_ssyconv(a, ipiv, e, uplo, way, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    integer, intent(in) :: ipiv(:)
    real(REAL32), intent(inout) :: e(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: way
    character :: local_way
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
    if (present(way)) then
        local_way = way
    else
        local_way = 'C'
    end if
    if (size(a,1) < n .or. size(ipiv) < n .or. size(e) < n) then
        local_info = -1001
    else if (index('UuLl', local_uplo) == 0 .or. index('CcRr', local_way) == 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_syconv(local_uplo, local_way, n, a, lda, ipiv, e, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_syconv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_syconv:f77_syconv]].
!> See also: [[mfi_syconv]], [[f77_syconv]].
!> Converts the factorization produced by `?sytrf`/`?hetrf` (interchange
!> format with pivots `ipiv`) into the L D L^T form (`way='C'`, the
!> default) or reverts it back (`way='R'`).
!>
!> `a` holds the factor on entry and is converted in place. `e` (at
!> least `n`) receives the off-diagonal entries of the 2x2 blocks of D
!> for `way='C'` and must hold them on entry for `way='R'` (the
!> conversion is not reversible without it). `ipiv` (at least `n`) is
!> not modified. `uplo` (default `'U'`) selects the factorized triangle.
!>
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own error is `-1001` (invalid wrapper argument).
pure subroutine mfi_dsyconv(a, ipiv, e, uplo, way, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    integer, intent(in) :: ipiv(:)
    real(REAL64), intent(inout) :: e(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: way
    character :: local_way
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
    if (present(way)) then
        local_way = way
    else
        local_way = 'C'
    end if
    if (size(a,1) < n .or. size(ipiv) < n .or. size(e) < n) then
        local_info = -1001
    else if (index('UuLl', local_uplo) == 0 .or. index('CcRr', local_way) == 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_syconv(local_uplo, local_way, n, a, lda, ipiv, e, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_syconv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_syconv:f77_syconv]].
!> See also: [[mfi_syconv]], [[f77_syconv]].
!> Converts the factorization produced by `?sytrf`/`?hetrf` (interchange
!> format with pivots `ipiv`) into the L D L^T form (`way='C'`, the
!> default) or reverts it back (`way='R'`).
!>
!> `a` holds the factor on entry and is converted in place. `e` (at
!> least `n`) receives the off-diagonal entries of the 2x2 blocks of D
!> for `way='C'` and must hold them on entry for `way='R'` (the
!> conversion is not reversible without it). `ipiv` (at least `n`) is
!> not modified. `uplo` (default `'U'`) selects the factorized triangle.
!>
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own error is `-1001` (invalid wrapper argument).
pure subroutine mfi_csyconv(a, ipiv, e, uplo, way, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    integer, intent(in) :: ipiv(:)
    complex(REAL32), intent(inout) :: e(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: way
    character :: local_way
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
    if (present(way)) then
        local_way = way
    else
        local_way = 'C'
    end if
    if (size(a,1) < n .or. size(ipiv) < n .or. size(e) < n) then
        local_info = -1001
    else if (index('UuLl', local_uplo) == 0 .or. index('CcRr', local_way) == 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_syconv(local_uplo, local_way, n, a, lda, ipiv, e, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_syconv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_syconv:f77_syconv]].
!> See also: [[mfi_syconv]], [[f77_syconv]].
!> Converts the factorization produced by `?sytrf`/`?hetrf` (interchange
!> format with pivots `ipiv`) into the L D L^T form (`way='C'`, the
!> default) or reverts it back (`way='R'`).
!>
!> `a` holds the factor on entry and is converted in place. `e` (at
!> least `n`) receives the off-diagonal entries of the 2x2 blocks of D
!> for `way='C'` and must hold them on entry for `way='R'` (the
!> conversion is not reversible without it). `ipiv` (at least `n`) is
!> not modified. `uplo` (default `'U'`) selects the factorized triangle.
!>
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own error is `-1001` (invalid wrapper argument).
pure subroutine mfi_zsyconv(a, ipiv, e, uplo, way, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    integer, intent(in) :: ipiv(:)
    complex(REAL64), intent(inout) :: e(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: way
    character :: local_way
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
    if (present(way)) then
        local_way = way
    else
        local_way = 'C'
    end if
    if (size(a,1) < n .or. size(ipiv) < n .or. size(e) < n) then
        local_info = -1001
    else if (index('UuLl', local_uplo) == 0 .or. index('CcRr', local_way) == 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_syconv(local_uplo, local_way, n, a, lda, ipiv, e, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_syconv', local_info)
    end if
end subroutine
end module

