module mfi_lapack_heswapr
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for HESWAPR.
!> Supports c, z.
!> See also:
!> [[f77_heswapr:cheswapr]], [[f77_heswapr:zheswapr]].
interface mfi_heswapr
    module procedure :: mfi_cheswapr
    module procedure :: mfi_zheswapr
end interface

contains

!> Modern interface for [[f77_heswapr:f77_heswapr]].
!> See also: [[mfi_heswapr]], [[f77_heswapr]].
!> Swaps rows and columns `i1` and `i2` of a Hermitian (symmetric for
!> real types) matrix stored in `a` (`n x n`), keeping it Hermitian.
!>
!> `uplo` (default `'U'`) selects the stored triangle. `i1`/`i2` may be
!> given in either order (they are normalized, as LAPACK only handles
!> `i1 <= i2`). `info` is an MFI extension (LAPACK has none here): `0` on
!> success (also for `n = 0` or `i1 == i2`) and `-1001` when `i1`/`i2` are
!> out of `1..n` or `size(a,1) < size(a,2)`.
pure subroutine mfi_cheswapr(a, i1, i2, uplo, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    integer, intent(in) :: i1
    integer, intent(in) :: i2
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
    if (size(a,1) < n .or. index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else if (i1 < 1 .or. i1 > n .or. i2 < 1 .or. i2 > n) then
        local_info = -1001
    else if (i1 == i2) then
        local_info = 0
    else
        call f77_heswapr(local_uplo, n, a, lda, min(i1,i2), max(i1,i2))
        local_info = 0
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_heswapr', local_info)
    end if
end subroutine
!> Modern interface for [[f77_heswapr:f77_heswapr]].
!> See also: [[mfi_heswapr]], [[f77_heswapr]].
!> Swaps rows and columns `i1` and `i2` of a Hermitian (symmetric for
!> real types) matrix stored in `a` (`n x n`), keeping it Hermitian.
!>
!> `uplo` (default `'U'`) selects the stored triangle. `i1`/`i2` may be
!> given in either order (they are normalized, as LAPACK only handles
!> `i1 <= i2`). `info` is an MFI extension (LAPACK has none here): `0` on
!> success (also for `n = 0` or `i1 == i2`) and `-1001` when `i1`/`i2` are
!> out of `1..n` or `size(a,1) < size(a,2)`.
pure subroutine mfi_zheswapr(a, i1, i2, uplo, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    integer, intent(in) :: i1
    integer, intent(in) :: i2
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
    if (size(a,1) < n .or. index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else if (i1 < 1 .or. i1 > n .or. i2 < 1 .or. i2 > n) then
        local_info = -1001
    else if (i1 == i2) then
        local_info = 0
    else
        call f77_heswapr(local_uplo, n, a, lda, min(i1,i2), max(i1,i2))
        local_info = 0
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_heswapr', local_info)
    end if
end subroutine
end module

