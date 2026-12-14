module mfi_lapack_hetrs
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for HETRS.
!> Supports c, z.
!> See also:
!> [[f77_hetrs:chetrs]], [[f77_hetrs:zhetrs]].
interface mfi_hetrs
    module procedure :: mfi_chetrs
    module procedure :: mfi_zhetrs
end interface

contains

!> Modern interface for [[f77_hetrs:f77_hetrs]].
!> See also: [[mfi_hetrs]], [[f77_hetrs]].
!> Solves the symmetric/Hermitian indefinite system \( A X = B \) using the
!> factors from [[mfi_sytrf]]/[[mfi_hetrf]] (`a` and `ipiv` are their
!> outputs). `b` is overwritten with the solution.
!>
!> `info` follows the LAPACK convention (`> 0`: D(i,i) is exactly zero);
!> MFI's own error is `-1001` (invalid `uplo`, or short `b`/`ipiv`).
pure subroutine mfi_chetrs(a, ipiv, b, uplo, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: a(:,:)
    integer, intent(in) :: ipiv(:)
    complex(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldb
    n = size(a,2)
    nrhs = size(b,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. size(ipiv) < n .or. size(b,1) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_hetrs(local_uplo, n, nrhs, a, lda, ipiv, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_hetrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_hetrs:f77_hetrs]].
!> See also: [[mfi_hetrs]], [[f77_hetrs]].
!> Solves the symmetric/Hermitian indefinite system \( A X = B \) using the
!> factors from [[mfi_sytrf]]/[[mfi_hetrf]] (`a` and `ipiv` are their
!> outputs). `b` is overwritten with the solution.
!>
!> `info` follows the LAPACK convention (`> 0`: D(i,i) is exactly zero);
!> MFI's own error is `-1001` (invalid `uplo`, or short `b`/`ipiv`).
pure subroutine mfi_zhetrs(a, ipiv, b, uplo, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: a(:,:)
    integer, intent(in) :: ipiv(:)
    complex(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldb
    n = size(a,2)
    nrhs = size(b,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. size(ipiv) < n .or. size(b,1) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_hetrs(local_uplo, n, nrhs, a, lda, ipiv, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_hetrs', local_info)
    end if
end subroutine
end module

