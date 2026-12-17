module mfi_lapack_sygst
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for SYGST.
!> Supports s, d.
!> See also:
!> [[f77_sygst:ssygst]], [[f77_sygst:dsygst]].
interface mfi_sygst
    module procedure :: mfi_ssygst
    module procedure :: mfi_dsygst
end interface

contains

!> Modern interface for [[f77_sygst:f77_sygst]].
!> See also: [[mfi_sygst]], [[f77_sygst]].
!> Reduces the symmetric/Hermitian positive-definite generalized eigenproblem
!> \( A x = \lambda B x \) to standard form.
!>
!> `b` must hold the Cholesky factor of the positive definite matrix `B`
!> (e.g. from [[mfi_potrf]] or [[mfi_posv]]). `itype` selects the problem:
!> `1` for \( A x = \lambda B x \), `2` for \( A B x = \lambda x \) and
!> `3` for \( B A x = \lambda x \). `a` is overwritten by the transformed
!> matrix; `uplo` selects the stored triangle (`'U'` by default).
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (invalid `itype`/`uplo` or short `a`/`b`).
pure subroutine mfi_ssygst(a, b, itype, uplo, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(in) :: b(:,:)
    integer, intent(in), optional :: itype
    integer :: local_itype
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, ldb
    n = size(a,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    if (present(itype)) then
        local_itype = itype
    else
        local_itype = 1
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. local_itype < 1 .or. local_itype > 3) then
        local_info = -1001
    else if (size(a,1) < n .or. size(b,1) < n .or. size(b,2) < n) then
        local_info = -1001
    else
        call f77_sygst(local_itype, local_uplo, n, a, lda, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_sygst', local_info)
    end if
end subroutine
!> Modern interface for [[f77_sygst:f77_sygst]].
!> See also: [[mfi_sygst]], [[f77_sygst]].
!> Reduces the symmetric/Hermitian positive-definite generalized eigenproblem
!> \( A x = \lambda B x \) to standard form.
!>
!> `b` must hold the Cholesky factor of the positive definite matrix `B`
!> (e.g. from [[mfi_potrf]] or [[mfi_posv]]). `itype` selects the problem:
!> `1` for \( A x = \lambda B x \), `2` for \( A B x = \lambda x \) and
!> `3` for \( B A x = \lambda x \). `a` is overwritten by the transformed
!> matrix; `uplo` selects the stored triangle (`'U'` by default).
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (invalid `itype`/`uplo` or short `a`/`b`).
pure subroutine mfi_dsygst(a, b, itype, uplo, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(in) :: b(:,:)
    integer, intent(in), optional :: itype
    integer :: local_itype
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, ldb
    n = size(a,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    if (present(itype)) then
        local_itype = itype
    else
        local_itype = 1
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. local_itype < 1 .or. local_itype > 3) then
        local_info = -1001
    else if (size(a,1) < n .or. size(b,1) < n .or. size(b,2) < n) then
        local_info = -1001
    else
        call f77_sygst(local_itype, local_uplo, n, a, lda, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_sygst', local_info)
    end if
end subroutine
end module

