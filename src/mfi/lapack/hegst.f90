module mfi_lapack_hegst
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for HEGST.
!> Supports c, z.
!> See also:
!> [[f77_hegst:chegst]], [[f77_hegst:zhegst]].
interface mfi_hegst
    module procedure :: mfi_chegst
    module procedure :: mfi_zhegst
end interface

contains

!> Modern interface for [[f77_hegst:f77_hegst]].
!> See also: [[mfi_hegst]], [[f77_hegst]].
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
pure subroutine mfi_chegst(a, b, itype, uplo, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(in) :: b(:,:)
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
        call f77_hegst(local_itype, local_uplo, n, a, lda, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_hegst', local_info)
    end if
end subroutine
!> Modern interface for [[f77_hegst:f77_hegst]].
!> See also: [[mfi_hegst]], [[f77_hegst]].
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
pure subroutine mfi_zhegst(a, b, itype, uplo, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(in) :: b(:,:)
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
        call f77_hegst(local_itype, local_uplo, n, a, lda, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_hegst', local_info)
    end if
end subroutine
end module

