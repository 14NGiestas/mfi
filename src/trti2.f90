module mfi_lapack_trti2
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for TRTI2.
!> Supports s, d, c, z.
!> See also:
!> [[f77_trti2:strti2]], [[f77_trti2:dtrti2]], [[f77_trti2:ctrti2]], [[f77_trti2:ztrti2]].
interface mfi_trti2
    module procedure :: mfi_strti2
    module procedure :: mfi_dtrti2
    module procedure :: mfi_ctrti2
    module procedure :: mfi_ztrti2
end interface

contains

!> Modern interface for [[f77_trti2:f77_trti2]].
!> See also: [[mfi_trti2]], [[f77_trti2]].
!> Computes the inverse of a triangular matrix. `uplo` selects the stored
!> triangle (default `'U'`) and `diag` whether the diagonal is unit
!> (default `'N'`, i.e. non-unit).
!>
!> `info < 0` reports an illegal argument (LAPACK numbering) and
!> the unblocked `?trti2` never returns positive `info`: an exactly singular
!> matrix yields non-finite entries instead. `-1001` is returned when `a`
!> has fewer than `n` rows.
pure subroutine mfi_strti2(a, uplo, diag, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    lda = max(1,size(a,1))
    n = size(a,2)
    if (size(a,1) < n) then
        local_info = -1001
    else
        call f77_trti2(local_uplo, local_diag, n, a, lda, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trti2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trti2:f77_trti2]].
!> See also: [[mfi_trti2]], [[f77_trti2]].
!> Computes the inverse of a triangular matrix. `uplo` selects the stored
!> triangle (default `'U'`) and `diag` whether the diagonal is unit
!> (default `'N'`, i.e. non-unit).
!>
!> `info < 0` reports an illegal argument (LAPACK numbering) and
!> the unblocked `?trti2` never returns positive `info`: an exactly singular
!> matrix yields non-finite entries instead. `-1001` is returned when `a`
!> has fewer than `n` rows.
pure subroutine mfi_dtrti2(a, uplo, diag, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    lda = max(1,size(a,1))
    n = size(a,2)
    if (size(a,1) < n) then
        local_info = -1001
    else
        call f77_trti2(local_uplo, local_diag, n, a, lda, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trti2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trti2:f77_trti2]].
!> See also: [[mfi_trti2]], [[f77_trti2]].
!> Computes the inverse of a triangular matrix. `uplo` selects the stored
!> triangle (default `'U'`) and `diag` whether the diagonal is unit
!> (default `'N'`, i.e. non-unit).
!>
!> `info < 0` reports an illegal argument (LAPACK numbering) and
!> the unblocked `?trti2` never returns positive `info`: an exactly singular
!> matrix yields non-finite entries instead. `-1001` is returned when `a`
!> has fewer than `n` rows.
pure subroutine mfi_ctrti2(a, uplo, diag, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    lda = max(1,size(a,1))
    n = size(a,2)
    if (size(a,1) < n) then
        local_info = -1001
    else
        call f77_trti2(local_uplo, local_diag, n, a, lda, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trti2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trti2:f77_trti2]].
!> See also: [[mfi_trti2]], [[f77_trti2]].
!> Computes the inverse of a triangular matrix. `uplo` selects the stored
!> triangle (default `'U'`) and `diag` whether the diagonal is unit
!> (default `'N'`, i.e. non-unit).
!>
!> `info < 0` reports an illegal argument (LAPACK numbering) and
!> the unblocked `?trti2` never returns positive `info`: an exactly singular
!> matrix yields non-finite entries instead. `-1001` is returned when `a`
!> has fewer than `n` rows.
pure subroutine mfi_ztrti2(a, uplo, diag, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    lda = max(1,size(a,1))
    n = size(a,2)
    if (size(a,1) < n) then
        local_info = -1001
    else
        call f77_trti2(local_uplo, local_diag, n, a, lda, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trti2', local_info)
    end if
end subroutine
end module

