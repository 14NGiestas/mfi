module mfi_lapack_trtri
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for TRTRI.
!> Supports s, d, c, z.
!> See also:
!> [[f77_trtri:strtri]], [[f77_trtri:dtrtri]], [[f77_trtri:ctrtri]], [[f77_trtri:ztrtri]].
interface mfi_trtri
    module procedure :: mfi_strtri
    module procedure :: mfi_dtrtri
    module procedure :: mfi_ctrtri
    module procedure :: mfi_ztrtri
end interface

contains

!> Modern interface for [[f77_trtri:f77_trtri]].
!> See also: [[mfi_trtri]], [[f77_trtri]].
!> Computes the inverse of a triangular matrix. `uplo` selects the stored
!> triangle (default `'U'`) and `diag` whether the diagonal is unit
!> (default `'N'`, i.e. non-unit).
!>
!> `info < 0` reports an illegal argument (LAPACK numbering) and
!> `info > 0` means `A(info,info)` is exactly zero, so A is singular.
!> `-1001` is returned when `a` has fewer than `n` rows.
pure subroutine mfi_strtri(a, uplo, diag, info)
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
        call f77_trtri(local_uplo, local_diag, n, a, lda, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trtri', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trtri:f77_trtri]].
!> See also: [[mfi_trtri]], [[f77_trtri]].
!> Computes the inverse of a triangular matrix. `uplo` selects the stored
!> triangle (default `'U'`) and `diag` whether the diagonal is unit
!> (default `'N'`, i.e. non-unit).
!>
!> `info < 0` reports an illegal argument (LAPACK numbering) and
!> `info > 0` means `A(info,info)` is exactly zero, so A is singular.
!> `-1001` is returned when `a` has fewer than `n` rows.
pure subroutine mfi_dtrtri(a, uplo, diag, info)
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
        call f77_trtri(local_uplo, local_diag, n, a, lda, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trtri', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trtri:f77_trtri]].
!> See also: [[mfi_trtri]], [[f77_trtri]].
!> Computes the inverse of a triangular matrix. `uplo` selects the stored
!> triangle (default `'U'`) and `diag` whether the diagonal is unit
!> (default `'N'`, i.e. non-unit).
!>
!> `info < 0` reports an illegal argument (LAPACK numbering) and
!> `info > 0` means `A(info,info)` is exactly zero, so A is singular.
!> `-1001` is returned when `a` has fewer than `n` rows.
pure subroutine mfi_ctrtri(a, uplo, diag, info)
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
        call f77_trtri(local_uplo, local_diag, n, a, lda, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trtri', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trtri:f77_trtri]].
!> See also: [[mfi_trtri]], [[f77_trtri]].
!> Computes the inverse of a triangular matrix. `uplo` selects the stored
!> triangle (default `'U'`) and `diag` whether the diagonal is unit
!> (default `'N'`, i.e. non-unit).
!>
!> `info < 0` reports an illegal argument (LAPACK numbering) and
!> `info > 0` means `A(info,info)` is exactly zero, so A is singular.
!> `-1001` is returned when `a` has fewer than `n` rows.
pure subroutine mfi_ztrtri(a, uplo, diag, info)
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
        call f77_trtri(local_uplo, local_diag, n, a, lda, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trtri', local_info)
    end if
end subroutine
end module

