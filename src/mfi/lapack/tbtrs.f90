module mfi_lapack_tbtrs
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for TBTRS.
!> Supports s, d, c, z.
!> See also:
!> [[f77_tbtrs:stbtrs]], [[f77_tbtrs:dtbtrs]], [[f77_tbtrs:ctbtrs]], [[f77_tbtrs:ztbtrs]].
interface mfi_tbtrs
    module procedure :: mfi_stbtrs
    module procedure :: mfi_dtbtrs
    module procedure :: mfi_ctbtrs
    module procedure :: mfi_ztbtrs
end interface

contains

!> Modern interface for [[f77_tbtrs:f77_tbtrs]].
!> See also: [[mfi_tbtrs]], [[f77_tbtrs]].
!> Solves the triangular banded system \( A X = B \) (`trans='N'`, the
!> default), \( A^T X = B \) (`trans='T'`, or `'C'` for real types) or
!> \( A^H X = B \) (`'C'` for complex types).
!>
!> `ab` is the triangular band matrix in band storage (`kd+1` rows by `n`
!> columns), with `kd = size(ab,1)-1` and `n = size(ab,2)`. `uplo`
!> (default `'U'`) selects upper/lower storage, `trans` (default `'N'`)
!> the operation, and `diag` (default `'N'`) whether the diagonal is
!> unit.
!>
!> `info` follows the LAPACK convention (`> 0`: A is singular); MFI's own
!> error is `-1001` (invalid selector, short `b`, or an empty band with
!> `n > 0`).
pure subroutine mfi_stbtrs(ab, b, uplo, trans, diag, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: ab(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: trans
    character :: local_trans
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, nrhs, ldab, ldb
    n = size(ab,2)
    kd = size(ab,1)-1
    nrhs = size(b,2)
    ldab = max(1,size(ab,1))
    ldb = max(1,size(b,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    if (index('UuLl', local_uplo) == 0 .or. index('NnTtCc', local_trans) == 0 .or. &
        index('NnUu', local_diag) == 0 .or. size(b,1) < max(1,n)) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else if (kd < 0) then
        local_info = -1001
    else
        call f77_tbtrs(local_uplo, local_trans, local_diag, n, kd, nrhs, ab, ldab, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tbtrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_tbtrs:f77_tbtrs]].
!> See also: [[mfi_tbtrs]], [[f77_tbtrs]].
!> Solves the triangular banded system \( A X = B \) (`trans='N'`, the
!> default), \( A^T X = B \) (`trans='T'`, or `'C'` for real types) or
!> \( A^H X = B \) (`'C'` for complex types).
!>
!> `ab` is the triangular band matrix in band storage (`kd+1` rows by `n`
!> columns), with `kd = size(ab,1)-1` and `n = size(ab,2)`. `uplo`
!> (default `'U'`) selects upper/lower storage, `trans` (default `'N'`)
!> the operation, and `diag` (default `'N'`) whether the diagonal is
!> unit.
!>
!> `info` follows the LAPACK convention (`> 0`: A is singular); MFI's own
!> error is `-1001` (invalid selector, short `b`, or an empty band with
!> `n > 0`).
pure subroutine mfi_dtbtrs(ab, b, uplo, trans, diag, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: ab(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: trans
    character :: local_trans
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, nrhs, ldab, ldb
    n = size(ab,2)
    kd = size(ab,1)-1
    nrhs = size(b,2)
    ldab = max(1,size(ab,1))
    ldb = max(1,size(b,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    if (index('UuLl', local_uplo) == 0 .or. index('NnTtCc', local_trans) == 0 .or. &
        index('NnUu', local_diag) == 0 .or. size(b,1) < max(1,n)) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else if (kd < 0) then
        local_info = -1001
    else
        call f77_tbtrs(local_uplo, local_trans, local_diag, n, kd, nrhs, ab, ldab, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tbtrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_tbtrs:f77_tbtrs]].
!> See also: [[mfi_tbtrs]], [[f77_tbtrs]].
!> Solves the triangular banded system \( A X = B \) (`trans='N'`, the
!> default), \( A^T X = B \) (`trans='T'`, or `'C'` for real types) or
!> \( A^H X = B \) (`'C'` for complex types).
!>
!> `ab` is the triangular band matrix in band storage (`kd+1` rows by `n`
!> columns), with `kd = size(ab,1)-1` and `n = size(ab,2)`. `uplo`
!> (default `'U'`) selects upper/lower storage, `trans` (default `'N'`)
!> the operation, and `diag` (default `'N'`) whether the diagonal is
!> unit.
!>
!> `info` follows the LAPACK convention (`> 0`: A is singular); MFI's own
!> error is `-1001` (invalid selector, short `b`, or an empty band with
!> `n > 0`).
pure subroutine mfi_ctbtrs(ab, b, uplo, trans, diag, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: ab(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: trans
    character :: local_trans
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, nrhs, ldab, ldb
    n = size(ab,2)
    kd = size(ab,1)-1
    nrhs = size(b,2)
    ldab = max(1,size(ab,1))
    ldb = max(1,size(b,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    if (index('UuLl', local_uplo) == 0 .or. index('NnTtCc', local_trans) == 0 .or. &
        index('NnUu', local_diag) == 0 .or. size(b,1) < max(1,n)) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else if (kd < 0) then
        local_info = -1001
    else
        call f77_tbtrs(local_uplo, local_trans, local_diag, n, kd, nrhs, ab, ldab, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tbtrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_tbtrs:f77_tbtrs]].
!> See also: [[mfi_tbtrs]], [[f77_tbtrs]].
!> Solves the triangular banded system \( A X = B \) (`trans='N'`, the
!> default), \( A^T X = B \) (`trans='T'`, or `'C'` for real types) or
!> \( A^H X = B \) (`'C'` for complex types).
!>
!> `ab` is the triangular band matrix in band storage (`kd+1` rows by `n`
!> columns), with `kd = size(ab,1)-1` and `n = size(ab,2)`. `uplo`
!> (default `'U'`) selects upper/lower storage, `trans` (default `'N'`)
!> the operation, and `diag` (default `'N'`) whether the diagonal is
!> unit.
!>
!> `info` follows the LAPACK convention (`> 0`: A is singular); MFI's own
!> error is `-1001` (invalid selector, short `b`, or an empty band with
!> `n > 0`).
pure subroutine mfi_ztbtrs(ab, b, uplo, trans, diag, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: ab(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: trans
    character :: local_trans
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, nrhs, ldab, ldb
    n = size(ab,2)
    kd = size(ab,1)-1
    nrhs = size(b,2)
    ldab = max(1,size(ab,1))
    ldb = max(1,size(b,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    if (index('UuLl', local_uplo) == 0 .or. index('NnTtCc', local_trans) == 0 .or. &
        index('NnUu', local_diag) == 0 .or. size(b,1) < max(1,n)) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else if (kd < 0) then
        local_info = -1001
    else
        call f77_tbtrs(local_uplo, local_trans, local_diag, n, kd, nrhs, ab, ldab, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tbtrs', local_info)
    end if
end subroutine
end module

