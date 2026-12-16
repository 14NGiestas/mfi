module mfi_lapack_tptrs
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for TPTRS.
!> Supports s, d, c, z.
!> See also:
!> [[f77_tptrs:stptrs]], [[f77_tptrs:dtptrs]], [[f77_tptrs:ctptrs]], [[f77_tptrs:ztptrs]].
interface mfi_tptrs
    module procedure :: mfi_stptrs
    module procedure :: mfi_dtptrs
    module procedure :: mfi_ctptrs
    module procedure :: mfi_ztptrs
end interface

contains

!> Modern interface for [[f77_tptrs:f77_tptrs]].
!> See also: [[mfi_tptrs]], [[f77_tptrs]].
!> Solves the triangular system \( A X = B \) (`trans='N'`), \( A^T X = B \)
!> (`'T'`, or `'C'` for real types) or \( A^H X = B \) (`'C'` for complex), with
!> \( A \) in packed storage: `n` is the largest value with
!> `n(n+1)/2 <= size(ap)` (extra elements are ignored) and `b` may have more
!> than `n` rows.
!>
!> `uplo` (`'U'` default), `trans` (`'N'`) and `diag` (`'N'`) are optional.
!> `info` follows the LAPACK convention (`> 0`: A is singular); MFI's own
!> error is `-1001` (invalid selector or short `b`).
pure subroutine mfi_stptrs(ap, b, uplo, trans, diag, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: ap(:)
    real(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: trans
    character :: local_trans
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, apn
    apn = size(ap)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    nrhs = size(b,2)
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
        index('NnUu', local_diag) == 0) then
        local_info = -1001
    else if (size(b,1) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_tptrs(local_uplo, local_trans, local_diag, n, nrhs, ap, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tptrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_tptrs:f77_tptrs]].
!> See also: [[mfi_tptrs]], [[f77_tptrs]].
!> Solves the triangular system \( A X = B \) (`trans='N'`), \( A^T X = B \)
!> (`'T'`, or `'C'` for real types) or \( A^H X = B \) (`'C'` for complex), with
!> \( A \) in packed storage: `n` is the largest value with
!> `n(n+1)/2 <= size(ap)` (extra elements are ignored) and `b` may have more
!> than `n` rows.
!>
!> `uplo` (`'U'` default), `trans` (`'N'`) and `diag` (`'N'`) are optional.
!> `info` follows the LAPACK convention (`> 0`: A is singular); MFI's own
!> error is `-1001` (invalid selector or short `b`).
pure subroutine mfi_dtptrs(ap, b, uplo, trans, diag, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: ap(:)
    real(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: trans
    character :: local_trans
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, apn
    apn = size(ap)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    nrhs = size(b,2)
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
        index('NnUu', local_diag) == 0) then
        local_info = -1001
    else if (size(b,1) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_tptrs(local_uplo, local_trans, local_diag, n, nrhs, ap, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tptrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_tptrs:f77_tptrs]].
!> See also: [[mfi_tptrs]], [[f77_tptrs]].
!> Solves the triangular system \( A X = B \) (`trans='N'`), \( A^T X = B \)
!> (`'T'`, or `'C'` for real types) or \( A^H X = B \) (`'C'` for complex), with
!> \( A \) in packed storage: `n` is the largest value with
!> `n(n+1)/2 <= size(ap)` (extra elements are ignored) and `b` may have more
!> than `n` rows.
!>
!> `uplo` (`'U'` default), `trans` (`'N'`) and `diag` (`'N'`) are optional.
!> `info` follows the LAPACK convention (`> 0`: A is singular); MFI's own
!> error is `-1001` (invalid selector or short `b`).
pure subroutine mfi_ctptrs(ap, b, uplo, trans, diag, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: ap(:)
    complex(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: trans
    character :: local_trans
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, apn
    apn = size(ap)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    nrhs = size(b,2)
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
        index('NnUu', local_diag) == 0) then
        local_info = -1001
    else if (size(b,1) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_tptrs(local_uplo, local_trans, local_diag, n, nrhs, ap, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tptrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_tptrs:f77_tptrs]].
!> See also: [[mfi_tptrs]], [[f77_tptrs]].
!> Solves the triangular system \( A X = B \) (`trans='N'`), \( A^T X = B \)
!> (`'T'`, or `'C'` for real types) or \( A^H X = B \) (`'C'` for complex), with
!> \( A \) in packed storage: `n` is the largest value with
!> `n(n+1)/2 <= size(ap)` (extra elements are ignored) and `b` may have more
!> than `n` rows.
!>
!> `uplo` (`'U'` default), `trans` (`'N'`) and `diag` (`'N'`) are optional.
!> `info` follows the LAPACK convention (`> 0`: A is singular); MFI's own
!> error is `-1001` (invalid selector or short `b`).
pure subroutine mfi_ztptrs(ap, b, uplo, trans, diag, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: ap(:)
    complex(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: trans
    character :: local_trans
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, apn
    apn = size(ap)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    nrhs = size(b,2)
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
        index('NnUu', local_diag) == 0) then
        local_info = -1001
    else if (size(b,1) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_tptrs(local_uplo, local_trans, local_diag, n, nrhs, ap, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tptrs', local_info)
    end if
end subroutine
end module

