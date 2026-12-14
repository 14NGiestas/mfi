module mfi_lapack_pbtrs
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for PBTRS.
!> Supports s, d, c, z.
!> See also:
!> [[f77_pbtrs:spbtrs]], [[f77_pbtrs:dpbtrs]], [[f77_pbtrs:cpbtrs]], [[f77_pbtrs:zpbtrs]].
interface mfi_pbtrs
    module procedure :: mfi_spbtrs
    module procedure :: mfi_dpbtrs
    module procedure :: mfi_cpbtrs
    module procedure :: mfi_zpbtrs
end interface

contains

!> Modern interface for [[f77_pbtrs:f77_pbtrs]].
!> See also: [[mfi_pbtrs]], [[f77_pbtrs]].
!> Solves the banded system \( A X = B \) using the Cholesky factors from
!> [[mfi_pbtrf]]. `ab` is the band storage `(kd+1, n)` of the factors.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (invalid `uplo`, `b` with fewer than `n` rows, or an empty band with
!> `n > 0`).
pure subroutine mfi_spbtrs(ab, b, uplo, info)
    real(REAL32), intent(in) :: ab(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, nrhs, ldab, ldb
    n = size(ab,2)
    kd = size(ab,1) - 1
    nrhs = size(b,2)
    ldab = max(1,size(ab,1))
    ldb = max(1,size(b,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. size(b,1) < max(1,n)) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else if (kd < 0) then
        local_info = -1001
    else
        call f77_pbtrs(local_uplo, n, kd, nrhs, ab, ldab, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbtrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pbtrs:f77_pbtrs]].
!> See also: [[mfi_pbtrs]], [[f77_pbtrs]].
!> Solves the banded system \( A X = B \) using the Cholesky factors from
!> [[mfi_pbtrf]]. `ab` is the band storage `(kd+1, n)` of the factors.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (invalid `uplo`, `b` with fewer than `n` rows, or an empty band with
!> `n > 0`).
pure subroutine mfi_dpbtrs(ab, b, uplo, info)
    real(REAL64), intent(in) :: ab(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, nrhs, ldab, ldb
    n = size(ab,2)
    kd = size(ab,1) - 1
    nrhs = size(b,2)
    ldab = max(1,size(ab,1))
    ldb = max(1,size(b,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. size(b,1) < max(1,n)) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else if (kd < 0) then
        local_info = -1001
    else
        call f77_pbtrs(local_uplo, n, kd, nrhs, ab, ldab, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbtrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pbtrs:f77_pbtrs]].
!> See also: [[mfi_pbtrs]], [[f77_pbtrs]].
!> Solves the banded system \( A X = B \) using the Cholesky factors from
!> [[mfi_pbtrf]]. `ab` is the band storage `(kd+1, n)` of the factors.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (invalid `uplo`, `b` with fewer than `n` rows, or an empty band with
!> `n > 0`).
pure subroutine mfi_cpbtrs(ab, b, uplo, info)
    complex(REAL32), intent(in) :: ab(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, nrhs, ldab, ldb
    n = size(ab,2)
    kd = size(ab,1) - 1
    nrhs = size(b,2)
    ldab = max(1,size(ab,1))
    ldb = max(1,size(b,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. size(b,1) < max(1,n)) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else if (kd < 0) then
        local_info = -1001
    else
        call f77_pbtrs(local_uplo, n, kd, nrhs, ab, ldab, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbtrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pbtrs:f77_pbtrs]].
!> See also: [[mfi_pbtrs]], [[f77_pbtrs]].
!> Solves the banded system \( A X = B \) using the Cholesky factors from
!> [[mfi_pbtrf]]. `ab` is the band storage `(kd+1, n)` of the factors.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (invalid `uplo`, `b` with fewer than `n` rows, or an empty band with
!> `n > 0`).
pure subroutine mfi_zpbtrs(ab, b, uplo, info)
    complex(REAL64), intent(in) :: ab(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, nrhs, ldab, ldb
    n = size(ab,2)
    kd = size(ab,1) - 1
    nrhs = size(b,2)
    ldab = max(1,size(ab,1))
    ldb = max(1,size(b,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. size(b,1) < max(1,n)) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else if (kd < 0) then
        local_info = -1001
    else
        call f77_pbtrs(local_uplo, n, kd, nrhs, ab, ldab, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbtrs', local_info)
    end if
end subroutine
end module

