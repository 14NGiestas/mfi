module mfi_lapack_pbsv
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for PBSV.
!> Supports s, d, c, z.
!> See also:
!> [[f77_pbsv:spbsv]], [[f77_pbsv:dpbsv]], [[f77_pbsv:cpbsv]], [[f77_pbsv:zpbsv]].
interface mfi_pbsv
    module procedure :: mfi_spbsv
    module procedure :: mfi_dpbsv
    module procedure :: mfi_cpbsv
    module procedure :: mfi_zpbsv
end interface

contains

!> Modern interface for [[f77_pbsv:f77_pbsv]].
!> See also: [[mfi_pbsv]], [[f77_pbsv]].
!> Solves the positive definite banded system \( A X = B \). `ab` is the
!> band storage `(kd+1, n)` with `kd = size(ab,1)-1` and is overwritten
!> with the Cholesky factor.
!>
!> `info` follows the LAPACK convention (`> 0`: the leading minor is not
!> positive definite); MFI's own error is `-1001` (invalid `uplo`, or short
!> `ab`/`b`).
pure subroutine mfi_spbsv(ab, b, uplo, info)
    real(REAL32), intent(inout) :: ab(:,:)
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
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else if (kd < 0 .or. size(b,1) < n) then
        local_info = -1001
    else
        call f77_pbsv(local_uplo, n, kd, nrhs, ab, ldab, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pbsv:f77_pbsv]].
!> See also: [[mfi_pbsv]], [[f77_pbsv]].
!> Solves the positive definite banded system \( A X = B \). `ab` is the
!> band storage `(kd+1, n)` with `kd = size(ab,1)-1` and is overwritten
!> with the Cholesky factor.
!>
!> `info` follows the LAPACK convention (`> 0`: the leading minor is not
!> positive definite); MFI's own error is `-1001` (invalid `uplo`, or short
!> `ab`/`b`).
pure subroutine mfi_dpbsv(ab, b, uplo, info)
    real(REAL64), intent(inout) :: ab(:,:)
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
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else if (kd < 0 .or. size(b,1) < n) then
        local_info = -1001
    else
        call f77_pbsv(local_uplo, n, kd, nrhs, ab, ldab, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pbsv:f77_pbsv]].
!> See also: [[mfi_pbsv]], [[f77_pbsv]].
!> Solves the positive definite banded system \( A X = B \). `ab` is the
!> band storage `(kd+1, n)` with `kd = size(ab,1)-1` and is overwritten
!> with the Cholesky factor.
!>
!> `info` follows the LAPACK convention (`> 0`: the leading minor is not
!> positive definite); MFI's own error is `-1001` (invalid `uplo`, or short
!> `ab`/`b`).
pure subroutine mfi_cpbsv(ab, b, uplo, info)
    complex(REAL32), intent(inout) :: ab(:,:)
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
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else if (kd < 0 .or. size(b,1) < n) then
        local_info = -1001
    else
        call f77_pbsv(local_uplo, n, kd, nrhs, ab, ldab, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pbsv:f77_pbsv]].
!> See also: [[mfi_pbsv]], [[f77_pbsv]].
!> Solves the positive definite banded system \( A X = B \). `ab` is the
!> band storage `(kd+1, n)` with `kd = size(ab,1)-1` and is overwritten
!> with the Cholesky factor.
!>
!> `info` follows the LAPACK convention (`> 0`: the leading minor is not
!> positive definite); MFI's own error is `-1001` (invalid `uplo`, or short
!> `ab`/`b`).
pure subroutine mfi_zpbsv(ab, b, uplo, info)
    complex(REAL64), intent(inout) :: ab(:,:)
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
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else if (kd < 0 .or. size(b,1) < n) then
        local_info = -1001
    else
        call f77_pbsv(local_uplo, n, kd, nrhs, ab, ldab, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbsv', local_info)
    end if
end subroutine
end module

