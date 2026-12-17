module mfi_lapack_pbstf
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for PBSTF.
!> Supports s, d, c, z.
!> See also:
!> [[f77_pbstf:spbstf]], [[f77_pbstf:dpbstf]], [[f77_pbstf:cpbstf]], [[f77_pbstf:zpbstf]].
interface mfi_pbstf
    module procedure :: mfi_spbstf
    module procedure :: mfi_dpbstf
    module procedure :: mfi_cpbstf
    module procedure :: mfi_zpbstf
end interface

contains

!> Modern interface for [[f77_pbstf:f77_pbstf]].
!> See also: [[mfi_pbstf]], [[f77_pbstf]].
!> Computes a split Cholesky factorization \( S^T S = A \) (or \( S^H S \)
!> for Hermitian types) of a positive definite band matrix stored in the
!> band storage `(kd+1, n)`, with `kd = size(ab,1)-1`. The factor `S` is
!> returned in `ab` and is the input expected by [[mfi_bgst]].
!>
!> `uplo` selects the stored triangle (`'U'` by default). `info` follows
!> the LAPACK convention (`> 0`: the matrix is not positive definite);
!> MFI's own error is `-1001` (invalid `uplo`/`kd` or short `ab`).
pure subroutine mfi_spbstf(ab, uplo, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: ab(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, ldab
    n = size(ab,2)
    kd = size(ab,1) - 1
    ldab = max(1,size(ab,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. kd < 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_pbstf(local_uplo, n, kd, ab, ldab, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbstf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pbstf:f77_pbstf]].
!> See also: [[mfi_pbstf]], [[f77_pbstf]].
!> Computes a split Cholesky factorization \( S^T S = A \) (or \( S^H S \)
!> for Hermitian types) of a positive definite band matrix stored in the
!> band storage `(kd+1, n)`, with `kd = size(ab,1)-1`. The factor `S` is
!> returned in `ab` and is the input expected by [[mfi_bgst]].
!>
!> `uplo` selects the stored triangle (`'U'` by default). `info` follows
!> the LAPACK convention (`> 0`: the matrix is not positive definite);
!> MFI's own error is `-1001` (invalid `uplo`/`kd` or short `ab`).
pure subroutine mfi_dpbstf(ab, uplo, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: ab(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, ldab
    n = size(ab,2)
    kd = size(ab,1) - 1
    ldab = max(1,size(ab,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. kd < 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_pbstf(local_uplo, n, kd, ab, ldab, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbstf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pbstf:f77_pbstf]].
!> See also: [[mfi_pbstf]], [[f77_pbstf]].
!> Computes a split Cholesky factorization \( S^T S = A \) (or \( S^H S \)
!> for Hermitian types) of a positive definite band matrix stored in the
!> band storage `(kd+1, n)`, with `kd = size(ab,1)-1`. The factor `S` is
!> returned in `ab` and is the input expected by [[mfi_bgst]].
!>
!> `uplo` selects the stored triangle (`'U'` by default). `info` follows
!> the LAPACK convention (`> 0`: the matrix is not positive definite);
!> MFI's own error is `-1001` (invalid `uplo`/`kd` or short `ab`).
pure subroutine mfi_cpbstf(ab, uplo, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: ab(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, ldab
    n = size(ab,2)
    kd = size(ab,1) - 1
    ldab = max(1,size(ab,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. kd < 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_pbstf(local_uplo, n, kd, ab, ldab, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbstf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pbstf:f77_pbstf]].
!> See also: [[mfi_pbstf]], [[f77_pbstf]].
!> Computes a split Cholesky factorization \( S^T S = A \) (or \( S^H S \)
!> for Hermitian types) of a positive definite band matrix stored in the
!> band storage `(kd+1, n)`, with `kd = size(ab,1)-1`. The factor `S` is
!> returned in `ab` and is the input expected by [[mfi_bgst]].
!>
!> `uplo` selects the stored triangle (`'U'` by default). `info` follows
!> the LAPACK convention (`> 0`: the matrix is not positive definite);
!> MFI's own error is `-1001` (invalid `uplo`/`kd` or short `ab`).
pure subroutine mfi_zpbstf(ab, uplo, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: ab(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, ldab
    n = size(ab,2)
    kd = size(ab,1) - 1
    ldab = max(1,size(ab,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. kd < 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_pbstf(local_uplo, n, kd, ab, ldab, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbstf', local_info)
    end if
end subroutine
end module

