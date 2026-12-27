module mfi_lapack_lanhb
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LANHB.
!> Supports c, z.
!> See also:
!> [[f77_lanhb:clanhb]], [[f77_lanhb:zlanhb]].
interface mfi_lanhb
    module procedure :: mfi_clanhb
    module procedure :: mfi_zlanhb
end interface

contains

!> Modern interface for [[f77_lanhb:f77_lanhb]].
!> See also: [[mfi_lanhb]], [[f77_lanhb]].
!> Computes a norm of a symmetric (or Hermitian) band matrix `ab`.
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm, `'M'` for the max-abs element.
!> `uplo` (default `'U'`) selects upper (`'U'`) or lower (`'L'`) triangle;
!> `k` defaults to `max(0, size(ab,1) - 1)` (the number of
!> super-/sub-diagonals implied by the leading dimension).
!>
!> Invalid arguments are reported through an `error stop` (the function
!> cannot return an `info`).
pure function mfi_clanhb(ab, k, uplo, norm) result(res)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: ab(:,:)
    integer, intent(in), optional :: k
    integer :: local_k
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: norm
    character :: local_norm
    real(REAL32) :: res
    integer :: n, ldab, l_k
    real(REAL32) :: work(max(1,size(ab,2)))
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    l_k = max(0, ldab-1)
    if (present(k)) l_k = k
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    if (index('UuLl', local_uplo) == 0) then
        error stop "mfi_clanhb: invalid uplo, expected 'U' or 'L'"
    end if
    if (index('1OoIiFfEeMm', local_norm) == 0) then
        error stop "mfi_clanhb: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    if (l_k < 0) then
        error stop "mfi_clanhb: invalid k, expected >= 0"
    end if
    if (n == 0) then
        res = 0.0_REAL32
        return
    end if
    if (size(ab,1) < l_k + 1) then
        error stop "mfi_clanhb: invalid ab leading dimension, expected >= k+1"
    end if
    res = f77_lanhb(local_norm, local_uplo, n, l_k, ab, ldab, work)
end function
!> Modern interface for [[f77_lanhb:f77_lanhb]].
!> See also: [[mfi_lanhb]], [[f77_lanhb]].
!> Computes a norm of a symmetric (or Hermitian) band matrix `ab`.
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm, `'M'` for the max-abs element.
!> `uplo` (default `'U'`) selects upper (`'U'`) or lower (`'L'`) triangle;
!> `k` defaults to `max(0, size(ab,1) - 1)` (the number of
!> super-/sub-diagonals implied by the leading dimension).
!>
!> Invalid arguments are reported through an `error stop` (the function
!> cannot return an `info`).
pure function mfi_zlanhb(ab, k, uplo, norm) result(res)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: ab(:,:)
    integer, intent(in), optional :: k
    integer :: local_k
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: norm
    character :: local_norm
    real(REAL64) :: res
    integer :: n, ldab, l_k
    real(REAL64) :: work(max(1,size(ab,2)))
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    l_k = max(0, ldab-1)
    if (present(k)) l_k = k
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    if (index('UuLl', local_uplo) == 0) then
        error stop "mfi_zlanhb: invalid uplo, expected 'U' or 'L'"
    end if
    if (index('1OoIiFfEeMm', local_norm) == 0) then
        error stop "mfi_zlanhb: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    if (l_k < 0) then
        error stop "mfi_zlanhb: invalid k, expected >= 0"
    end if
    if (n == 0) then
        res = 0.0_REAL64
        return
    end if
    if (size(ab,1) < l_k + 1) then
        error stop "mfi_zlanhb: invalid ab leading dimension, expected >= k+1"
    end if
    res = f77_lanhb(local_norm, local_uplo, n, l_k, ab, ldab, work)
end function
end module

