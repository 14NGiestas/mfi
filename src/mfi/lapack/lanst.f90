module mfi_lapack_lanst
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LANST.
!> Supports s, d.
!> See also:
!> [[f77_lanst:slanst]], [[f77_lanst:dlanst]].
interface mfi_lanst
    module procedure :: mfi_slanst
    module procedure :: mfi_dlanst
end interface

contains

!> Modern interface for [[f77_lanst:f77_lanst]].
!> See also: [[mfi_lanst]], [[f77_lanst]].
!> Computes a norm of a symmetric/Hermitian tridiagonal matrix with diagonal `d`
!> and off-diagonal `e` (for complex types `d` is real and `e` is complex).
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm, `'M'` for the max-abs element.
!>
!> Invalid arguments are reported through an `error stop` (the function
!> cannot return an `info`).
pure function mfi_slanst(d, e, norm) result(res)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: d(:)
    real(REAL32), intent(in) :: e(:)
    character, intent(in), optional :: norm
    character :: local_norm
    real(REAL32) :: res
    integer :: n
    n = size(d)
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    if (index('1OoIiFfEeMm', local_norm) == 0) then
        error stop "mfi_slanst: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    if (n > 1 .and. size(e) < n-1) then
        error stop "mfi_slanst: invalid e size, expected >= n-1"
    end if
    res = f77_lanst(local_norm, n, d, e)
end function
!> Modern interface for [[f77_lanst:f77_lanst]].
!> See also: [[mfi_lanst]], [[f77_lanst]].
!> Computes a norm of a symmetric/Hermitian tridiagonal matrix with diagonal `d`
!> and off-diagonal `e` (for complex types `d` is real and `e` is complex).
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm, `'M'` for the max-abs element.
!>
!> Invalid arguments are reported through an `error stop` (the function
!> cannot return an `info`).
pure function mfi_dlanst(d, e, norm) result(res)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: d(:)
    real(REAL64), intent(in) :: e(:)
    character, intent(in), optional :: norm
    character :: local_norm
    real(REAL64) :: res
    integer :: n
    n = size(d)
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    if (index('1OoIiFfEeMm', local_norm) == 0) then
        error stop "mfi_dlanst: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    if (n > 1 .and. size(e) < n-1) then
        error stop "mfi_dlanst: invalid e size, expected >= n-1"
    end if
    res = f77_lanst(local_norm, n, d, e)
end function
end module

