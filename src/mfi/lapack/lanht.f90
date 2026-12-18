module mfi_lapack_lanht
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LANHT.
!> Supports c, z.
!> See also:
!> [[f77_lanht:clanht]], [[f77_lanht:zlanht]].
interface mfi_lanht
    module procedure :: mfi_clanht
    module procedure :: mfi_zlanht
end interface

contains

!> Modern interface for [[f77_lanht:f77_lanht]].
!> See also: [[mfi_lanht]], [[f77_lanht]].
!> Computes a norm of a symmetric/Hermitian tridiagonal matrix given by
!> its `n` diagonal elements `d` and `n-1` off-diagonal elements `e`
!> (for complex types `d` is real and `e` complex).
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm.
!>
!> An invalid `norm` or a short `e` is reported through an `error stop`
!> with a message (the function cannot return an `info`).
pure function mfi_clanht(d, e, norm) result(res)
    integer, parameter :: wp = REAL32
    real(wp), intent(in) :: d(:)
    complex(REAL32), intent(in) :: e(:)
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
        error stop "mfi_clanht: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    if (size(e) < n-1) then
        error stop "mfi_clanht: e must have at least n-1 elements"
    end if
    res = f77_lanht(local_norm, n, d, e)
end function
!> Modern interface for [[f77_lanht:f77_lanht]].
!> See also: [[mfi_lanht]], [[f77_lanht]].
!> Computes a norm of a symmetric/Hermitian tridiagonal matrix given by
!> its `n` diagonal elements `d` and `n-1` off-diagonal elements `e`
!> (for complex types `d` is real and `e` complex).
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm.
!>
!> An invalid `norm` or a short `e` is reported through an `error stop`
!> with a message (the function cannot return an `info`).
pure function mfi_zlanht(d, e, norm) result(res)
    integer, parameter :: wp = REAL64
    real(wp), intent(in) :: d(:)
    complex(REAL64), intent(in) :: e(:)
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
        error stop "mfi_zlanht: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    if (size(e) < n-1) then
        error stop "mfi_zlanht: e must have at least n-1 elements"
    end if
    res = f77_lanht(local_norm, n, d, e)
end function
end module

