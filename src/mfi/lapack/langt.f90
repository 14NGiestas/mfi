module mfi_lapack_langt
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LANGT.
!> Supports s, d, c, z.
!> See also:
!> [[f77_langt:slangt]], [[f77_langt:dlangt]], [[f77_langt:clangt]], [[f77_langt:zlangt]].
interface mfi_langt
    module procedure :: mfi_slangt
    module procedure :: mfi_dlangt
    module procedure :: mfi_clangt
    module procedure :: mfi_zlangt
end interface

contains

!> Modern interface for [[f77_langt:f77_langt]].
!> See also: [[mfi_langt]], [[f77_langt]].
!> Computes a norm of a general tridiagonal matrix given by its `n`
!> diagonal elements `d`, and off-diagonals `dl` (subdiagonal, `n-1`)
!> and `du` (superdiagonal, `n-1`).
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm, `'M'` for the max-abs element.
!>
!> An invalid `norm` or short `dl`/`du` is reported through an `error stop`
!> with a message (the function cannot return an `info`).
pure function mfi_slangt(dl, d, du, norm) result(res)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: dl(:)
    real(REAL32), intent(in) :: d(:)
    real(REAL32), intent(in) :: du(:)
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
        error stop "mfi_slangt: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    if (n > 0 .and. (size(dl) < n-1 .or. size(du) < n-1)) then
        error stop "mfi_slangt: dl/du must have at least n-1 elements"
    end if
    res = f77_langt(local_norm, n, dl, d, du)
end function
!> Modern interface for [[f77_langt:f77_langt]].
!> See also: [[mfi_langt]], [[f77_langt]].
!> Computes a norm of a general tridiagonal matrix given by its `n`
!> diagonal elements `d`, and off-diagonals `dl` (subdiagonal, `n-1`)
!> and `du` (superdiagonal, `n-1`).
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm, `'M'` for the max-abs element.
!>
!> An invalid `norm` or short `dl`/`du` is reported through an `error stop`
!> with a message (the function cannot return an `info`).
pure function mfi_dlangt(dl, d, du, norm) result(res)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: dl(:)
    real(REAL64), intent(in) :: d(:)
    real(REAL64), intent(in) :: du(:)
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
        error stop "mfi_dlangt: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    if (n > 0 .and. (size(dl) < n-1 .or. size(du) < n-1)) then
        error stop "mfi_dlangt: dl/du must have at least n-1 elements"
    end if
    res = f77_langt(local_norm, n, dl, d, du)
end function
!> Modern interface for [[f77_langt:f77_langt]].
!> See also: [[mfi_langt]], [[f77_langt]].
!> Computes a norm of a general tridiagonal matrix given by its `n`
!> diagonal elements `d`, and off-diagonals `dl` (subdiagonal, `n-1`)
!> and `du` (superdiagonal, `n-1`).
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm, `'M'` for the max-abs element.
!>
!> An invalid `norm` or short `dl`/`du` is reported through an `error stop`
!> with a message (the function cannot return an `info`).
pure function mfi_clangt(dl, d, du, norm) result(res)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: dl(:)
    complex(REAL32), intent(in) :: d(:)
    complex(REAL32), intent(in) :: du(:)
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
        error stop "mfi_clangt: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    if (n > 0 .and. (size(dl) < n-1 .or. size(du) < n-1)) then
        error stop "mfi_clangt: dl/du must have at least n-1 elements"
    end if
    res = f77_langt(local_norm, n, dl, d, du)
end function
!> Modern interface for [[f77_langt:f77_langt]].
!> See also: [[mfi_langt]], [[f77_langt]].
!> Computes a norm of a general tridiagonal matrix given by its `n`
!> diagonal elements `d`, and off-diagonals `dl` (subdiagonal, `n-1`)
!> and `du` (superdiagonal, `n-1`).
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm, `'M'` for the max-abs element.
!>
!> An invalid `norm` or short `dl`/`du` is reported through an `error stop`
!> with a message (the function cannot return an `info`).
pure function mfi_zlangt(dl, d, du, norm) result(res)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: dl(:)
    complex(REAL64), intent(in) :: d(:)
    complex(REAL64), intent(in) :: du(:)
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
        error stop "mfi_zlangt: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    if (n > 0 .and. (size(dl) < n-1 .or. size(du) < n-1)) then
        error stop "mfi_zlangt: dl/du must have at least n-1 elements"
    end if
    res = f77_langt(local_norm, n, dl, d, du)
end function
end module

