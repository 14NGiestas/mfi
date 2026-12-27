module mfi_lapack_langb
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LANGB.
!> Supports s, d, c, z.
!> See also:
!> [[f77_langb:slangb]], [[f77_langb:dlangb]], [[f77_langb:clangb]], [[f77_langb:zlangb]].
interface mfi_langb
    module procedure :: mfi_slangb
    module procedure :: mfi_dlangb
    module procedure :: mfi_clangb
    module procedure :: mfi_zlangb
end interface

contains

!> Modern interface for [[f77_langb:f77_langb]].
!> See also: [[mfi_langb]], [[f77_langb]].
!> Computes a norm of a general band matrix `ab`.
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm, `'M'` for the max-abs element.
!> `kl` and `ku` are the numbers of sub- and super-diagonals.
!>
!> Invalid arguments are reported through an `error stop` (the function
!> cannot return an `info`).
pure function mfi_slangb(ab, kl, ku, norm) result(res)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: ab(:,:)
    integer, intent(in) :: kl, ku
    character, intent(in), optional :: norm
    character :: local_norm
    real(REAL32) :: res
    integer :: n, ldab
    real(REAL32) :: work(max(1,size(ab,2)))
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    if (index('1OoIiFfEeMm', local_norm) == 0) then
        error stop "mfi_slangb: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    if (kl < 0) then
        error stop "mfi_slangb: invalid kl, expected >= 0"
    end if
    if (ku < 0) then
        error stop "mfi_slangb: invalid ku, expected >= 0"
    end if
    if (n == 0) then
        res = 0.0_REAL32
        return
    end if
    if (size(ab,1) < kl + ku + 1) then
        error stop "mfi_slangb: invalid ab leading dimension, expected >= kl+ku+1"
    end if
    res = f77_langb(local_norm, n, kl, ku, ab, ldab, work)
end function
!> Modern interface for [[f77_langb:f77_langb]].
!> See also: [[mfi_langb]], [[f77_langb]].
!> Computes a norm of a general band matrix `ab`.
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm, `'M'` for the max-abs element.
!> `kl` and `ku` are the numbers of sub- and super-diagonals.
!>
!> Invalid arguments are reported through an `error stop` (the function
!> cannot return an `info`).
pure function mfi_dlangb(ab, kl, ku, norm) result(res)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: ab(:,:)
    integer, intent(in) :: kl, ku
    character, intent(in), optional :: norm
    character :: local_norm
    real(REAL64) :: res
    integer :: n, ldab
    real(REAL64) :: work(max(1,size(ab,2)))
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    if (index('1OoIiFfEeMm', local_norm) == 0) then
        error stop "mfi_dlangb: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    if (kl < 0) then
        error stop "mfi_dlangb: invalid kl, expected >= 0"
    end if
    if (ku < 0) then
        error stop "mfi_dlangb: invalid ku, expected >= 0"
    end if
    if (n == 0) then
        res = 0.0_REAL64
        return
    end if
    if (size(ab,1) < kl + ku + 1) then
        error stop "mfi_dlangb: invalid ab leading dimension, expected >= kl+ku+1"
    end if
    res = f77_langb(local_norm, n, kl, ku, ab, ldab, work)
end function
!> Modern interface for [[f77_langb:f77_langb]].
!> See also: [[mfi_langb]], [[f77_langb]].
!> Computes a norm of a general band matrix `ab`.
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm, `'M'` for the max-abs element.
!> `kl` and `ku` are the numbers of sub- and super-diagonals.
!>
!> Invalid arguments are reported through an `error stop` (the function
!> cannot return an `info`).
pure function mfi_clangb(ab, kl, ku, norm) result(res)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: ab(:,:)
    integer, intent(in) :: kl, ku
    character, intent(in), optional :: norm
    character :: local_norm
    real(REAL32) :: res
    integer :: n, ldab
    real(REAL32) :: work(max(1,size(ab,2)))
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    if (index('1OoIiFfEeMm', local_norm) == 0) then
        error stop "mfi_clangb: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    if (kl < 0) then
        error stop "mfi_clangb: invalid kl, expected >= 0"
    end if
    if (ku < 0) then
        error stop "mfi_clangb: invalid ku, expected >= 0"
    end if
    if (n == 0) then
        res = 0.0_REAL32
        return
    end if
    if (size(ab,1) < kl + ku + 1) then
        error stop "mfi_clangb: invalid ab leading dimension, expected >= kl+ku+1"
    end if
    res = f77_langb(local_norm, n, kl, ku, ab, ldab, work)
end function
!> Modern interface for [[f77_langb:f77_langb]].
!> See also: [[mfi_langb]], [[f77_langb]].
!> Computes a norm of a general band matrix `ab`.
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm, `'M'` for the max-abs element.
!> `kl` and `ku` are the numbers of sub- and super-diagonals.
!>
!> Invalid arguments are reported through an `error stop` (the function
!> cannot return an `info`).
pure function mfi_zlangb(ab, kl, ku, norm) result(res)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: ab(:,:)
    integer, intent(in) :: kl, ku
    character, intent(in), optional :: norm
    character :: local_norm
    real(REAL64) :: res
    integer :: n, ldab
    real(REAL64) :: work(max(1,size(ab,2)))
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    if (index('1OoIiFfEeMm', local_norm) == 0) then
        error stop "mfi_zlangb: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    if (kl < 0) then
        error stop "mfi_zlangb: invalid kl, expected >= 0"
    end if
    if (ku < 0) then
        error stop "mfi_zlangb: invalid ku, expected >= 0"
    end if
    if (n == 0) then
        res = 0.0_REAL64
        return
    end if
    if (size(ab,1) < kl + ku + 1) then
        error stop "mfi_zlangb: invalid ab leading dimension, expected >= kl+ku+1"
    end if
    res = f77_langb(local_norm, n, kl, ku, ab, ldab, work)
end function
end module

