module mfi_lapack_lange
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LANGE.
!> Supports s, d, c, z.
!> See also:
!> [[f77_lange:slange]], [[f77_lange:dlange]], [[f77_lange:clange]], [[f77_lange:zlange]].
interface mfi_lange
    module procedure :: mfi_slange
    module procedure :: mfi_dlange
    module procedure :: mfi_clange
    module procedure :: mfi_zlange
end interface

contains

!> Modern interface for [[f77_lange:f77_lange]].
!> See also: [[mfi_lange]], [[f77_lange]].
!> Computes a norm of a general matrix `a`.
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm, `'M'` for the max-abs element.
!>
!> Invalid arguments are reported through an `error stop` (the function
!> cannot return an `info`).
pure function mfi_slange(a, norm) result(res)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: a(:,:)
    character, intent(in), optional :: norm
    character :: local_norm
    real(REAL32) :: res
    integer :: m, n, lda
    real(REAL32) :: work(max(1,size(a,1)))
    m = size(a,1)
    n = size(a,2)
    lda = max(1,m)
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    if (index('1OoIiFfEeMm', local_norm) == 0) then
        error stop "mfi_slange: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    res = f77_lange(local_norm, m, n, a, lda, work)
end function
!> Modern interface for [[f77_lange:f77_lange]].
!> See also: [[mfi_lange]], [[f77_lange]].
!> Computes a norm of a general matrix `a`.
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm, `'M'` for the max-abs element.
!>
!> Invalid arguments are reported through an `error stop` (the function
!> cannot return an `info`).
pure function mfi_dlange(a, norm) result(res)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: a(:,:)
    character, intent(in), optional :: norm
    character :: local_norm
    real(REAL64) :: res
    integer :: m, n, lda
    real(REAL64) :: work(max(1,size(a,1)))
    m = size(a,1)
    n = size(a,2)
    lda = max(1,m)
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    if (index('1OoIiFfEeMm', local_norm) == 0) then
        error stop "mfi_dlange: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    res = f77_lange(local_norm, m, n, a, lda, work)
end function
!> Modern interface for [[f77_lange:f77_lange]].
!> See also: [[mfi_lange]], [[f77_lange]].
!> Computes a norm of a general matrix `a`.
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm, `'M'` for the max-abs element.
!>
!> Invalid arguments are reported through an `error stop` (the function
!> cannot return an `info`).
pure function mfi_clange(a, norm) result(res)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: a(:,:)
    character, intent(in), optional :: norm
    character :: local_norm
    real(REAL32) :: res
    integer :: m, n, lda
    real(REAL32) :: work(max(1,size(a,1)))
    m = size(a,1)
    n = size(a,2)
    lda = max(1,m)
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    if (index('1OoIiFfEeMm', local_norm) == 0) then
        error stop "mfi_clange: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    res = f77_lange(local_norm, m, n, a, lda, work)
end function
!> Modern interface for [[f77_lange:f77_lange]].
!> See also: [[mfi_lange]], [[f77_lange]].
!> Computes a norm of a general matrix `a`.
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm, `'M'` for the max-abs element.
!>
!> Invalid arguments are reported through an `error stop` (the function
!> cannot return an `info`).
pure function mfi_zlange(a, norm) result(res)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: a(:,:)
    character, intent(in), optional :: norm
    character :: local_norm
    real(REAL64) :: res
    integer :: m, n, lda
    real(REAL64) :: work(max(1,size(a,1)))
    m = size(a,1)
    n = size(a,2)
    lda = max(1,m)
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    if (index('1OoIiFfEeMm', local_norm) == 0) then
        error stop "mfi_zlange: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    res = f77_lange(local_norm, m, n, a, lda, work)
end function
end module

