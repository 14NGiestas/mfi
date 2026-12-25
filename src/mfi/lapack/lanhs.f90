module mfi_lapack_lanhs
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LANHS.
!> Supports s, d, c, z.
!> See also:
!> [[f77_lanhs:slanhs]], [[f77_lanhs:dlanhs]], [[f77_lanhs:clanhs]], [[f77_lanhs:zlanhs]].
interface mfi_lanhs
    module procedure :: mfi_slanhs
    module procedure :: mfi_dlanhs
    module procedure :: mfi_clanhs
    module procedure :: mfi_zlanhs
end interface

contains

!> Modern interface for [[f77_lanhs:f77_lanhs]].
!> See also: [[mfi_lanhs]], [[f77_lanhs]].
!> Computes a norm of an upper Hessenberg matrix `a`.
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm, `'M'` for the max-abs element.
!>
!> An invalid `norm` is reported through an `error stop` with a message
!> (the function cannot return an `info`).
pure function mfi_slanhs(a, norm) result(res)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: a(:,:)
    character, intent(in), optional :: norm
    character :: local_norm
    real(REAL32) :: res
    integer :: n, lda
    real(REAL32) :: work(max(1,size(a,2)))
    n = size(a,2)
    lda = max(1,size(a,1))
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    if (index('1OoIiFfEeMm', local_norm) == 0) then
        error stop "mfi_slanhs: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    res = f77_lanhs(local_norm, n, a, lda, work)
end function
!> Modern interface for [[f77_lanhs:f77_lanhs]].
!> See also: [[mfi_lanhs]], [[f77_lanhs]].
!> Computes a norm of an upper Hessenberg matrix `a`.
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm, `'M'` for the max-abs element.
!>
!> An invalid `norm` is reported through an `error stop` with a message
!> (the function cannot return an `info`).
pure function mfi_dlanhs(a, norm) result(res)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: a(:,:)
    character, intent(in), optional :: norm
    character :: local_norm
    real(REAL64) :: res
    integer :: n, lda
    real(REAL64) :: work(max(1,size(a,2)))
    n = size(a,2)
    lda = max(1,size(a,1))
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    if (index('1OoIiFfEeMm', local_norm) == 0) then
        error stop "mfi_dlanhs: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    res = f77_lanhs(local_norm, n, a, lda, work)
end function
!> Modern interface for [[f77_lanhs:f77_lanhs]].
!> See also: [[mfi_lanhs]], [[f77_lanhs]].
!> Computes a norm of an upper Hessenberg matrix `a`.
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm, `'M'` for the max-abs element.
!>
!> An invalid `norm` is reported through an `error stop` with a message
!> (the function cannot return an `info`).
pure function mfi_clanhs(a, norm) result(res)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: a(:,:)
    character, intent(in), optional :: norm
    character :: local_norm
    real(REAL32) :: res
    integer :: n, lda
    real(REAL32) :: work(max(1,size(a,2)))
    n = size(a,2)
    lda = max(1,size(a,1))
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    if (index('1OoIiFfEeMm', local_norm) == 0) then
        error stop "mfi_clanhs: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    res = f77_lanhs(local_norm, n, a, lda, work)
end function
!> Modern interface for [[f77_lanhs:f77_lanhs]].
!> See also: [[mfi_lanhs]], [[f77_lanhs]].
!> Computes a norm of an upper Hessenberg matrix `a`.
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm, `'M'` for the max-abs element.
!>
!> An invalid `norm` is reported through an `error stop` with a message
!> (the function cannot return an `info`).
pure function mfi_zlanhs(a, norm) result(res)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: a(:,:)
    character, intent(in), optional :: norm
    character :: local_norm
    real(REAL64) :: res
    integer :: n, lda
    real(REAL64) :: work(max(1,size(a,2)))
    n = size(a,2)
    lda = max(1,size(a,1))
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    if (index('1OoIiFfEeMm', local_norm) == 0) then
        error stop "mfi_zlanhs: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    res = f77_lanhs(local_norm, n, a, lda, work)
end function
end module

