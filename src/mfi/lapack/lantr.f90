module mfi_lapack_lantr
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LANTR.
!> Supports s, d, c, z.
!> See also:
!> [[f77_lantr:slantr]], [[f77_lantr:dlantr]], [[f77_lantr:clantr]], [[f77_lantr:zlantr]].
interface mfi_lantr
    module procedure :: mfi_slantr
    module procedure :: mfi_dlantr
    module procedure :: mfi_clantr
    module procedure :: mfi_zlantr
end interface

contains

!> Modern interface for [[f77_lantr:f77_lantr]].
!> See also: [[mfi_lantr]], [[f77_lantr]].
!> Computes a norm of a trapezoidal or triangular matrix `a`.
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm, `'M'` for the max-abs element.
!> `uplo` (default `'U'`) selects upper (`'U'`) or lower (`'L'`) triangle;
!> `diag` (default `'N'`) indicates non-unit (`'N'`) or unit (`'U'`) diagonal.
!>
!> Invalid arguments are reported through an `error stop` (the function
!> cannot return an `info`).
pure function mfi_slantr(a, uplo, diag, norm) result(res)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
    character, intent(in), optional :: norm
    character :: local_norm
    real(REAL32) :: res
    integer :: m, n, lda
    real(REAL32) :: work(max(1,max(size(a,1), size(a,2))))
    m = size(a,1)
    n = size(a,2)
    lda = max(1,m)
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    if (index('UuLl', local_uplo) == 0) then
        error stop "mfi_slantr: invalid uplo, expected 'U' or 'L'"
    end if
    if (index('NnUu', local_diag) == 0) then
        error stop "mfi_slantr: invalid diag, expected 'N' or 'U'"
    end if
    if (index('1OoIiFfEeMm', local_norm) == 0) then
        error stop "mfi_slantr: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    res = f77_lantr(local_norm, local_uplo, local_diag, m, n, a, lda, work)
end function
!> Modern interface for [[f77_lantr:f77_lantr]].
!> See also: [[mfi_lantr]], [[f77_lantr]].
!> Computes a norm of a trapezoidal or triangular matrix `a`.
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm, `'M'` for the max-abs element.
!> `uplo` (default `'U'`) selects upper (`'U'`) or lower (`'L'`) triangle;
!> `diag` (default `'N'`) indicates non-unit (`'N'`) or unit (`'U'`) diagonal.
!>
!> Invalid arguments are reported through an `error stop` (the function
!> cannot return an `info`).
pure function mfi_dlantr(a, uplo, diag, norm) result(res)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
    character, intent(in), optional :: norm
    character :: local_norm
    real(REAL64) :: res
    integer :: m, n, lda
    real(REAL64) :: work(max(1,max(size(a,1), size(a,2))))
    m = size(a,1)
    n = size(a,2)
    lda = max(1,m)
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    if (index('UuLl', local_uplo) == 0) then
        error stop "mfi_dlantr: invalid uplo, expected 'U' or 'L'"
    end if
    if (index('NnUu', local_diag) == 0) then
        error stop "mfi_dlantr: invalid diag, expected 'N' or 'U'"
    end if
    if (index('1OoIiFfEeMm', local_norm) == 0) then
        error stop "mfi_dlantr: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    res = f77_lantr(local_norm, local_uplo, local_diag, m, n, a, lda, work)
end function
!> Modern interface for [[f77_lantr:f77_lantr]].
!> See also: [[mfi_lantr]], [[f77_lantr]].
!> Computes a norm of a trapezoidal or triangular matrix `a`.
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm, `'M'` for the max-abs element.
!> `uplo` (default `'U'`) selects upper (`'U'`) or lower (`'L'`) triangle;
!> `diag` (default `'N'`) indicates non-unit (`'N'`) or unit (`'U'`) diagonal.
!>
!> Invalid arguments are reported through an `error stop` (the function
!> cannot return an `info`).
pure function mfi_clantr(a, uplo, diag, norm) result(res)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
    character, intent(in), optional :: norm
    character :: local_norm
    real(REAL32) :: res
    integer :: m, n, lda
    real(REAL32) :: work(max(1,max(size(a,1), size(a,2))))
    m = size(a,1)
    n = size(a,2)
    lda = max(1,m)
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    if (index('UuLl', local_uplo) == 0) then
        error stop "mfi_clantr: invalid uplo, expected 'U' or 'L'"
    end if
    if (index('NnUu', local_diag) == 0) then
        error stop "mfi_clantr: invalid diag, expected 'N' or 'U'"
    end if
    if (index('1OoIiFfEeMm', local_norm) == 0) then
        error stop "mfi_clantr: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    res = f77_lantr(local_norm, local_uplo, local_diag, m, n, a, lda, work)
end function
!> Modern interface for [[f77_lantr:f77_lantr]].
!> See also: [[mfi_lantr]], [[f77_lantr]].
!> Computes a norm of a trapezoidal or triangular matrix `a`.
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm, `'M'` for the max-abs element.
!> `uplo` (default `'U'`) selects upper (`'U'`) or lower (`'L'`) triangle;
!> `diag` (default `'N'`) indicates non-unit (`'N'`) or unit (`'U'`) diagonal.
!>
!> Invalid arguments are reported through an `error stop` (the function
!> cannot return an `info`).
pure function mfi_zlantr(a, uplo, diag, norm) result(res)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
    character, intent(in), optional :: norm
    character :: local_norm
    real(REAL64) :: res
    integer :: m, n, lda
    real(REAL64) :: work(max(1,max(size(a,1), size(a,2))))
    m = size(a,1)
    n = size(a,2)
    lda = max(1,m)
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    if (index('UuLl', local_uplo) == 0) then
        error stop "mfi_zlantr: invalid uplo, expected 'U' or 'L'"
    end if
    if (index('NnUu', local_diag) == 0) then
        error stop "mfi_zlantr: invalid diag, expected 'N' or 'U'"
    end if
    if (index('1OoIiFfEeMm', local_norm) == 0) then
        error stop "mfi_zlantr: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    res = f77_lantr(local_norm, local_uplo, local_diag, m, n, a, lda, work)
end function
end module

