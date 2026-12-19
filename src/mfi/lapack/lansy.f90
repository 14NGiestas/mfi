module mfi_lapack_lansy
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LANSY.
!> Supports s, d, c, z.
!> See also:
!> [[f77_lansy:slansy]], [[f77_lansy:dlansy]], [[f77_lansy:clansy]], [[f77_lansy:zlansy]].
interface mfi_lansy
    module procedure :: mfi_slansy
    module procedure :: mfi_dlansy
    module procedure :: mfi_clansy
    module procedure :: mfi_zlansy
end interface

contains

!> Modern interface for [[f77_lansy:f77_lansy]].
!> See also: [[mfi_lansy]], [[f77_lansy]].
!> Computes a norm of a symmetric (or Hermitian) matrix stored in the
!> triangle selected by `uplo`.
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm and `'M'` for the maximum absolute value.
!>
!> `uplo` is `'U'` by default. MFI's own error is reported through an
!> `error stop` (the function cannot return an `info`) for an invalid
!> `norm`/`uplo`.
pure function mfi_slansy(a, uplo, norm) result(res)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: norm
    character :: local_norm
    real(REAL32) :: res
    integer :: n, lda
    real(REAL32) :: work(max(1,size(a,2)))
    n = size(a,2)
    lda = max(1,size(a,1))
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
        error stop "mfi_slansy: invalid uplo, expected 'U' or 'L'"
    end if
    if (index('1OoIiFfEeMm', local_norm) == 0) then
        error stop "mfi_slansy: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    res = f77_lansy(local_norm, local_uplo, n, a, lda, work)
end function
!> Modern interface for [[f77_lansy:f77_lansy]].
!> See also: [[mfi_lansy]], [[f77_lansy]].
!> Computes a norm of a symmetric (or Hermitian) matrix stored in the
!> triangle selected by `uplo`.
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm and `'M'` for the maximum absolute value.
!>
!> `uplo` is `'U'` by default. MFI's own error is reported through an
!> `error stop` (the function cannot return an `info`) for an invalid
!> `norm`/`uplo`.
pure function mfi_dlansy(a, uplo, norm) result(res)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: norm
    character :: local_norm
    real(REAL64) :: res
    integer :: n, lda
    real(REAL64) :: work(max(1,size(a,2)))
    n = size(a,2)
    lda = max(1,size(a,1))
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
        error stop "mfi_dlansy: invalid uplo, expected 'U' or 'L'"
    end if
    if (index('1OoIiFfEeMm', local_norm) == 0) then
        error stop "mfi_dlansy: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    res = f77_lansy(local_norm, local_uplo, n, a, lda, work)
end function
!> Modern interface for [[f77_lansy:f77_lansy]].
!> See also: [[mfi_lansy]], [[f77_lansy]].
!> Computes a norm of a symmetric (or Hermitian) matrix stored in the
!> triangle selected by `uplo`.
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm and `'M'` for the maximum absolute value.
!>
!> `uplo` is `'U'` by default. MFI's own error is reported through an
!> `error stop` (the function cannot return an `info`) for an invalid
!> `norm`/`uplo`.
pure function mfi_clansy(a, uplo, norm) result(res)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: norm
    character :: local_norm
    real(REAL32) :: res
    integer :: n, lda
    real(REAL32) :: work(max(1,size(a,2)))
    n = size(a,2)
    lda = max(1,size(a,1))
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
        error stop "mfi_clansy: invalid uplo, expected 'U' or 'L'"
    end if
    if (index('1OoIiFfEeMm', local_norm) == 0) then
        error stop "mfi_clansy: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    res = f77_lansy(local_norm, local_uplo, n, a, lda, work)
end function
!> Modern interface for [[f77_lansy:f77_lansy]].
!> See also: [[mfi_lansy]], [[f77_lansy]].
!> Computes a norm of a symmetric (or Hermitian) matrix stored in the
!> triangle selected by `uplo`.
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm and `'M'` for the maximum absolute value.
!>
!> `uplo` is `'U'` by default. MFI's own error is reported through an
!> `error stop` (the function cannot return an `info`) for an invalid
!> `norm`/`uplo`.
pure function mfi_zlansy(a, uplo, norm) result(res)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: norm
    character :: local_norm
    real(REAL64) :: res
    integer :: n, lda
    real(REAL64) :: work(max(1,size(a,2)))
    n = size(a,2)
    lda = max(1,size(a,1))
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
        error stop "mfi_zlansy: invalid uplo, expected 'U' or 'L'"
    end if
    if (index('1OoIiFfEeMm', local_norm) == 0) then
        error stop "mfi_zlansy: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    res = f77_lansy(local_norm, local_uplo, n, a, lda, work)
end function
end module

