module mfi_lapack_lanhe
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LANHE.
!> Supports c, z.
!> See also:
!> [[f77_lanhe:clanhe]], [[f77_lanhe:zlanhe]].
interface mfi_lanhe
    module procedure :: mfi_clanhe
    module procedure :: mfi_zlanhe
end interface

contains

!> Modern interface for [[f77_lanhe:f77_lanhe]].
!> See also: [[mfi_lanhe]], [[f77_lanhe]].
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
pure function mfi_clanhe(a, uplo, norm) result(res)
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
        error stop "mfi_clanhe: invalid uplo, expected 'U' or 'L'"
    end if
    if (index('1OoIiFfEeMm', local_norm) == 0) then
        error stop "mfi_clanhe: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    res = f77_lanhe(local_norm, local_uplo, n, a, lda, work)
end function
!> Modern interface for [[f77_lanhe:f77_lanhe]].
!> See also: [[mfi_lanhe]], [[f77_lanhe]].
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
pure function mfi_zlanhe(a, uplo, norm) result(res)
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
        error stop "mfi_zlanhe: invalid uplo, expected 'U' or 'L'"
    end if
    if (index('1OoIiFfEeMm', local_norm) == 0) then
        error stop "mfi_zlanhe: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    res = f77_lanhe(local_norm, local_uplo, n, a, lda, work)
end function
end module

