module mfi_lapack_lansp
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LANSP.
!> Supports s, d, c, z.
!> See also:
!> [[f77_lansp:slansp]], [[f77_lansp:dlansp]], [[f77_lansp:clansp]], [[f77_lansp:zlansp]].
interface mfi_lansp
    module procedure :: mfi_slansp
    module procedure :: mfi_dlansp
    module procedure :: mfi_clansp
    module procedure :: mfi_zlansp
end interface

contains

!> Modern interface for [[f77_lansp:f77_lansp]].
!> See also: [[mfi_lansp]], [[f77_lansp]].
!> Computes a norm of a symmetric (or Hermitian) packed matrix `ap`.
!>
!> `ap` is a packed symmetric/Hermitian matrix (length >= `n*(n+1)/2`); `n` is
!> inferred from `size(ap)`. `uplo` (default `'U'`) selects the triangle.
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm, `'M'` for the max-abs element.
!>
!> Invalid arguments are reported through an `error stop` (the function
!> cannot return an `info`).
pure function mfi_slansp(ap, uplo, norm) result(res)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: ap(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: norm
    character :: local_norm
    real(REAL32) :: res
    integer :: n, apn
    real(REAL32) :: work(max(1,size(ap)))
    apn = size(ap)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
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
        error stop "mfi_slansp: invalid uplo, expected 'U' or 'L'"
    end if
    if (index('1OoIiFfEeMm', local_norm) == 0) then
        error stop "mfi_slansp: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    res = f77_lansp(local_norm, local_uplo, n, ap, work)
end function
!> Modern interface for [[f77_lansp:f77_lansp]].
!> See also: [[mfi_lansp]], [[f77_lansp]].
!> Computes a norm of a symmetric (or Hermitian) packed matrix `ap`.
!>
!> `ap` is a packed symmetric/Hermitian matrix (length >= `n*(n+1)/2`); `n` is
!> inferred from `size(ap)`. `uplo` (default `'U'`) selects the triangle.
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm, `'M'` for the max-abs element.
!>
!> Invalid arguments are reported through an `error stop` (the function
!> cannot return an `info`).
pure function mfi_dlansp(ap, uplo, norm) result(res)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: ap(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: norm
    character :: local_norm
    real(REAL64) :: res
    integer :: n, apn
    real(REAL64) :: work(max(1,size(ap)))
    apn = size(ap)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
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
        error stop "mfi_dlansp: invalid uplo, expected 'U' or 'L'"
    end if
    if (index('1OoIiFfEeMm', local_norm) == 0) then
        error stop "mfi_dlansp: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    res = f77_lansp(local_norm, local_uplo, n, ap, work)
end function
!> Modern interface for [[f77_lansp:f77_lansp]].
!> See also: [[mfi_lansp]], [[f77_lansp]].
!> Computes a norm of a symmetric (or Hermitian) packed matrix `ap`.
!>
!> `ap` is a packed symmetric/Hermitian matrix (length >= `n*(n+1)/2`); `n` is
!> inferred from `size(ap)`. `uplo` (default `'U'`) selects the triangle.
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm, `'M'` for the max-abs element.
!>
!> Invalid arguments are reported through an `error stop` (the function
!> cannot return an `info`).
pure function mfi_clansp(ap, uplo, norm) result(res)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: ap(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: norm
    character :: local_norm
    real(REAL32) :: res
    integer :: n, apn
    real(REAL32) :: work(max(1,size(ap)))
    apn = size(ap)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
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
        error stop "mfi_clansp: invalid uplo, expected 'U' or 'L'"
    end if
    if (index('1OoIiFfEeMm', local_norm) == 0) then
        error stop "mfi_clansp: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    res = f77_lansp(local_norm, local_uplo, n, ap, work)
end function
!> Modern interface for [[f77_lansp:f77_lansp]].
!> See also: [[mfi_lansp]], [[f77_lansp]].
!> Computes a norm of a symmetric (or Hermitian) packed matrix `ap`.
!>
!> `ap` is a packed symmetric/Hermitian matrix (length >= `n*(n+1)/2`); `n` is
!> inferred from `size(ap)`. `uplo` (default `'U'`) selects the triangle.
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm, `'M'` for the max-abs element.
!>
!> Invalid arguments are reported through an `error stop` (the function
!> cannot return an `info`).
pure function mfi_zlansp(ap, uplo, norm) result(res)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: ap(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: norm
    character :: local_norm
    real(REAL64) :: res
    integer :: n, apn
    real(REAL64) :: work(max(1,size(ap)))
    apn = size(ap)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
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
        error stop "mfi_zlansp: invalid uplo, expected 'U' or 'L'"
    end if
    if (index('1OoIiFfEeMm', local_norm) == 0) then
        error stop "mfi_zlansp: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    res = f77_lansp(local_norm, local_uplo, n, ap, work)
end function
end module

