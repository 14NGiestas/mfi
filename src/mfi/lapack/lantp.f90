module mfi_lapack_lantp
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LANTP.
!> Supports s, d, c, z.
!> See also:
!> [[f77_lantp:slantp]], [[f77_lantp:dlantp]], [[f77_lantp:clantp]], [[f77_lantp:zlantp]].
interface mfi_lantp
    module procedure :: mfi_slantp
    module procedure :: mfi_dlantp
    module procedure :: mfi_clantp
    module procedure :: mfi_zlantp
end interface

contains

!> Modern interface for [[f77_lantp:f77_lantp]].
!> See also: [[mfi_lantp]], [[f77_lantp]].
!> Computes a norm of a triangular matrix stored in packed format.
!>
!> `ap` is a packed triangular matrix (length >= `n*(n+1)/2`); `n` is
!> inferred from `size(ap)`. `uplo` (default `'U'`) selects the triangle
!> and `diag` (default `'N'`) indicates a non-unit (`'N'`) or unit (`'U'`)
!> diagonal.
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm, `'M'` for the max-abs element.
!>
!> Invalid arguments are reported through an `error stop` (the function
!> cannot return an `info`).
pure function mfi_slantp(ap, uplo, diag, norm) result(res)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: ap(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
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
        error stop "mfi_slantp: invalid uplo, expected 'U' or 'L'"
    end if
    if (index('NnUu', local_diag) == 0) then
        error stop "mfi_slantp: invalid diag, expected 'N' or 'U'"
    end if
    if (index('1OoIiFfEeMm', local_norm) == 0) then
        error stop "mfi_slantp: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    res = f77_lantp(local_norm, local_uplo, local_diag, n, ap, work)
end function
!> Modern interface for [[f77_lantp:f77_lantp]].
!> See also: [[mfi_lantp]], [[f77_lantp]].
!> Computes a norm of a triangular matrix stored in packed format.
!>
!> `ap` is a packed triangular matrix (length >= `n*(n+1)/2`); `n` is
!> inferred from `size(ap)`. `uplo` (default `'U'`) selects the triangle
!> and `diag` (default `'N'`) indicates a non-unit (`'N'`) or unit (`'U'`)
!> diagonal.
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm, `'M'` for the max-abs element.
!>
!> Invalid arguments are reported through an `error stop` (the function
!> cannot return an `info`).
pure function mfi_dlantp(ap, uplo, diag, norm) result(res)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: ap(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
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
        error stop "mfi_dlantp: invalid uplo, expected 'U' or 'L'"
    end if
    if (index('NnUu', local_diag) == 0) then
        error stop "mfi_dlantp: invalid diag, expected 'N' or 'U'"
    end if
    if (index('1OoIiFfEeMm', local_norm) == 0) then
        error stop "mfi_dlantp: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    res = f77_lantp(local_norm, local_uplo, local_diag, n, ap, work)
end function
!> Modern interface for [[f77_lantp:f77_lantp]].
!> See also: [[mfi_lantp]], [[f77_lantp]].
!> Computes a norm of a triangular matrix stored in packed format.
!>
!> `ap` is a packed triangular matrix (length >= `n*(n+1)/2`); `n` is
!> inferred from `size(ap)`. `uplo` (default `'U'`) selects the triangle
!> and `diag` (default `'N'`) indicates a non-unit (`'N'`) or unit (`'U'`)
!> diagonal.
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm, `'M'` for the max-abs element.
!>
!> Invalid arguments are reported through an `error stop` (the function
!> cannot return an `info`).
pure function mfi_clantp(ap, uplo, diag, norm) result(res)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: ap(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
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
        error stop "mfi_clantp: invalid uplo, expected 'U' or 'L'"
    end if
    if (index('NnUu', local_diag) == 0) then
        error stop "mfi_clantp: invalid diag, expected 'N' or 'U'"
    end if
    if (index('1OoIiFfEeMm', local_norm) == 0) then
        error stop "mfi_clantp: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    res = f77_lantp(local_norm, local_uplo, local_diag, n, ap, work)
end function
!> Modern interface for [[f77_lantp:f77_lantp]].
!> See also: [[mfi_lantp]], [[f77_lantp]].
!> Computes a norm of a triangular matrix stored in packed format.
!>
!> `ap` is a packed triangular matrix (length >= `n*(n+1)/2`); `n` is
!> inferred from `size(ap)`. `uplo` (default `'U'`) selects the triangle
!> and `diag` (default `'N'`) indicates a non-unit (`'N'`) or unit (`'U'`)
!> diagonal.
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm, `'M'` for the max-abs element.
!>
!> Invalid arguments are reported through an `error stop` (the function
!> cannot return an `info`).
pure function mfi_zlantp(ap, uplo, diag, norm) result(res)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: ap(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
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
        error stop "mfi_zlantp: invalid uplo, expected 'U' or 'L'"
    end if
    if (index('NnUu', local_diag) == 0) then
        error stop "mfi_zlantp: invalid diag, expected 'N' or 'U'"
    end if
    if (index('1OoIiFfEeMm', local_norm) == 0) then
        error stop "mfi_zlantp: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    res = f77_lantp(local_norm, local_uplo, local_diag, n, ap, work)
end function
end module

