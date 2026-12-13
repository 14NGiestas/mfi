module mfi_lapack_pptri
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for PPTRI.
!> Supports s, d, c, z.
!> See also:
!> [[f77_pptri:spptri]], [[f77_pptri:dpptri]], [[f77_pptri:cpptri]], [[f77_pptri:zpptri]].
interface mfi_pptri
    module procedure :: mfi_spptri
    module procedure :: mfi_dpptri
    module procedure :: mfi_cpptri
    module procedure :: mfi_zpptri
end interface

contains

!> Modern interface for [[f77_pptri:f77_pptri]].
!> See also: [[mfi_pptri]], [[f77_pptri]].
!> Computes the inverse of a positive definite matrix in packed storage
!> (`ap`, `n(n+1)/2` elements with `n` derived from it, as in LAPACK95),
!> using the Cholesky factorization from `?pptrf` (or `?ppsv`).
!>
!> `info` follows the LAPACK convention (`> 0`: the matrix is singular);
!> MFI's own error is `-1001` (invalid `uplo`).
pure subroutine mfi_spptri(ap, uplo, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: ap(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, apn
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
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_pptri(local_uplo, n, ap, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pptri', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pptri:f77_pptri]].
!> See also: [[mfi_pptri]], [[f77_pptri]].
!> Computes the inverse of a positive definite matrix in packed storage
!> (`ap`, `n(n+1)/2` elements with `n` derived from it, as in LAPACK95),
!> using the Cholesky factorization from `?pptrf` (or `?ppsv`).
!>
!> `info` follows the LAPACK convention (`> 0`: the matrix is singular);
!> MFI's own error is `-1001` (invalid `uplo`).
pure subroutine mfi_dpptri(ap, uplo, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: ap(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, apn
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
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_pptri(local_uplo, n, ap, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pptri', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pptri:f77_pptri]].
!> See also: [[mfi_pptri]], [[f77_pptri]].
!> Computes the inverse of a positive definite matrix in packed storage
!> (`ap`, `n(n+1)/2` elements with `n` derived from it, as in LAPACK95),
!> using the Cholesky factorization from `?pptrf` (or `?ppsv`).
!>
!> `info` follows the LAPACK convention (`> 0`: the matrix is singular);
!> MFI's own error is `-1001` (invalid `uplo`).
pure subroutine mfi_cpptri(ap, uplo, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: ap(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, apn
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
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_pptri(local_uplo, n, ap, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pptri', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pptri:f77_pptri]].
!> See also: [[mfi_pptri]], [[f77_pptri]].
!> Computes the inverse of a positive definite matrix in packed storage
!> (`ap`, `n(n+1)/2` elements with `n` derived from it, as in LAPACK95),
!> using the Cholesky factorization from `?pptrf` (or `?ppsv`).
!>
!> `info` follows the LAPACK convention (`> 0`: the matrix is singular);
!> MFI's own error is `-1001` (invalid `uplo`).
pure subroutine mfi_zpptri(ap, uplo, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: ap(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, apn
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
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_pptri(local_uplo, n, ap, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pptri', local_info)
    end if
end subroutine
end module

