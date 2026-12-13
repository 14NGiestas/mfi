module mfi_lapack_pptrf
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for PPTRF.
!> Supports s, d, c, z.
!> See also:
!> [[f77_pptrf:spptrf]], [[f77_pptrf:dpptrf]], [[f77_pptrf:cpptrf]], [[f77_pptrf:zpptrf]].
interface mfi_pptrf
    module procedure :: mfi_spptrf
    module procedure :: mfi_dpptrf
    module procedure :: mfi_cpptrf
    module procedure :: mfi_zpptrf
end interface

contains

!> Modern interface for [[f77_pptrf:f77_pptrf]].
!> See also: [[mfi_pptrf]], [[f77_pptrf]].
!> Computes the Cholesky factorization \( A = U^H U \) (`uplo='U'`, the
!> default) or \( A = L L^H \) (`uplo='L'`) of a positive definite matrix
!> in packed storage (`ap`, `n(n+1)/2` elements; `n` is derived from it, as
!> in LAPACK95).
!>
!> `info` follows the LAPACK convention (`> 0`: the leading minor of that
!> order is not positive definite); MFI's own error is `-1001` (invalid
!> `uplo`).
pure subroutine mfi_spptrf(ap, uplo, info)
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
        call f77_pptrf(local_uplo, n, ap, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pptrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pptrf:f77_pptrf]].
!> See also: [[mfi_pptrf]], [[f77_pptrf]].
!> Computes the Cholesky factorization \( A = U^H U \) (`uplo='U'`, the
!> default) or \( A = L L^H \) (`uplo='L'`) of a positive definite matrix
!> in packed storage (`ap`, `n(n+1)/2` elements; `n` is derived from it, as
!> in LAPACK95).
!>
!> `info` follows the LAPACK convention (`> 0`: the leading minor of that
!> order is not positive definite); MFI's own error is `-1001` (invalid
!> `uplo`).
pure subroutine mfi_dpptrf(ap, uplo, info)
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
        call f77_pptrf(local_uplo, n, ap, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pptrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pptrf:f77_pptrf]].
!> See also: [[mfi_pptrf]], [[f77_pptrf]].
!> Computes the Cholesky factorization \( A = U^H U \) (`uplo='U'`, the
!> default) or \( A = L L^H \) (`uplo='L'`) of a positive definite matrix
!> in packed storage (`ap`, `n(n+1)/2` elements; `n` is derived from it, as
!> in LAPACK95).
!>
!> `info` follows the LAPACK convention (`> 0`: the leading minor of that
!> order is not positive definite); MFI's own error is `-1001` (invalid
!> `uplo`).
pure subroutine mfi_cpptrf(ap, uplo, info)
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
        call f77_pptrf(local_uplo, n, ap, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pptrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pptrf:f77_pptrf]].
!> See also: [[mfi_pptrf]], [[f77_pptrf]].
!> Computes the Cholesky factorization \( A = U^H U \) (`uplo='U'`, the
!> default) or \( A = L L^H \) (`uplo='L'`) of a positive definite matrix
!> in packed storage (`ap`, `n(n+1)/2` elements; `n` is derived from it, as
!> in LAPACK95).
!>
!> `info` follows the LAPACK convention (`> 0`: the leading minor of that
!> order is not positive definite); MFI's own error is `-1001` (invalid
!> `uplo`).
pure subroutine mfi_zpptrf(ap, uplo, info)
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
        call f77_pptrf(local_uplo, n, ap, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pptrf', local_info)
    end if
end subroutine
end module

