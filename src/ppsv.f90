module mfi_lapack_ppsv
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for PPSV.
!> Supports s, d, c, z.
!> See also:
!> [[f77_ppsv:sppsv]], [[f77_ppsv:dppsv]], [[f77_ppsv:cppsv]], [[f77_ppsv:zppsv]].
interface mfi_ppsv
    module procedure :: mfi_sppsv
    module procedure :: mfi_dppsv
    module procedure :: mfi_cppsv
    module procedure :: mfi_zppsv
end interface

contains

!> Modern interface for [[f77_ppsv:f77_ppsv]].
!> See also: [[mfi_ppsv]], [[f77_ppsv]].
!> Solves the positive definite system \( A X = B \) with `A` in packed
!> storage (`ap`, `n(n+1)/2` elements).
!>
!> Like LAPACK95, `n` is derived from `ap` (the largest `n` with
!> `n(n+1)/2 <= size(ap)`), so `b` may have more than `n` rows.
!>
!> `ap` is overwritten with the Cholesky factor. `info` follows the LAPACK
!> convention (`> 0`: the leading minor is not positive definite); MFI's
!> own errors are `-1001` (invalid `uplo` or `b` with fewer than `n` rows).
pure subroutine mfi_sppsv(ap, b, uplo, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: ap(:)
    real(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, apn
    apn = size(ap)
    ! Largest n with n(n+1)/2 <= size(ap), corrected for rounding
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. size(b,1) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_ppsv(local_uplo, n, nrhs, ap, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ppsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ppsv:f77_ppsv]].
!> See also: [[mfi_ppsv]], [[f77_ppsv]].
!> Solves the positive definite system \( A X = B \) with `A` in packed
!> storage (`ap`, `n(n+1)/2` elements).
!>
!> Like LAPACK95, `n` is derived from `ap` (the largest `n` with
!> `n(n+1)/2 <= size(ap)`), so `b` may have more than `n` rows.
!>
!> `ap` is overwritten with the Cholesky factor. `info` follows the LAPACK
!> convention (`> 0`: the leading minor is not positive definite); MFI's
!> own errors are `-1001` (invalid `uplo` or `b` with fewer than `n` rows).
pure subroutine mfi_dppsv(ap, b, uplo, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: ap(:)
    real(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, apn
    apn = size(ap)
    ! Largest n with n(n+1)/2 <= size(ap), corrected for rounding
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. size(b,1) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_ppsv(local_uplo, n, nrhs, ap, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ppsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ppsv:f77_ppsv]].
!> See also: [[mfi_ppsv]], [[f77_ppsv]].
!> Solves the positive definite system \( A X = B \) with `A` in packed
!> storage (`ap`, `n(n+1)/2` elements).
!>
!> Like LAPACK95, `n` is derived from `ap` (the largest `n` with
!> `n(n+1)/2 <= size(ap)`), so `b` may have more than `n` rows.
!>
!> `ap` is overwritten with the Cholesky factor. `info` follows the LAPACK
!> convention (`> 0`: the leading minor is not positive definite); MFI's
!> own errors are `-1001` (invalid `uplo` or `b` with fewer than `n` rows).
pure subroutine mfi_cppsv(ap, b, uplo, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: ap(:)
    complex(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, apn
    apn = size(ap)
    ! Largest n with n(n+1)/2 <= size(ap), corrected for rounding
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. size(b,1) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_ppsv(local_uplo, n, nrhs, ap, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ppsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ppsv:f77_ppsv]].
!> See also: [[mfi_ppsv]], [[f77_ppsv]].
!> Solves the positive definite system \( A X = B \) with `A` in packed
!> storage (`ap`, `n(n+1)/2` elements).
!>
!> Like LAPACK95, `n` is derived from `ap` (the largest `n` with
!> `n(n+1)/2 <= size(ap)`), so `b` may have more than `n` rows.
!>
!> `ap` is overwritten with the Cholesky factor. `info` follows the LAPACK
!> convention (`> 0`: the leading minor is not positive definite); MFI's
!> own errors are `-1001` (invalid `uplo` or `b` with fewer than `n` rows).
pure subroutine mfi_zppsv(ap, b, uplo, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: ap(:)
    complex(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, apn
    apn = size(ap)
    ! Largest n with n(n+1)/2 <= size(ap), corrected for rounding
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. size(b,1) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_ppsv(local_uplo, n, nrhs, ap, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ppsv', local_info)
    end if
end subroutine
end module

