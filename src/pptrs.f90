module mfi_lapack_pptrs
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for PPTRS.
!> Supports s, d, c, z.
!> See also:
!> [[f77_pptrs:spptrs]], [[f77_pptrs:dpptrs]], [[f77_pptrs:cpptrs]], [[f77_pptrs:zpptrs]].
interface mfi_pptrs
    module procedure :: mfi_spptrs
    module procedure :: mfi_dpptrs
    module procedure :: mfi_cpptrs
    module procedure :: mfi_zpptrs
end interface

contains

!> Modern interface for [[f77_pptrs:f77_pptrs]].
!> See also: [[mfi_pptrs]], [[f77_pptrs]].
!> Solves the positive definite system \( A X = B \) in packed storage
!> using the Cholesky factors from `?pptrf` (or [[mfi_ppsv]]).
!>
!> `n` is derived from `ap` (the largest `n` with `n(n+1)/2 <= size(ap)`;
!> extra elements are ignored and `b` may have more than `n` rows). `ap` is
!> not modified and `b` is overwritten with the solution.
!>
!> `info` follows the LAPACK convention (negative: invalid argument;
!> ?pptrs does not flag singular factors, which yield non-finite results);
!> MFI's own error is `-1001` (invalid `uplo` or short `b`).
pure subroutine mfi_spptrs(ap, b, uplo, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: ap(:)
    real(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, apn
    apn = size(ap)
    ! Largest n with n(n+1)/2 <= size(ap)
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
        call f77_pptrs(local_uplo, n, nrhs, ap, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pptrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pptrs:f77_pptrs]].
!> See also: [[mfi_pptrs]], [[f77_pptrs]].
!> Solves the positive definite system \( A X = B \) in packed storage
!> using the Cholesky factors from `?pptrf` (or [[mfi_ppsv]]).
!>
!> `n` is derived from `ap` (the largest `n` with `n(n+1)/2 <= size(ap)`;
!> extra elements are ignored and `b` may have more than `n` rows). `ap` is
!> not modified and `b` is overwritten with the solution.
!>
!> `info` follows the LAPACK convention (negative: invalid argument;
!> ?pptrs does not flag singular factors, which yield non-finite results);
!> MFI's own error is `-1001` (invalid `uplo` or short `b`).
pure subroutine mfi_dpptrs(ap, b, uplo, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: ap(:)
    real(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, apn
    apn = size(ap)
    ! Largest n with n(n+1)/2 <= size(ap)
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
        call f77_pptrs(local_uplo, n, nrhs, ap, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pptrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pptrs:f77_pptrs]].
!> See also: [[mfi_pptrs]], [[f77_pptrs]].
!> Solves the positive definite system \( A X = B \) in packed storage
!> using the Cholesky factors from `?pptrf` (or [[mfi_ppsv]]).
!>
!> `n` is derived from `ap` (the largest `n` with `n(n+1)/2 <= size(ap)`;
!> extra elements are ignored and `b` may have more than `n` rows). `ap` is
!> not modified and `b` is overwritten with the solution.
!>
!> `info` follows the LAPACK convention (negative: invalid argument;
!> ?pptrs does not flag singular factors, which yield non-finite results);
!> MFI's own error is `-1001` (invalid `uplo` or short `b`).
pure subroutine mfi_cpptrs(ap, b, uplo, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: ap(:)
    complex(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, apn
    apn = size(ap)
    ! Largest n with n(n+1)/2 <= size(ap)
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
        call f77_pptrs(local_uplo, n, nrhs, ap, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pptrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pptrs:f77_pptrs]].
!> See also: [[mfi_pptrs]], [[f77_pptrs]].
!> Solves the positive definite system \( A X = B \) in packed storage
!> using the Cholesky factors from `?pptrf` (or [[mfi_ppsv]]).
!>
!> `n` is derived from `ap` (the largest `n` with `n(n+1)/2 <= size(ap)`;
!> extra elements are ignored and `b` may have more than `n` rows). `ap` is
!> not modified and `b` is overwritten with the solution.
!>
!> `info` follows the LAPACK convention (negative: invalid argument;
!> ?pptrs does not flag singular factors, which yield non-finite results);
!> MFI's own error is `-1001` (invalid `uplo` or short `b`).
pure subroutine mfi_zpptrs(ap, b, uplo, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: ap(:)
    complex(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, apn
    apn = size(ap)
    ! Largest n with n(n+1)/2 <= size(ap)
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
        call f77_pptrs(local_uplo, n, nrhs, ap, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pptrs', local_info)
    end if
end subroutine
end module

