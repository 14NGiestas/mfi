module mfi_lapack_sptrs
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for SPTRS.
!> Supports s, d, c, z.
!> See also:
!> [[f77_sptrs:ssptrs]], [[f77_sptrs:dsptrs]], [[f77_sptrs:csptrs]], [[f77_sptrs:zsptrs]].
interface mfi_sptrs
    module procedure :: mfi_ssptrs
    module procedure :: mfi_dsptrs
    module procedure :: mfi_csptrs
    module procedure :: mfi_zsptrs
end interface

contains

!> Modern interface for [[f77_sptrs:f77_sptrs]].
!> See also: [[mfi_sptrs]], [[f77_sptrs]].
!> Solves the symmetric indefinite system \( A X = B \) in packed storage
!> using the factors from [[mfi_sptrf]] (`ap` and `ipiv` are its outputs).
!>
!> `ap` is not modified and `b` is overwritten with the solution.
!> `info` follows the LAPACK convention (negative: invalid argument;
!> ?sptrs does not flag singular factors, which yield non-finite results);
!> MFI's own error is `-1001` (invalid `uplo` or short `b`/`ipiv`). The
!> argument order is data-first: factors, pivots, right-hand side, options.
pure subroutine mfi_ssptrs(ap, ipiv, b, uplo, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: ap(:)
    integer, intent(in) :: ipiv(:)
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
    if (index('UuLl', local_uplo) == 0 .or. size(ipiv) < n .or. size(b,1) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_sptrs(local_uplo, n, nrhs, ap, ipiv, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_sptrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_sptrs:f77_sptrs]].
!> See also: [[mfi_sptrs]], [[f77_sptrs]].
!> Solves the symmetric indefinite system \( A X = B \) in packed storage
!> using the factors from [[mfi_sptrf]] (`ap` and `ipiv` are its outputs).
!>
!> `ap` is not modified and `b` is overwritten with the solution.
!> `info` follows the LAPACK convention (negative: invalid argument;
!> ?sptrs does not flag singular factors, which yield non-finite results);
!> MFI's own error is `-1001` (invalid `uplo` or short `b`/`ipiv`). The
!> argument order is data-first: factors, pivots, right-hand side, options.
pure subroutine mfi_dsptrs(ap, ipiv, b, uplo, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: ap(:)
    integer, intent(in) :: ipiv(:)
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
    if (index('UuLl', local_uplo) == 0 .or. size(ipiv) < n .or. size(b,1) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_sptrs(local_uplo, n, nrhs, ap, ipiv, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_sptrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_sptrs:f77_sptrs]].
!> See also: [[mfi_sptrs]], [[f77_sptrs]].
!> Solves the symmetric indefinite system \( A X = B \) in packed storage
!> using the factors from [[mfi_sptrf]] (`ap` and `ipiv` are its outputs).
!>
!> `ap` is not modified and `b` is overwritten with the solution.
!> `info` follows the LAPACK convention (negative: invalid argument;
!> ?sptrs does not flag singular factors, which yield non-finite results);
!> MFI's own error is `-1001` (invalid `uplo` or short `b`/`ipiv`). The
!> argument order is data-first: factors, pivots, right-hand side, options.
pure subroutine mfi_csptrs(ap, ipiv, b, uplo, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: ap(:)
    integer, intent(in) :: ipiv(:)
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
    if (index('UuLl', local_uplo) == 0 .or. size(ipiv) < n .or. size(b,1) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_sptrs(local_uplo, n, nrhs, ap, ipiv, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_sptrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_sptrs:f77_sptrs]].
!> See also: [[mfi_sptrs]], [[f77_sptrs]].
!> Solves the symmetric indefinite system \( A X = B \) in packed storage
!> using the factors from [[mfi_sptrf]] (`ap` and `ipiv` are its outputs).
!>
!> `ap` is not modified and `b` is overwritten with the solution.
!> `info` follows the LAPACK convention (negative: invalid argument;
!> ?sptrs does not flag singular factors, which yield non-finite results);
!> MFI's own error is `-1001` (invalid `uplo` or short `b`/`ipiv`). The
!> argument order is data-first: factors, pivots, right-hand side, options.
pure subroutine mfi_zsptrs(ap, ipiv, b, uplo, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: ap(:)
    integer, intent(in) :: ipiv(:)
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
    if (index('UuLl', local_uplo) == 0 .or. size(ipiv) < n .or. size(b,1) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_sptrs(local_uplo, n, nrhs, ap, ipiv, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_sptrs', local_info)
    end if
end subroutine
end module

