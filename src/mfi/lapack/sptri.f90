module mfi_lapack_sptri
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for SPTRI.
!> Supports s, d, c, z.
!> See also:
!> [[f77_sptri:ssptri]], [[f77_sptri:dsptri]], [[f77_sptri:csptri]], [[f77_sptri:zsptri]].
interface mfi_sptri
    module procedure :: mfi_ssptri
    module procedure :: mfi_dsptri
    module procedure :: mfi_csptri
    module procedure :: mfi_zsptri
end interface

contains

!> Modern interface for [[f77_sptri:f77_sptri]].
!> See also: [[mfi_sptri]], [[f77_sptri]].
!> Computes the inverse of a symmetric/Hermitian indefinite matrix in
!> packed storage (`n(n+1)/2` elements, `n` derived from `ap`), using the
!> factorization returned by `mfi_sptrf`/`mfi_hptrf` (`ap` and `ipiv`).
!>
!> `ap` is overwritten by the inverse; `uplo` selects the packed triangle
!> (`'U'` by default). `info` follows the LAPACK convention (`> 0`: the
!> matrix is singular); MFI's own error is `-1001` (invalid `uplo` or short `ipiv`).
pure subroutine mfi_ssptri(ap, ipiv, uplo, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: ap(:)
    integer, intent(in) :: ipiv(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, apn, allocation_status, deallocation_status
    integer(int64) :: npack
    real(REAL32), pointer :: work(:)
    work => null()
    apn = size(ap)
    ! Largest n with n(n+1)/2 <= size(ap), corrected for rounding
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    npack = int(n,int64)*(int(n,int64)+1)/2
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. size(ipiv) < n .or. size(ap) < npack) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_sptri(local_uplo, n, ap, ipiv, work, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_sptri', local_info)
    end if
end subroutine
!> Modern interface for [[f77_sptri:f77_sptri]].
!> See also: [[mfi_sptri]], [[f77_sptri]].
!> Computes the inverse of a symmetric/Hermitian indefinite matrix in
!> packed storage (`n(n+1)/2` elements, `n` derived from `ap`), using the
!> factorization returned by `mfi_sptrf`/`mfi_hptrf` (`ap` and `ipiv`).
!>
!> `ap` is overwritten by the inverse; `uplo` selects the packed triangle
!> (`'U'` by default). `info` follows the LAPACK convention (`> 0`: the
!> matrix is singular); MFI's own error is `-1001` (invalid `uplo` or short `ipiv`).
pure subroutine mfi_dsptri(ap, ipiv, uplo, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: ap(:)
    integer, intent(in) :: ipiv(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, apn, allocation_status, deallocation_status
    integer(int64) :: npack
    real(REAL64), pointer :: work(:)
    work => null()
    apn = size(ap)
    ! Largest n with n(n+1)/2 <= size(ap), corrected for rounding
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    npack = int(n,int64)*(int(n,int64)+1)/2
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. size(ipiv) < n .or. size(ap) < npack) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_sptri(local_uplo, n, ap, ipiv, work, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_sptri', local_info)
    end if
end subroutine
!> Modern interface for [[f77_sptri:f77_sptri]].
!> See also: [[mfi_sptri]], [[f77_sptri]].
!> Computes the inverse of a symmetric/Hermitian indefinite matrix in
!> packed storage (`n(n+1)/2` elements, `n` derived from `ap`), using the
!> factorization returned by `mfi_sptrf`/`mfi_hptrf` (`ap` and `ipiv`).
!>
!> `ap` is overwritten by the inverse; `uplo` selects the packed triangle
!> (`'U'` by default). `info` follows the LAPACK convention (`> 0`: the
!> matrix is singular); MFI's own error is `-1001` (invalid `uplo` or short `ipiv`).
pure subroutine mfi_csptri(ap, ipiv, uplo, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: ap(:)
    integer, intent(in) :: ipiv(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, apn, allocation_status, deallocation_status
    integer(int64) :: npack
    complex(REAL32), pointer :: work(:)
    work => null()
    apn = size(ap)
    ! Largest n with n(n+1)/2 <= size(ap), corrected for rounding
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    npack = int(n,int64)*(int(n,int64)+1)/2
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. size(ipiv) < n .or. size(ap) < npack) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_sptri(local_uplo, n, ap, ipiv, work, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_sptri', local_info)
    end if
end subroutine
!> Modern interface for [[f77_sptri:f77_sptri]].
!> See also: [[mfi_sptri]], [[f77_sptri]].
!> Computes the inverse of a symmetric/Hermitian indefinite matrix in
!> packed storage (`n(n+1)/2` elements, `n` derived from `ap`), using the
!> factorization returned by `mfi_sptrf`/`mfi_hptrf` (`ap` and `ipiv`).
!>
!> `ap` is overwritten by the inverse; `uplo` selects the packed triangle
!> (`'U'` by default). `info` follows the LAPACK convention (`> 0`: the
!> matrix is singular); MFI's own error is `-1001` (invalid `uplo` or short `ipiv`).
pure subroutine mfi_zsptri(ap, ipiv, uplo, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: ap(:)
    integer, intent(in) :: ipiv(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, apn, allocation_status, deallocation_status
    integer(int64) :: npack
    complex(REAL64), pointer :: work(:)
    work => null()
    apn = size(ap)
    ! Largest n with n(n+1)/2 <= size(ap), corrected for rounding
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    npack = int(n,int64)*(int(n,int64)+1)/2
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. size(ipiv) < n .or. size(ap) < npack) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_sptri(local_uplo, n, ap, ipiv, work, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_sptri', local_info)
    end if
end subroutine
end module

