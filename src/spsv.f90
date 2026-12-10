module mfi_lapack_spsv
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for SPSV.
!> Supports s, d, c, z.
!> See also:
!> [[f77_spsv:sspsv]], [[f77_spsv:dspsv]], [[f77_spsv:cspsv]], [[f77_spsv:zspsv]].
interface mfi_spsv
    module procedure :: mfi_sspsv
    module procedure :: mfi_dspsv
    module procedure :: mfi_cspsv
    module procedure :: mfi_zspsv
end interface

contains

!> Modern interface for [[f77_spsv:f77_spsv]].
!> See also: [[mfi_spsv]], [[f77_spsv]].
!> Solves the symmetric indefinite system \( A X = B \) with `A` in packed
!> storage (`ap`, `n(n+1)/2` elements and `n` derived from it, as in
!> LAPACK95).
!>
!> `ap` is overwritten with the factors. `ipiv` (optional) receives the
!> pivots. `info` follows the LAPACK convention (`> 0`: D(i,i) is exactly
!> zero); MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid `uplo`, or short `b`/`ipiv`).
pure subroutine mfi_sspsv(ap, b, ipiv, uplo, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: ap(:)
    real(REAL32), intent(inout) :: b(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, apn, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    local_ipiv => null()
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
        goto 404
    end if
    if (present(ipiv)) then
        if (size(ipiv) < n) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    call f77_spsv(local_uplo, n, nrhs, ap, local_ipiv, b, ldb, local_info)

    ! Error handling
 404 continue
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_spsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_spsv:f77_spsv]].
!> See also: [[mfi_spsv]], [[f77_spsv]].
!> Solves the symmetric indefinite system \( A X = B \) with `A` in packed
!> storage (`ap`, `n(n+1)/2` elements and `n` derived from it, as in
!> LAPACK95).
!>
!> `ap` is overwritten with the factors. `ipiv` (optional) receives the
!> pivots. `info` follows the LAPACK convention (`> 0`: D(i,i) is exactly
!> zero); MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid `uplo`, or short `b`/`ipiv`).
pure subroutine mfi_dspsv(ap, b, ipiv, uplo, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: ap(:)
    real(REAL64), intent(inout) :: b(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, apn, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    local_ipiv => null()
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
        goto 404
    end if
    if (present(ipiv)) then
        if (size(ipiv) < n) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    call f77_spsv(local_uplo, n, nrhs, ap, local_ipiv, b, ldb, local_info)

    ! Error handling
 404 continue
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_spsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_spsv:f77_spsv]].
!> See also: [[mfi_spsv]], [[f77_spsv]].
!> Solves the symmetric indefinite system \( A X = B \) with `A` in packed
!> storage (`ap`, `n(n+1)/2` elements and `n` derived from it, as in
!> LAPACK95).
!>
!> `ap` is overwritten with the factors. `ipiv` (optional) receives the
!> pivots. `info` follows the LAPACK convention (`> 0`: D(i,i) is exactly
!> zero); MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid `uplo`, or short `b`/`ipiv`).
pure subroutine mfi_cspsv(ap, b, ipiv, uplo, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: ap(:)
    complex(REAL32), intent(inout) :: b(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, apn, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    local_ipiv => null()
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
        goto 404
    end if
    if (present(ipiv)) then
        if (size(ipiv) < n) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    call f77_spsv(local_uplo, n, nrhs, ap, local_ipiv, b, ldb, local_info)

    ! Error handling
 404 continue
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_spsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_spsv:f77_spsv]].
!> See also: [[mfi_spsv]], [[f77_spsv]].
!> Solves the symmetric indefinite system \( A X = B \) with `A` in packed
!> storage (`ap`, `n(n+1)/2` elements and `n` derived from it, as in
!> LAPACK95).
!>
!> `ap` is overwritten with the factors. `ipiv` (optional) receives the
!> pivots. `info` follows the LAPACK convention (`> 0`: D(i,i) is exactly
!> zero); MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid `uplo`, or short `b`/`ipiv`).
pure subroutine mfi_zspsv(ap, b, ipiv, uplo, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: ap(:)
    complex(REAL64), intent(inout) :: b(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, apn, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    local_ipiv => null()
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
        goto 404
    end if
    if (present(ipiv)) then
        if (size(ipiv) < n) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    call f77_spsv(local_uplo, n, nrhs, ap, local_ipiv, b, ldb, local_info)

    ! Error handling
 404 continue
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_spsv', local_info)
    end if
end subroutine
end module

