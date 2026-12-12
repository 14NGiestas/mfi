module mfi_lapack_hptrf
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for HPTRF.
!> Supports c, z.
!> See also:
!> [[f77_hptrf:chptrf]], [[f77_hptrf:zhptrf]].
interface mfi_hptrf
    module procedure :: mfi_chptrf
    module procedure :: mfi_zhptrf
end interface

contains

!> Modern interface for [[f77_hptrf:f77_hptrf]].
!> See also: [[mfi_hptrf]], [[f77_hptrf]].
!> Computes the Bunch-Kaufman factorization of a Hermitian indefinite
!> matrix in packed storage (`ap`, `n(n+1)/2` elements; `n` is derived from
!> it, as in LAPACK95).
!>
!> `ipiv` (optional) receives the pivots. `info` follows the LAPACK
!> convention (`> 0`: D(i,i) is exactly zero); MFI's own errors are
!> `-1000` (allocation failure) and `-1001` (invalid `uplo`, or short
!> `ipiv`).
pure subroutine mfi_chptrf(ap, uplo, ipiv, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: ap(:)
    integer, intent(out), optional, target :: ipiv(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, apn, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    local_ipiv => null()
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
    if (n == 0) then
        local_info = 0
    else
        call f77_hptrf(local_uplo, n, ap, local_ipiv, local_info)
    end if

    ! Error handling
 404 continue
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_hptrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_hptrf:f77_hptrf]].
!> See also: [[mfi_hptrf]], [[f77_hptrf]].
!> Computes the Bunch-Kaufman factorization of a Hermitian indefinite
!> matrix in packed storage (`ap`, `n(n+1)/2` elements; `n` is derived from
!> it, as in LAPACK95).
!>
!> `ipiv` (optional) receives the pivots. `info` follows the LAPACK
!> convention (`> 0`: D(i,i) is exactly zero); MFI's own errors are
!> `-1000` (allocation failure) and `-1001` (invalid `uplo`, or short
!> `ipiv`).
pure subroutine mfi_zhptrf(ap, uplo, ipiv, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: ap(:)
    integer, intent(out), optional, target :: ipiv(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, apn, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    local_ipiv => null()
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
    if (n == 0) then
        local_info = 0
    else
        call f77_hptrf(local_uplo, n, ap, local_ipiv, local_info)
    end if

    ! Error handling
 404 continue
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_hptrf', local_info)
    end if
end subroutine
end module

