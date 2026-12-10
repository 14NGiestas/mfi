module mfi_lapack_gttrf
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GTTRF.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gttrf:sgttrf]], [[f77_gttrf:dgttrf]], [[f77_gttrf:cgttrf]], [[f77_gttrf:zgttrf]].
interface mfi_gttrf
    module procedure :: mfi_sgttrf
    module procedure :: mfi_dgttrf
    module procedure :: mfi_cgttrf
    module procedure :: mfi_zgttrf
end interface

contains

!> Modern interface for [[f77_gttrf:f77_gttrf]].
!> See also: [[mfi_gttrf]], [[f77_gttrf]].
!> Computes the LU factorization of a general tridiagonal matrix using
!> partial pivoting: `dl`, `d`, `du` are overwritten with the factors,
!> `du2` holds the second superdiagonal and `ipiv` the pivot indices.
!>
!> `info` follows the LAPACK convention (`> 0`: U(i,i) is exactly zero);
!> MFI's own errors are `-1000` (allocation failure) and `-1001` (buffer
!> too short).
pure subroutine mfi_sgttrf(dl, d, du, du2, ipiv, info)
    real(REAL32), intent(inout) :: dl(:)
    real(REAL32), intent(inout) :: d(:)
    real(REAL32), intent(inout) :: du(:)
    real(REAL32), intent(out) :: du2(:)
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    local_ipiv => null()
    n = size(d)
    if (size(dl) < max(0,n-1) .or. size(du) < max(0,n-1) .or. size(du2) < max(0,n-2)) then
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
    call f77_gttrf(n, dl, d, du, du2, local_ipiv, local_info)

    ! Error handling
 404 continue
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gttrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gttrf:f77_gttrf]].
!> See also: [[mfi_gttrf]], [[f77_gttrf]].
!> Computes the LU factorization of a general tridiagonal matrix using
!> partial pivoting: `dl`, `d`, `du` are overwritten with the factors,
!> `du2` holds the second superdiagonal and `ipiv` the pivot indices.
!>
!> `info` follows the LAPACK convention (`> 0`: U(i,i) is exactly zero);
!> MFI's own errors are `-1000` (allocation failure) and `-1001` (buffer
!> too short).
pure subroutine mfi_dgttrf(dl, d, du, du2, ipiv, info)
    real(REAL64), intent(inout) :: dl(:)
    real(REAL64), intent(inout) :: d(:)
    real(REAL64), intent(inout) :: du(:)
    real(REAL64), intent(out) :: du2(:)
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    local_ipiv => null()
    n = size(d)
    if (size(dl) < max(0,n-1) .or. size(du) < max(0,n-1) .or. size(du2) < max(0,n-2)) then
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
    call f77_gttrf(n, dl, d, du, du2, local_ipiv, local_info)

    ! Error handling
 404 continue
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gttrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gttrf:f77_gttrf]].
!> See also: [[mfi_gttrf]], [[f77_gttrf]].
!> Computes the LU factorization of a general tridiagonal matrix using
!> partial pivoting: `dl`, `d`, `du` are overwritten with the factors,
!> `du2` holds the second superdiagonal and `ipiv` the pivot indices.
!>
!> `info` follows the LAPACK convention (`> 0`: U(i,i) is exactly zero);
!> MFI's own errors are `-1000` (allocation failure) and `-1001` (buffer
!> too short).
pure subroutine mfi_cgttrf(dl, d, du, du2, ipiv, info)
    complex(REAL32), intent(inout) :: dl(:)
    complex(REAL32), intent(inout) :: d(:)
    complex(REAL32), intent(inout) :: du(:)
    complex(REAL32), intent(out) :: du2(:)
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    local_ipiv => null()
    n = size(d)
    if (size(dl) < max(0,n-1) .or. size(du) < max(0,n-1) .or. size(du2) < max(0,n-2)) then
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
    call f77_gttrf(n, dl, d, du, du2, local_ipiv, local_info)

    ! Error handling
 404 continue
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gttrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gttrf:f77_gttrf]].
!> See also: [[mfi_gttrf]], [[f77_gttrf]].
!> Computes the LU factorization of a general tridiagonal matrix using
!> partial pivoting: `dl`, `d`, `du` are overwritten with the factors,
!> `du2` holds the second superdiagonal and `ipiv` the pivot indices.
!>
!> `info` follows the LAPACK convention (`> 0`: U(i,i) is exactly zero);
!> MFI's own errors are `-1000` (allocation failure) and `-1001` (buffer
!> too short).
pure subroutine mfi_zgttrf(dl, d, du, du2, ipiv, info)
    complex(REAL64), intent(inout) :: dl(:)
    complex(REAL64), intent(inout) :: d(:)
    complex(REAL64), intent(inout) :: du(:)
    complex(REAL64), intent(out) :: du2(:)
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    local_ipiv => null()
    n = size(d)
    if (size(dl) < max(0,n-1) .or. size(du) < max(0,n-1) .or. size(du2) < max(0,n-2)) then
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
    call f77_gttrf(n, dl, d, du, du2, local_ipiv, local_info)

    ! Error handling
 404 continue
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gttrf', local_info)
    end if
end subroutine
end module

