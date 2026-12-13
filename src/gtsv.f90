module mfi_lapack_gtsv
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GTSV.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gtsv:sgtsv]], [[f77_gtsv:dgtsv]], [[f77_gtsv:cgtsv]], [[f77_gtsv:zgtsv]].
interface mfi_gtsv
    module procedure :: mfi_sgtsv
    module procedure :: mfi_dgtsv
    module procedure :: mfi_cgtsv
    module procedure :: mfi_zgtsv
end interface

contains

!> Modern interface for [[f77_gtsv:f77_gtsv]].
!> See also: [[mfi_gtsv]], [[f77_gtsv]].
!> Solves the tridiagonal linear system \( A X = B \).
pure subroutine mfi_sgtsv(dl, d, du, b, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: dl(:)
    real(REAL32), intent(inout) :: d(:)
    real(REAL32), intent(inout) :: du(:)
    real(REAL32), intent(inout) :: b(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb
    ldb = max(1,size(b,1))
    n = size(d)
    nrhs = size(b,2)
    if (size(b,1) < max(1,n) .or. size(dl) < max(0,n-1) .or. size(du) < max(0,n-1)) then
        local_info = -1001
    else
        call f77_gtsv(n,nrhs,dl,d,du,b,ldb,local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gtsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gtsv:f77_gtsv]].
!> See also: [[mfi_gtsv]], [[f77_gtsv]].
!> Solves the tridiagonal linear system \( A X = B \).
pure subroutine mfi_dgtsv(dl, d, du, b, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: dl(:)
    real(REAL64), intent(inout) :: d(:)
    real(REAL64), intent(inout) :: du(:)
    real(REAL64), intent(inout) :: b(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb
    ldb = max(1,size(b,1))
    n = size(d)
    nrhs = size(b,2)
    if (size(b,1) < max(1,n) .or. size(dl) < max(0,n-1) .or. size(du) < max(0,n-1)) then
        local_info = -1001
    else
        call f77_gtsv(n,nrhs,dl,d,du,b,ldb,local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gtsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gtsv:f77_gtsv]].
!> See also: [[mfi_gtsv]], [[f77_gtsv]].
!> Solves the tridiagonal linear system \( A X = B \).
pure subroutine mfi_cgtsv(dl, d, du, b, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: dl(:)
    complex(REAL32), intent(inout) :: d(:)
    complex(REAL32), intent(inout) :: du(:)
    complex(REAL32), intent(inout) :: b(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb
    ldb = max(1,size(b,1))
    n = size(d)
    nrhs = size(b,2)
    if (size(b,1) < max(1,n) .or. size(dl) < max(0,n-1) .or. size(du) < max(0,n-1)) then
        local_info = -1001
    else
        call f77_gtsv(n,nrhs,dl,d,du,b,ldb,local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gtsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gtsv:f77_gtsv]].
!> See also: [[mfi_gtsv]], [[f77_gtsv]].
!> Solves the tridiagonal linear system \( A X = B \).
pure subroutine mfi_zgtsv(dl, d, du, b, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: dl(:)
    complex(REAL64), intent(inout) :: d(:)
    complex(REAL64), intent(inout) :: du(:)
    complex(REAL64), intent(inout) :: b(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb
    ldb = max(1,size(b,1))
    n = size(d)
    nrhs = size(b,2)
    if (size(b,1) < max(1,n) .or. size(dl) < max(0,n-1) .or. size(du) < max(0,n-1)) then
        local_info = -1001
    else
        call f77_gtsv(n,nrhs,dl,d,du,b,ldb,local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gtsv', local_info)
    end if
end subroutine
end module

