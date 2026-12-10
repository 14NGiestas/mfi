module mfi_lapack_ptsv
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for PTSV.
!> Supports s, d, c, z.
!> See also:
!> [[f77_ptsv:sptsv]], [[f77_ptsv:dptsv]], [[f77_ptsv:cptsv]], [[f77_ptsv:zptsv]].
interface mfi_ptsv
    module procedure :: mfi_sptsv
    module procedure :: mfi_dptsv
    module procedure :: mfi_cptsv
    module procedure :: mfi_zptsv
end interface

contains

!> Modern interface for [[f77_ptsv:f77_ptsv]].
!> See also: [[mfi_ptsv]], [[f77_ptsv]].
!> Solves the tridiagonal linear system \( A X = B \) for a positive
!> definite matrix A.
pure subroutine mfi_sptsv(d, e, b, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: d(:)
    real(REAL32), intent(inout) :: e(:)
    real(REAL32), intent(inout) :: b(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb
    ldb = max(1,size(b,1))
    n = size(d)
    nrhs = size(b,2)
    if (size(b,1) < max(1,n) .or. size(e) < max(0,n-1)) then
        local_info = -1001
    else
        call f77_ptsv(n,nrhs,d,e,b,ldb,local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ptsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ptsv:f77_ptsv]].
!> See also: [[mfi_ptsv]], [[f77_ptsv]].
!> Solves the tridiagonal linear system \( A X = B \) for a positive
!> definite matrix A.
pure subroutine mfi_dptsv(d, e, b, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: d(:)
    real(REAL64), intent(inout) :: e(:)
    real(REAL64), intent(inout) :: b(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb
    ldb = max(1,size(b,1))
    n = size(d)
    nrhs = size(b,2)
    if (size(b,1) < max(1,n) .or. size(e) < max(0,n-1)) then
        local_info = -1001
    else
        call f77_ptsv(n,nrhs,d,e,b,ldb,local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ptsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ptsv:f77_ptsv]].
!> See also: [[mfi_ptsv]], [[f77_ptsv]].
!> Solves the tridiagonal linear system \( A X = B \) for a positive
!> definite matrix A.
pure subroutine mfi_cptsv(d, e, b, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: d(:)
    complex(REAL32), intent(inout) :: e(:)
    complex(REAL32), intent(inout) :: b(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb
    ldb = max(1,size(b,1))
    n = size(d)
    nrhs = size(b,2)
    if (size(b,1) < max(1,n) .or. size(e) < max(0,n-1)) then
        local_info = -1001
    else
        call f77_ptsv(n,nrhs,d,e,b,ldb,local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ptsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ptsv:f77_ptsv]].
!> See also: [[mfi_ptsv]], [[f77_ptsv]].
!> Solves the tridiagonal linear system \( A X = B \) for a positive
!> definite matrix A.
pure subroutine mfi_zptsv(d, e, b, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: d(:)
    complex(REAL64), intent(inout) :: e(:)
    complex(REAL64), intent(inout) :: b(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb
    ldb = max(1,size(b,1))
    n = size(d)
    nrhs = size(b,2)
    if (size(b,1) < max(1,n) .or. size(e) < max(0,n-1)) then
        local_info = -1001
    else
        call f77_ptsv(n,nrhs,d,e,b,ldb,local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ptsv', local_info)
    end if
end subroutine
end module

