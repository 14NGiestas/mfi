module mfi_lapack_lartv
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LARTV.
!> Supports s, d, c, z.
!> See also:
!> [[f77_lartv:slartv]], [[f77_lartv:dlartv]], [[f77_lartv:clartv]], [[f77_lartv:zlartv]].
interface mfi_lartv
    module procedure :: mfi_slartv
    module procedure :: mfi_dlartv
    module procedure :: mfi_clartv
    module procedure :: mfi_zlartv
end interface

contains

!> Modern interface for [[f77_lartv:f77_lartv]].
!> See also: [[mfi_lartv]], [[f77_lartv]].
!> Applies a vector of plane rotations to the vectors `x` and `y`.
pure subroutine mfi_slartv(x, y, c, s)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: x(:)
    real(REAL32), intent(inout) :: y(:)
    real(REAL32), intent(in) :: c(:)
    real(REAL32), intent(in) :: s(:)
    integer :: n
    n = size(x)
    if (size(y) /= n .or. size(c) /= n .or. size(s) /= n) then
        error stop "mfi_slartv: invalid argument sizes"
    end if
    if (n == 0) return
    call f77_lartv(n, x, 1, y, 1, c, s, 1)
end subroutine
!> Modern interface for [[f77_lartv:f77_lartv]].
!> See also: [[mfi_lartv]], [[f77_lartv]].
!> Applies a vector of plane rotations to the vectors `x` and `y`.
pure subroutine mfi_dlartv(x, y, c, s)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: x(:)
    real(REAL64), intent(inout) :: y(:)
    real(REAL64), intent(in) :: c(:)
    real(REAL64), intent(in) :: s(:)
    integer :: n
    n = size(x)
    if (size(y) /= n .or. size(c) /= n .or. size(s) /= n) then
        error stop "mfi_dlartv: invalid argument sizes"
    end if
    if (n == 0) return
    call f77_lartv(n, x, 1, y, 1, c, s, 1)
end subroutine
!> Modern interface for [[f77_lartv:f77_lartv]].
!> See also: [[mfi_lartv]], [[f77_lartv]].
!> Applies a vector of plane rotations to the vectors `x` and `y`.
pure subroutine mfi_clartv(x, y, c, s)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: x(:)
    complex(REAL32), intent(inout) :: y(:)
    real(REAL32), intent(in) :: c(:)
    complex(REAL32), intent(in) :: s(:)
    integer :: n
    n = size(x)
    if (size(y) /= n .or. size(c) /= n .or. size(s) /= n) then
        error stop "mfi_clartv: invalid argument sizes"
    end if
    if (n == 0) return
    call f77_lartv(n, x, 1, y, 1, c, s, 1)
end subroutine
!> Modern interface for [[f77_lartv:f77_lartv]].
!> See also: [[mfi_lartv]], [[f77_lartv]].
!> Applies a vector of plane rotations to the vectors `x` and `y`.
pure subroutine mfi_zlartv(x, y, c, s)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: x(:)
    complex(REAL64), intent(inout) :: y(:)
    real(REAL64), intent(in) :: c(:)
    complex(REAL64), intent(in) :: s(:)
    integer :: n
    n = size(x)
    if (size(y) /= n .or. size(c) /= n .or. size(s) /= n) then
        error stop "mfi_zlartv: invalid argument sizes"
    end if
    if (n == 0) return
    call f77_lartv(n, x, 1, y, 1, c, s, 1)
end subroutine
end module

