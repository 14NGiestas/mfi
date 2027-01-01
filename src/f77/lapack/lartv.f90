module f77_lapack_lartv
    use iso_fortran_env
    implicit none

!> Generic old style interface for LARTV.
!> Supports s, d, c, z.
!> See also: [[mfi_lartv]], [[slartv]], [[dlartv]], [[clartv]], [[zlartv]].
interface f77_lartv
!> Original interface for SLARTV
!> See also: [[mfi_lartv]], [[lartv]].
!> SLARTV applies a vector of plane rotations to two vectors.
pure subroutine slartv(n, x, incx, y, incy, c, s, incc)
    import :: REAL32
    integer, parameter :: wp = REAL32
    integer, intent(in) :: n
    integer, intent(in) :: incx
    integer, intent(in) :: incy
    integer, intent(in) :: incc
    real(REAL32), intent(in) :: c(*)
    real(REAL32), intent(in) :: s(*)
    real(REAL32), intent(inout) :: x(*)
    real(REAL32), intent(inout) :: y(*)
end subroutine
!> Original interface for DLARTV
!> See also: [[mfi_lartv]], [[lartv]].
!> DLARTV applies a vector of plane rotations to two vectors.
pure subroutine dlartv(n, x, incx, y, incy, c, s, incc)
    import :: REAL64
    integer, parameter :: wp = REAL64
    integer, intent(in) :: n
    integer, intent(in) :: incx
    integer, intent(in) :: incy
    integer, intent(in) :: incc
    real(REAL64), intent(in) :: c(*)
    real(REAL64), intent(in) :: s(*)
    real(REAL64), intent(inout) :: x(*)
    real(REAL64), intent(inout) :: y(*)
end subroutine
!> Original interface for CLARTV
!> See also: [[mfi_lartv]], [[lartv]].
!> CLARTV applies a vector of plane rotations to two vectors.
pure subroutine clartv(n, x, incx, y, incy, c, s, incc)
    import :: REAL32
    integer, parameter :: wp = REAL32
    integer, intent(in) :: n
    integer, intent(in) :: incx
    integer, intent(in) :: incy
    integer, intent(in) :: incc
    real(REAL32), intent(in) :: c(*)
    complex(REAL32), intent(in) :: s(*)
    complex(REAL32), intent(inout) :: x(*)
    complex(REAL32), intent(inout) :: y(*)
end subroutine
!> Original interface for ZLARTV
!> See also: [[mfi_lartv]], [[lartv]].
!> ZLARTV applies a vector of plane rotations to two vectors.
pure subroutine zlartv(n, x, incx, y, incy, c, s, incc)
    import :: REAL64
    integer, parameter :: wp = REAL64
    integer, intent(in) :: n
    integer, intent(in) :: incx
    integer, intent(in) :: incy
    integer, intent(in) :: incc
    real(REAL64), intent(in) :: c(*)
    complex(REAL64), intent(in) :: s(*)
    complex(REAL64), intent(inout) :: x(*)
    complex(REAL64), intent(inout) :: y(*)
end subroutine
end interface
end module

