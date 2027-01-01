module f77_lapack_lassq
    use iso_fortran_env
    implicit none

!> Generic old style interface for LASSQ.
!> Supports s, d, c, z.
!> See also: [[mfi_lassq]], [[slassq]], [[dlassq]], [[classq]], [[zlassq]].
interface f77_lassq
!> Original interface for SLASSQ
!> See also: [[mfi_lassq]], [[lassq]].
!> SLASSQ updates a sum of squares represented in scaled form.
pure subroutine slassq(n, x, incx, scale, sumsq)
    import :: REAL32
    integer, parameter :: wp = REAL32
    integer, intent(in) :: n
    integer, intent(in) :: incx
    real(REAL32), intent(in) :: x(*)
    real(REAL32), intent(inout) :: scale
    real(REAL32), intent(inout) :: sumsq
end subroutine
!> Original interface for DLASSQ
!> See also: [[mfi_lassq]], [[lassq]].
!> DLASSQ updates a sum of squares represented in scaled form.
pure subroutine dlassq(n, x, incx, scale, sumsq)
    import :: REAL64
    integer, parameter :: wp = REAL64
    integer, intent(in) :: n
    integer, intent(in) :: incx
    real(REAL64), intent(in) :: x(*)
    real(REAL64), intent(inout) :: scale
    real(REAL64), intent(inout) :: sumsq
end subroutine
!> Original interface for CLASSQ
!> See also: [[mfi_lassq]], [[lassq]].
!> CLASSQ updates a sum of squares represented in scaled form.
pure subroutine classq(n, x, incx, scale, sumsq)
    import :: REAL32
    integer, parameter :: wp = REAL32
    integer, intent(in) :: n
    integer, intent(in) :: incx
    complex(REAL32), intent(in) :: x(*)
    real(REAL32), intent(inout) :: scale
    real(REAL32), intent(inout) :: sumsq
end subroutine
!> Original interface for ZLASSQ
!> See also: [[mfi_lassq]], [[lassq]].
!> ZLASSQ updates a sum of squares represented in scaled form.
pure subroutine zlassq(n, x, incx, scale, sumsq)
    import :: REAL64
    integer, parameter :: wp = REAL64
    integer, intent(in) :: n
    integer, intent(in) :: incx
    complex(REAL64), intent(in) :: x(*)
    real(REAL64), intent(inout) :: scale
    real(REAL64), intent(inout) :: sumsq
end subroutine
end interface
end module

