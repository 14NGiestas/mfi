module f77_lapack_las2
    use iso_fortran_env
    implicit none

!> Generic old style interface for LAS2.
!> Supports s, d.
!> See also: [[mfi_las2]], [[slas2]], [[dlas2]].
interface f77_las2
!> Original interface for SLAS2
!> See also: [[mfi_las2]], [[las2]].
!> SLAS2 computes the singular values of a 2-by-2 triangular matrix.
pure subroutine slas2(f, g, h, ssmin, ssmax)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: f
    real(REAL32), intent(in) :: g
    real(REAL32), intent(in) :: h
    real(REAL32), intent(out) :: ssmin
    real(REAL32), intent(out) :: ssmax
end subroutine
!> Original interface for DLAS2
!> See also: [[mfi_las2]], [[las2]].
!> DLAS2 computes the singular values of a 2-by-2 triangular matrix.
pure subroutine dlas2(f, g, h, ssmin, ssmax)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: f
    real(REAL64), intent(in) :: g
    real(REAL64), intent(in) :: h
    real(REAL64), intent(out) :: ssmin
    real(REAL64), intent(out) :: ssmax
end subroutine
end interface
end module

