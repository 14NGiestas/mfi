module mfi_lapack_las2
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LAS2.
!> Supports s, d.
!> See also:
!> [[f77_las2:slas2]], [[f77_las2:dlas2]].
interface mfi_las2
    module procedure :: mfi_slas2
    module procedure :: mfi_dlas2
end interface

contains

!> Modern interface for [[f77_las2:f77_las2]].
!> See also: [[mfi_las2]], [[f77_las2]].
!> Computes the singular values of the 2-by-2 triangular matrix
!> `[ f g; 0 h ]`: `ssmin` (smaller) and `ssmax` (larger).
pure subroutine mfi_slas2(f, g, h, ssmin, ssmax)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: f
    real(REAL32), intent(in) :: g
    real(REAL32), intent(in) :: h
    real(REAL32), intent(out) :: ssmin
    real(REAL32), intent(out) :: ssmax
    call f77_las2(f, g, h, ssmin, ssmax)
end subroutine
!> Modern interface for [[f77_las2:f77_las2]].
!> See also: [[mfi_las2]], [[f77_las2]].
!> Computes the singular values of the 2-by-2 triangular matrix
!> `[ f g; 0 h ]`: `ssmin` (smaller) and `ssmax` (larger).
pure subroutine mfi_dlas2(f, g, h, ssmin, ssmax)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: f
    real(REAL64), intent(in) :: g
    real(REAL64), intent(in) :: h
    real(REAL64), intent(out) :: ssmin
    real(REAL64), intent(out) :: ssmax
    call f77_las2(f, g, h, ssmin, ssmax)
end subroutine
end module

