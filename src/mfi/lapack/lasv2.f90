module mfi_lapack_lasv2
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LASV2.
!> Supports s, d.
!> See also:
!> [[f77_lasv2:slasv2]], [[f77_lasv2:dlasv2]].
interface mfi_lasv2
    module procedure :: mfi_slasv2
    module procedure :: mfi_dlasv2
end interface

contains

!> Modern interface for [[f77_lasv2:f77_lasv2]].
!> See also: [[mfi_lasv2]], [[f77_lasv2]].
!> Computes the singular value decomposition of the 2-by-2 triangular matrix
!> `[ f g; 0 h ]`, returning singular values (`ssmin`, `ssmax`) and the
!> right/left rotation parameters (`snr,csr`, `snl,csl`).
pure subroutine mfi_slasv2(f, g, h, ssmin, ssmax, snr, csr, snl, csl)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: f
    real(REAL32), intent(in) :: g
    real(REAL32), intent(in) :: h
    real(REAL32), intent(out) :: ssmin
    real(REAL32), intent(out) :: ssmax
    real(REAL32), intent(out) :: snr
    real(REAL32), intent(out) :: csr
    real(REAL32), intent(out) :: snl
    real(REAL32), intent(out) :: csl
    call f77_lasv2(f, g, h, ssmin, ssmax, snr, csr, snl, csl)
end subroutine
!> Modern interface for [[f77_lasv2:f77_lasv2]].
!> See also: [[mfi_lasv2]], [[f77_lasv2]].
!> Computes the singular value decomposition of the 2-by-2 triangular matrix
!> `[ f g; 0 h ]`, returning singular values (`ssmin`, `ssmax`) and the
!> right/left rotation parameters (`snr,csr`, `snl,csl`).
pure subroutine mfi_dlasv2(f, g, h, ssmin, ssmax, snr, csr, snl, csl)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: f
    real(REAL64), intent(in) :: g
    real(REAL64), intent(in) :: h
    real(REAL64), intent(out) :: ssmin
    real(REAL64), intent(out) :: ssmax
    real(REAL64), intent(out) :: snr
    real(REAL64), intent(out) :: csr
    real(REAL64), intent(out) :: snl
    real(REAL64), intent(out) :: csl
    call f77_lasv2(f, g, h, ssmin, ssmax, snr, csr, snl, csl)
end subroutine
end module

