module f77_lapack_lasv2
    use iso_fortran_env
    implicit none

!> Generic old style interface for LASV2.
!> Supports s, d.
!> See also: [[mfi_lasv2]], [[slasv2]], [[dlasv2]].
interface f77_lasv2
!> Original interface for SLASV2
!> See also: [[mfi_lasv2]], [[lasv2]].
!> SLASV2 computes the singular value decomposition of a 2-by-2 triangular matrix.
pure subroutine slasv2(f, g, h, ssmin, ssmax, snr, csr, snl, csl)
    import :: REAL32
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
end subroutine
!> Original interface for DLASV2
!> See also: [[mfi_lasv2]], [[lasv2]].
!> DLASV2 computes the singular value decomposition of a 2-by-2 triangular matrix.
pure subroutine dlasv2(f, g, h, ssmin, ssmax, snr, csr, snl, csl)
    import :: REAL64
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
end subroutine
end interface
end module

