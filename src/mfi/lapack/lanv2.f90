module mfi_lapack_lanv2
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LANV2.
!> Supports s, d.
!> See also:
!> [[f77_lanv2:slanv2]], [[f77_lanv2:dlanv2]].
interface mfi_lanv2
    module procedure :: mfi_slanv2
    module procedure :: mfi_dlanv2
end interface

contains

!> Modern interface for [[f77_lanv2:f77_lanv2]].
!> See also: [[mfi_lanv2]], [[f77_lanv2]].
!> Computes the Schur factorization of a real 2-by-2 nonsymmetric matrix
!> `[a b; c d]` in standard form.
pure subroutine mfi_slanv2(a, b, c, d, rt1r, rt1i, rt2r, rt2i, cs, sn)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a
    real(REAL32), intent(inout) :: b
    real(REAL32), intent(inout) :: c
    real(REAL32), intent(inout) :: d
    real(REAL32), intent(out) :: rt1r
    real(REAL32), intent(out) :: rt1i
    real(REAL32), intent(out) :: rt2r
    real(REAL32), intent(out) :: rt2i
    real(REAL32), intent(out) :: cs
    real(REAL32), intent(out) :: sn
    call f77_lanv2(a, b, c, d, rt1r, rt1i, rt2r, rt2i, cs, sn)
end subroutine
!> Modern interface for [[f77_lanv2:f77_lanv2]].
!> See also: [[mfi_lanv2]], [[f77_lanv2]].
!> Computes the Schur factorization of a real 2-by-2 nonsymmetric matrix
!> `[a b; c d]` in standard form.
pure subroutine mfi_dlanv2(a, b, c, d, rt1r, rt1i, rt2r, rt2i, cs, sn)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a
    real(REAL64), intent(inout) :: b
    real(REAL64), intent(inout) :: c
    real(REAL64), intent(inout) :: d
    real(REAL64), intent(out) :: rt1r
    real(REAL64), intent(out) :: rt1i
    real(REAL64), intent(out) :: rt2r
    real(REAL64), intent(out) :: rt2i
    real(REAL64), intent(out) :: cs
    real(REAL64), intent(out) :: sn
    call f77_lanv2(a, b, c, d, rt1r, rt1i, rt2r, rt2i, cs, sn)
end subroutine
end module

