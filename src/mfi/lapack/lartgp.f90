module mfi_lapack_lartgp
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LARTGP.
!> Supports s, d.
!> See also:
!> [[f77_lartgp:slartgp]], [[f77_lartgp:dlartgp]].
interface mfi_lartgp
    module procedure :: mfi_slartgp
    module procedure :: mfi_dlartgp
end interface

contains

!> Modern interface for [[f77_lartgp:f77_lartgp]].
!> See also: [[mfi_lartgp]], [[f77_lartgp]].
!> Generates a plane rotation so that
!> `[[cs, sn], [-sn, cs]] * [f, g]^T = [r, 0]^T`, with `r >= 0` and `cs**2 + sn**2 = 1`.
pure subroutine mfi_slartgp(f, g, cs, sn, r)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: f
    real(REAL32), intent(in) :: g
    real(REAL32), intent(out) :: cs
    real(REAL32), intent(out) :: sn
    real(REAL32), intent(out) :: r
    call f77_lartgp(f, g, cs, sn, r)
end subroutine
!> Modern interface for [[f77_lartgp:f77_lartgp]].
!> See also: [[mfi_lartgp]], [[f77_lartgp]].
!> Generates a plane rotation so that
!> `[[cs, sn], [-sn, cs]] * [f, g]^T = [r, 0]^T`, with `r >= 0` and `cs**2 + sn**2 = 1`.
pure subroutine mfi_dlartgp(f, g, cs, sn, r)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: f
    real(REAL64), intent(in) :: g
    real(REAL64), intent(out) :: cs
    real(REAL64), intent(out) :: sn
    real(REAL64), intent(out) :: r
    call f77_lartgp(f, g, cs, sn, r)
end subroutine
end module

