module f77_lapack_lartgp
    use iso_fortran_env
    implicit none

!> Generic old style interface for LARTGP.
!> Supports s, d.
!> See also: [[mfi_lartgp]], [[slartgp]], [[dlartgp]].
interface f77_lartgp
!> Original interface for SLARTGP
!> See also: [[mfi_lartgp]], [[lartgp]].
!> SLARTGP generates a plane rotation with nonnegative diagonal.
pure subroutine slartgp(f, g, cs, sn, r)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: f
    real(REAL32), intent(in) :: g
    real(REAL32), intent(out) :: cs
    real(REAL32), intent(out) :: sn
    real(REAL32), intent(out) :: r
end subroutine
!> Original interface for DLARTGP
!> See also: [[mfi_lartgp]], [[lartgp]].
!> DLARTGP generates a plane rotation with nonnegative diagonal.
pure subroutine dlartgp(f, g, cs, sn, r)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: f
    real(REAL64), intent(in) :: g
    real(REAL64), intent(out) :: cs
    real(REAL64), intent(out) :: sn
    real(REAL64), intent(out) :: r
end subroutine
end interface
end module

