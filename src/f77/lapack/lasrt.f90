module f77_lapack_lasrt
    use iso_fortran_env
    implicit none

!> Generic old style interface for LASRT.
!> Supports s, d.
!> See also: [[mfi_lasrt]], [[slasrt]], [[dlasrt]].
interface f77_lasrt
!> Original interface for SLASRT
!> See also: [[mfi_lasrt]], [[lasrt]].
!> SLASRT sorts the numbers in a real array in increasing or decreasing order.
pure subroutine slasrt(id, n, d, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: id
    integer, intent(in) :: n
    real(REAL32), intent(inout) :: d(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DLASRT
!> See also: [[mfi_lasrt]], [[lasrt]].
!> DLASRT sorts the numbers in a real array in increasing or decreasing order.
pure subroutine dlasrt(id, n, d, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: id
    integer, intent(in) :: n
    real(REAL64), intent(inout) :: d(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

