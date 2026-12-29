module f77_lapack_lacgv
    use iso_fortran_env
    implicit none

!> Generic old style interface for LACGV.
!> Supports c, z.
!> See also: [[mfi_lacgv]], [[clacgv]], [[zlacgv]].
interface f77_lacgv
!> Original interface for CLACGV
!> See also: [[mfi_lacgv]], [[lacgv]].
!> CLACGV conjugates a complex vector of length n.
pure subroutine clacgv(n, x, incx)
    import :: REAL32
    integer, parameter :: wp = REAL32
    integer, intent(in) :: n
    integer, intent(in) :: incx
    complex(REAL32), intent(inout) :: x(*)
end subroutine
!> Original interface for ZLACGV
!> See also: [[mfi_lacgv]], [[lacgv]].
!> ZLACGV conjugates a complex vector of length n.
pure subroutine zlacgv(n, x, incx)
    import :: REAL64
    integer, parameter :: wp = REAL64
    integer, intent(in) :: n
    integer, intent(in) :: incx
    complex(REAL64), intent(inout) :: x(*)
end subroutine
end interface
end module

