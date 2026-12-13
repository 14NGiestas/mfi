module f77_lapack_larf
    use iso_fortran_env
    implicit none

!> Generic old style interface for LARF.
!> Supports s, d, c, z.
!> See also: [[mfi_larf]], [[slarf]], [[dlarf]], [[clarf]], [[zlarf]].
interface f77_larf
!> Original interface for SLARF
!> See also: [[mfi_larf]], [[larf]].
!> SLARF applies an elementary reflector to a general matrix.
pure subroutine slarf(side, m, n, v, incv, tau, c, ldc, work)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: side
    real(REAL32), intent(in) :: v(*)
    real(REAL32), intent(in) :: tau
    real(REAL32), intent(inout) :: c(ldc,*)
    real(REAL32), intent(out) :: work(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: incv
    integer, intent(in) :: ldc
end subroutine
!> Original interface for DLARF
!> See also: [[mfi_larf]], [[larf]].
!> DLARF applies an elementary reflector to a general matrix.
pure subroutine dlarf(side, m, n, v, incv, tau, c, ldc, work)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: side
    real(REAL64), intent(in) :: v(*)
    real(REAL64), intent(in) :: tau
    real(REAL64), intent(inout) :: c(ldc,*)
    real(REAL64), intent(out) :: work(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: incv
    integer, intent(in) :: ldc
end subroutine
!> Original interface for CLARF
!> See also: [[mfi_larf]], [[larf]].
!> CLARF applies an elementary reflector to a general matrix.
pure subroutine clarf(side, m, n, v, incv, tau, c, ldc, work)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: side
    complex(REAL32), intent(in) :: v(*)
    complex(REAL32), intent(in) :: tau
    complex(REAL32), intent(inout) :: c(ldc,*)
    complex(REAL32), intent(out) :: work(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: incv
    integer, intent(in) :: ldc
end subroutine
!> Original interface for ZLARF
!> See also: [[mfi_larf]], [[larf]].
!> ZLARF applies an elementary reflector to a general matrix.
pure subroutine zlarf(side, m, n, v, incv, tau, c, ldc, work)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: side
    complex(REAL64), intent(in) :: v(*)
    complex(REAL64), intent(in) :: tau
    complex(REAL64), intent(inout) :: c(ldc,*)
    complex(REAL64), intent(out) :: work(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: incv
    integer, intent(in) :: ldc
end subroutine
end interface
end module

