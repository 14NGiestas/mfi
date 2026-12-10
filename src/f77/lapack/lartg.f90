module f77_lapack_lartg
    use iso_fortran_env
    implicit none

!> Generic old style interface for LARTG.
!> Supports s, d, c, z.
!> See also: [[mfi_lartg]], [[slartg]], [[dlartg]], [[clartg]], [[zlartg]].
interface f77_lartg
!> Original interface for SLARTG
!> See also: [[mfi_lartg]], [[lartg]].
pure subroutine slartg(f, g, c, s, r)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(wp), intent(inout) :: c
    real(REAL32), intent(inout) :: f
    real(REAL32), intent(inout) :: g
    real(REAL32), intent(inout) :: r
    real(REAL32), intent(inout) :: s
end subroutine
!> Original interface for DLARTG
!> See also: [[mfi_lartg]], [[lartg]].
pure subroutine dlartg(f, g, c, s, r)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(wp), intent(inout) :: c
    real(REAL64), intent(inout) :: f
    real(REAL64), intent(inout) :: g
    real(REAL64), intent(inout) :: r
    real(REAL64), intent(inout) :: s
end subroutine
!> Original interface for CLARTG
!> See also: [[mfi_lartg]], [[lartg]].
pure subroutine clartg(f, g, c, s, r)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(wp), intent(inout) :: c
    complex(REAL32), intent(inout) :: f
    complex(REAL32), intent(inout) :: g
    complex(REAL32), intent(inout) :: r
    complex(REAL32), intent(inout) :: s
end subroutine
!> Original interface for ZLARTG
!> See also: [[mfi_lartg]], [[lartg]].
pure subroutine zlartg(f, g, c, s, r)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(wp), intent(inout) :: c
    complex(REAL64), intent(inout) :: f
    complex(REAL64), intent(inout) :: g
    complex(REAL64), intent(inout) :: r
    complex(REAL64), intent(inout) :: s
end subroutine
end interface
end module

