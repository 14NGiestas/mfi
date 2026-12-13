module f77_lapack_larfg
    use iso_fortran_env
    implicit none

!> Generic old style interface for LARFG.
!> Supports s, d, c, z.
!> See also: [[mfi_larfg]], [[slarfg]], [[dlarfg]], [[clarfg]], [[zlarfg]].
interface f77_larfg
!> Original interface for SLARFG
!> See also: [[mfi_larfg]], [[larfg]].
!> SLARFG generates an elementary Householder reflector.
pure subroutine slarfg(n, alpha, x, incx, tau)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: alpha
    real(REAL32), intent(inout) :: x(*)
    real(REAL32), intent(out) :: tau
    integer, intent(in) :: n
    integer, intent(in) :: incx
end subroutine
!> Original interface for DLARFG
!> See also: [[mfi_larfg]], [[larfg]].
!> DLARFG generates an elementary Householder reflector.
pure subroutine dlarfg(n, alpha, x, incx, tau)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: alpha
    real(REAL64), intent(inout) :: x(*)
    real(REAL64), intent(out) :: tau
    integer, intent(in) :: n
    integer, intent(in) :: incx
end subroutine
!> Original interface for CLARFG
!> See also: [[mfi_larfg]], [[larfg]].
!> CLARFG generates an elementary Householder reflector.
pure subroutine clarfg(n, alpha, x, incx, tau)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: alpha
    complex(REAL32), intent(inout) :: x(*)
    complex(REAL32), intent(out) :: tau
    integer, intent(in) :: n
    integer, intent(in) :: incx
end subroutine
!> Original interface for ZLARFG
!> See also: [[mfi_larfg]], [[larfg]].
!> ZLARFG generates an elementary Householder reflector.
pure subroutine zlarfg(n, alpha, x, incx, tau)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: alpha
    complex(REAL64), intent(inout) :: x(*)
    complex(REAL64), intent(out) :: tau
    integer, intent(in) :: n
    integer, intent(in) :: incx
end subroutine
end interface
end module

