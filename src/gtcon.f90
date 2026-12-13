module f77_lapack_gtcon
    use iso_fortran_env
    implicit none

!> Generic old style interface for GTCON.
!> Supports s, d, c, z.
!> See also: [[mfi_gtcon]], [[sgtcon]], [[dgtcon]], [[cgtcon]], [[zgtcon]].
interface f77_gtcon
!> Original interface for SGTCON
!> See also: [[mfi_gtcon]], [[gtcon]].
!> SGTCON estimates the reciprocal condition number of a general
!> tridiagonal matrix.
pure subroutine sgtcon(norm, n, dl, d, du, du2, ipiv, anorm, rcond, work, iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: norm
    real(REAL32), intent(in) :: dl(*)
    real(REAL32), intent(in) :: d(*)
    real(REAL32), intent(in) :: du(*)
    real(REAL32), intent(in) :: du2(*)
    integer, intent(in) :: ipiv(*)
    real(REAL32), intent(in) :: anorm
    real(REAL32), intent(out) :: rcond
    real(REAL32), intent(inout) :: work(*)
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for DGTCON
!> See also: [[mfi_gtcon]], [[gtcon]].
!> DGTCON estimates the reciprocal condition number of a general
!> tridiagonal matrix.
pure subroutine dgtcon(norm, n, dl, d, du, du2, ipiv, anorm, rcond, work, iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: norm
    real(REAL64), intent(in) :: dl(*)
    real(REAL64), intent(in) :: d(*)
    real(REAL64), intent(in) :: du(*)
    real(REAL64), intent(in) :: du2(*)
    integer, intent(in) :: ipiv(*)
    real(REAL64), intent(in) :: anorm
    real(REAL64), intent(out) :: rcond
    real(REAL64), intent(inout) :: work(*)
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for CGTCON
!> See also: [[mfi_gtcon]], [[gtcon]].
!> CGTCON estimates the reciprocal condition number of a general
!> tridiagonal matrix.
pure subroutine cgtcon(norm, n, dl, d, du, du2, ipiv, anorm, rcond, work, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: norm
    complex(REAL32), intent(in) :: dl(*)
    complex(REAL32), intent(in) :: d(*)
    complex(REAL32), intent(in) :: du(*)
    complex(REAL32), intent(in) :: du2(*)
    integer, intent(in) :: ipiv(*)
    real(REAL32), intent(in) :: anorm
    real(REAL32), intent(out) :: rcond
    complex(REAL32), intent(inout) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for ZGTCON
!> See also: [[mfi_gtcon]], [[gtcon]].
!> ZGTCON estimates the reciprocal condition number of a general
!> tridiagonal matrix.
pure subroutine zgtcon(norm, n, dl, d, du, du2, ipiv, anorm, rcond, work, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: norm
    complex(REAL64), intent(in) :: dl(*)
    complex(REAL64), intent(in) :: d(*)
    complex(REAL64), intent(in) :: du(*)
    complex(REAL64), intent(in) :: du2(*)
    integer, intent(in) :: ipiv(*)
    real(REAL64), intent(in) :: anorm
    real(REAL64), intent(out) :: rcond
    complex(REAL64), intent(inout) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
end interface
end module

