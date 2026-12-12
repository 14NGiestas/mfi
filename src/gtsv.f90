module f77_lapack_gtsv
    use iso_fortran_env
    implicit none

!> Generic old style interface for GTSV.
!> Supports s, d, c, z.
!> See also: [[mfi_gtsv]], [[sgtsv]], [[dgtsv]], [[cgtsv]], [[zgtsv]].
interface f77_gtsv
!> Original interface for SGTSV
!> See also: [[mfi_gtsv]], [[gtsv]].
!> SGTSV solves a tridiagonal system of linear equations
!> \( A X = B \).
pure subroutine sgtsv(n, nrhs, dl, d, du, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: dl(*)
    real(REAL32), intent(inout) :: d(*)
    real(REAL32), intent(inout) :: du(*)
    real(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for DGTSV
!> See also: [[mfi_gtsv]], [[gtsv]].
!> DGTSV solves a tridiagonal system of linear equations
!> \( A X = B \).
pure subroutine dgtsv(n, nrhs, dl, d, du, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: dl(*)
    real(REAL64), intent(inout) :: d(*)
    real(REAL64), intent(inout) :: du(*)
    real(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for CGTSV
!> See also: [[mfi_gtsv]], [[gtsv]].
!> CGTSV solves a tridiagonal system of linear equations
!> \( A X = B \).
pure subroutine cgtsv(n, nrhs, dl, d, du, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: dl(*)
    complex(REAL32), intent(inout) :: d(*)
    complex(REAL32), intent(inout) :: du(*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for ZGTSV
!> See also: [[mfi_gtsv]], [[gtsv]].
!> ZGTSV solves a tridiagonal system of linear equations
!> \( A X = B \).
pure subroutine zgtsv(n, nrhs, dl, d, du, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: dl(*)
    complex(REAL64), intent(inout) :: d(*)
    complex(REAL64), intent(inout) :: du(*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
end interface
end module

