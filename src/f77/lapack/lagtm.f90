module f77_lapack_lagtm
    use iso_fortran_env
    implicit none

!> Generic old style interface for LAGTM.
!> Supports s, d, c, z.
!> See also: [[mfi_lagtm]], [[slagtm]], [[dlagtm]], [[clagtm]], [[zlagtm]].
interface f77_lagtm
!> Original interface for SLAGTM
!> See also: [[mfi_lagtm]], [[lagtm]].
!> SLAGTM performs a matrix-matrix product with a tridiagonal matrix.
pure subroutine slagtm(trans, n, nrhs, alpha, dl, d, du, x, ldx, beta, b, ldb)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: trans
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldx
    integer, intent(in) :: ldb
    real(REAL32), intent(in) :: alpha
    real(REAL32), intent(in) :: beta
    real(REAL32), intent(in) :: dl(*)
    real(REAL32), intent(in) :: d(*)
    real(REAL32), intent(in) :: du(*)
    real(REAL32), intent(in) :: x(ldx,*)
    real(REAL32), intent(inout) :: b(ldb,*)
end subroutine
!> Original interface for DLAGTM
!> See also: [[mfi_lagtm]], [[lagtm]].
!> DLAGTM performs a matrix-matrix product with a tridiagonal matrix.
pure subroutine dlagtm(trans, n, nrhs, alpha, dl, d, du, x, ldx, beta, b, ldb)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: trans
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldx
    integer, intent(in) :: ldb
    real(REAL64), intent(in) :: alpha
    real(REAL64), intent(in) :: beta
    real(REAL64), intent(in) :: dl(*)
    real(REAL64), intent(in) :: d(*)
    real(REAL64), intent(in) :: du(*)
    real(REAL64), intent(in) :: x(ldx,*)
    real(REAL64), intent(inout) :: b(ldb,*)
end subroutine
!> Original interface for CLAGTM
!> See also: [[mfi_lagtm]], [[lagtm]].
!> CLAGTM performs a matrix-matrix product with a tridiagonal matrix.
pure subroutine clagtm(trans, n, nrhs, alpha, dl, d, du, x, ldx, beta, b, ldb)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: trans
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldx
    integer, intent(in) :: ldb
    real(REAL32), intent(in) :: alpha
    real(REAL32), intent(in) :: beta
    complex(REAL32), intent(in) :: dl(*)
    complex(REAL32), intent(in) :: d(*)
    complex(REAL32), intent(in) :: du(*)
    complex(REAL32), intent(in) :: x(ldx,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
end subroutine
!> Original interface for ZLAGTM
!> See also: [[mfi_lagtm]], [[lagtm]].
!> ZLAGTM performs a matrix-matrix product with a tridiagonal matrix.
pure subroutine zlagtm(trans, n, nrhs, alpha, dl, d, du, x, ldx, beta, b, ldb)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: trans
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldx
    integer, intent(in) :: ldb
    real(REAL64), intent(in) :: alpha
    real(REAL64), intent(in) :: beta
    complex(REAL64), intent(in) :: dl(*)
    complex(REAL64), intent(in) :: d(*)
    complex(REAL64), intent(in) :: du(*)
    complex(REAL64), intent(in) :: x(ldx,*)
    complex(REAL64), intent(inout) :: b(ldb,*)
end subroutine
end interface
end module

