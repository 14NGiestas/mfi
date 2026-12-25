module f77_lapack_gerfs
    use iso_fortran_env
    implicit none

!> Generic old style interface for GERFS.
!> Supports s, d, c, z.
!> See also: [[mfi_gerfs]], [[sgerfs]], [[dgerfs]], [[cgerfs]], [[zgerfs]].
interface f77_gerfs
!> Original interface for SGERFS
!> See also: [[mfi_gerfs]], [[gerfs]].
!> SGERFS refines the solution of a general linear system and
!> provides error bounds.
pure subroutine sgerfs(trans, n, nrhs, a, lda, af, ldaf, ipiv, b, ldb, x, ldx, ferr, berr, work, iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: trans
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldaf
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    real(REAL32), intent(in) :: a(lda,*)
    real(REAL32), intent(in) :: af(ldaf,*)
    real(REAL32), intent(in) :: b(ldb,*)
    integer, intent(in) :: ipiv(*)
    real(REAL32), intent(inout) :: x(ldx,*)
    real(REAL32), intent(out) :: ferr(*)
    real(REAL32), intent(out) :: berr(*)
    real(REAL32), intent(out) :: work(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DGERFS
!> See also: [[mfi_gerfs]], [[gerfs]].
!> DGERFS refines the solution of a general linear system and
!> provides error bounds.
pure subroutine dgerfs(trans, n, nrhs, a, lda, af, ldaf, ipiv, b, ldb, x, ldx, ferr, berr, work, iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: trans
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldaf
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    real(REAL64), intent(in) :: a(lda,*)
    real(REAL64), intent(in) :: af(ldaf,*)
    real(REAL64), intent(in) :: b(ldb,*)
    integer, intent(in) :: ipiv(*)
    real(REAL64), intent(inout) :: x(ldx,*)
    real(REAL64), intent(out) :: ferr(*)
    real(REAL64), intent(out) :: berr(*)
    real(REAL64), intent(out) :: work(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for CGERFS
!> See also: [[mfi_gerfs]], [[gerfs]].
!> CGERFS refines the solution of a general linear system and
!> provides error bounds.
pure subroutine cgerfs(trans, n, nrhs, a, lda, af, ldaf, ipiv, b, ldb, x, ldx, ferr, berr, work, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: trans
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldaf
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    complex(REAL32), intent(in) :: a(lda,*)
    complex(REAL32), intent(in) :: af(ldaf,*)
    complex(REAL32), intent(in) :: b(ldb,*)
    integer, intent(in) :: ipiv(*)
    complex(REAL32), intent(inout) :: x(ldx,*)
    real(REAL32), intent(out) :: ferr(*)
    real(REAL32), intent(out) :: berr(*)
    complex(REAL32), intent(out) :: work(*)
    real(REAL32), intent(out) :: rwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for ZGERFS
!> See also: [[mfi_gerfs]], [[gerfs]].
!> ZGERFS refines the solution of a general linear system and
!> provides error bounds.
pure subroutine zgerfs(trans, n, nrhs, a, lda, af, ldaf, ipiv, b, ldb, x, ldx, ferr, berr, work, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: trans
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldaf
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    complex(REAL64), intent(in) :: a(lda,*)
    complex(REAL64), intent(in) :: af(ldaf,*)
    complex(REAL64), intent(in) :: b(ldb,*)
    integer, intent(in) :: ipiv(*)
    complex(REAL64), intent(inout) :: x(ldx,*)
    real(REAL64), intent(out) :: ferr(*)
    real(REAL64), intent(out) :: berr(*)
    complex(REAL64), intent(out) :: work(*)
    real(REAL64), intent(out) :: rwork(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

