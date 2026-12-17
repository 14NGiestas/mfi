module f77_lapack_gesvx
    use iso_fortran_env
    implicit none

!> Generic old style interface for GESVX.
!> Supports s, d, c, z.
!> See also: [[mfi_gesvx]], [[sgesvx]], [[dgesvx]], [[cgesvx]], [[zgesvx]].
interface f77_gesvx
!> Original interface for SGESVX
!> See also: [[mfi_gesvx]], [[gesvx]].
!> SGESVX solves a general linear system \( A X = B \) and also
!> returns the equilibrated LU factorization, a reciprocal condition
!> estimate and forward/backward error bounds for the solution.
pure subroutine sgesvx(fact, trans, n, nrhs, a, lda, af, ldaf, ipiv, equed, &
                         r, c, b, ldb, x, ldx, rcond, ferr, berr, work, &
                         iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: fact
    character, intent(in) :: trans
    character, intent(inout) :: equed
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldaf
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: af(ldaf,*)
    real(REAL32), intent(inout) :: b(ldb,*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: x(ldx,*)
    integer, intent(inout) :: ipiv(*)
    real(REAL32), intent(inout) :: r(*)
    real(REAL32), intent(inout) :: c(*)
    real(REAL32), intent(out) :: rcond
    real(REAL32), intent(out) :: ferr(*)
    real(REAL32), intent(out) :: berr(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DGESVX
!> See also: [[mfi_gesvx]], [[gesvx]].
!> DGESVX solves a general linear system \( A X = B \) and also
!> returns the equilibrated LU factorization, a reciprocal condition
!> estimate and forward/backward error bounds for the solution.
pure subroutine dgesvx(fact, trans, n, nrhs, a, lda, af, ldaf, ipiv, equed, &
                         r, c, b, ldb, x, ldx, rcond, ferr, berr, work, &
                         iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: fact
    character, intent(in) :: trans
    character, intent(inout) :: equed
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldaf
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: af(ldaf,*)
    real(REAL64), intent(inout) :: b(ldb,*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: x(ldx,*)
    integer, intent(inout) :: ipiv(*)
    real(REAL64), intent(inout) :: r(*)
    real(REAL64), intent(inout) :: c(*)
    real(REAL64), intent(out) :: rcond
    real(REAL64), intent(out) :: ferr(*)
    real(REAL64), intent(out) :: berr(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for CGESVX
!> See also: [[mfi_gesvx]], [[gesvx]].
!> CGESVX solves a general linear system \( A X = B \) and also
!> returns the equilibrated LU factorization, a reciprocal condition
!> estimate and forward/backward error bounds for the solution.
pure subroutine cgesvx(fact, trans, n, nrhs, a, lda, af, ldaf, ipiv, equed, &
                         r, c, b, ldb, x, ldx, rcond, ferr, berr, work, &
                         rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: fact
    character, intent(in) :: trans
    character, intent(inout) :: equed
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldaf
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: af(ldaf,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    complex(REAL32), intent(inout) :: work(*)
    complex(REAL32), intent(out) :: x(ldx,*)
    integer, intent(inout) :: ipiv(*)
    real(REAL32), intent(inout) :: r(*)
    real(REAL32), intent(inout) :: c(*)
    real(REAL32), intent(out) :: rcond
    real(REAL32), intent(out) :: ferr(*)
    real(REAL32), intent(out) :: berr(*)
    real(REAL32), intent(out) :: rwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for ZGESVX
!> See also: [[mfi_gesvx]], [[gesvx]].
!> ZGESVX solves a general linear system \( A X = B \) and also
!> returns the equilibrated LU factorization, a reciprocal condition
!> estimate and forward/backward error bounds for the solution.
pure subroutine zgesvx(fact, trans, n, nrhs, a, lda, af, ldaf, ipiv, equed, &
                         r, c, b, ldb, x, ldx, rcond, ferr, berr, work, &
                         rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: fact
    character, intent(in) :: trans
    character, intent(inout) :: equed
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldaf
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: af(ldaf,*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    complex(REAL64), intent(inout) :: work(*)
    complex(REAL64), intent(out) :: x(ldx,*)
    integer, intent(inout) :: ipiv(*)
    real(REAL64), intent(inout) :: r(*)
    real(REAL64), intent(inout) :: c(*)
    real(REAL64), intent(out) :: rcond
    real(REAL64), intent(out) :: ferr(*)
    real(REAL64), intent(out) :: berr(*)
    real(REAL64), intent(out) :: rwork(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

