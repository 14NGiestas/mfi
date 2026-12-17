module f77_lapack_sysvx
    use iso_fortran_env
    implicit none

!> Generic old style interface for SYSVX.
!> Supports s, d, c, z.
!> See also: [[mfi_sysvx]], [[ssysvx]], [[dsysvx]], [[csysvx]], [[zsysvx]].
interface f77_sysvx
!> Original interface for SSYSVX
!> See also: [[mfi_sysvx]], [[sysvx]].
!> SSYSVX solves a symmetric (or complex symmetric) linear system
!> \( A X = B \) and also returns the diagonal pivoting factorization, a
!> reciprocal condition estimate and forward/backward error bounds.
pure subroutine ssysvx(fact, uplo, n, nrhs, a, lda, af, ldaf, ipiv, b, ldb, &
                         x, ldx, rcond, ferr, berr, work, lwork, &
                         iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: fact
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldaf
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    integer, intent(in) :: lwork
    real(REAL32), intent(in) :: a(lda,*)
    real(REAL32), intent(in) :: b(ldb,*)
    real(REAL32), intent(inout) :: af(ldaf,*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: x(ldx,*)
    integer, intent(inout) :: ipiv(*)
    real(REAL32), intent(out) :: rcond
    real(REAL32), intent(out) :: ferr(*)
    real(REAL32), intent(out) :: berr(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DSYSVX
!> See also: [[mfi_sysvx]], [[sysvx]].
!> DSYSVX solves a symmetric (or complex symmetric) linear system
!> \( A X = B \) and also returns the diagonal pivoting factorization, a
!> reciprocal condition estimate and forward/backward error bounds.
pure subroutine dsysvx(fact, uplo, n, nrhs, a, lda, af, ldaf, ipiv, b, ldb, &
                         x, ldx, rcond, ferr, berr, work, lwork, &
                         iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: fact
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldaf
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    integer, intent(in) :: lwork
    real(REAL64), intent(in) :: a(lda,*)
    real(REAL64), intent(in) :: b(ldb,*)
    real(REAL64), intent(inout) :: af(ldaf,*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: x(ldx,*)
    integer, intent(inout) :: ipiv(*)
    real(REAL64), intent(out) :: rcond
    real(REAL64), intent(out) :: ferr(*)
    real(REAL64), intent(out) :: berr(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for CSYSVX
!> See also: [[mfi_sysvx]], [[sysvx]].
!> CSYSVX solves a symmetric (or complex symmetric) linear system
!> \( A X = B \) and also returns the diagonal pivoting factorization, a
!> reciprocal condition estimate and forward/backward error bounds.
pure subroutine csysvx(fact, uplo, n, nrhs, a, lda, af, ldaf, ipiv, b, ldb, &
                         x, ldx, rcond, ferr, berr, work, lwork, &
                         rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: fact
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldaf
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    integer, intent(in) :: lwork
    complex(REAL32), intent(in) :: a(lda,*)
    complex(REAL32), intent(in) :: b(ldb,*)
    complex(REAL32), intent(inout) :: af(ldaf,*)
    complex(REAL32), intent(inout) :: work(*)
    complex(REAL32), intent(out) :: x(ldx,*)
    integer, intent(inout) :: ipiv(*)
    real(REAL32), intent(out) :: rcond
    real(REAL32), intent(out) :: ferr(*)
    real(REAL32), intent(out) :: berr(*)
    real(REAL32), intent(out) :: rwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for ZSYSVX
!> See also: [[mfi_sysvx]], [[sysvx]].
!> ZSYSVX solves a symmetric (or complex symmetric) linear system
!> \( A X = B \) and also returns the diagonal pivoting factorization, a
!> reciprocal condition estimate and forward/backward error bounds.
pure subroutine zsysvx(fact, uplo, n, nrhs, a, lda, af, ldaf, ipiv, b, ldb, &
                         x, ldx, rcond, ferr, berr, work, lwork, &
                         rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: fact
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldaf
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    integer, intent(in) :: lwork
    complex(REAL64), intent(in) :: a(lda,*)
    complex(REAL64), intent(in) :: b(ldb,*)
    complex(REAL64), intent(inout) :: af(ldaf,*)
    complex(REAL64), intent(inout) :: work(*)
    complex(REAL64), intent(out) :: x(ldx,*)
    integer, intent(inout) :: ipiv(*)
    real(REAL64), intent(out) :: rcond
    real(REAL64), intent(out) :: ferr(*)
    real(REAL64), intent(out) :: berr(*)
    real(REAL64), intent(out) :: rwork(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

