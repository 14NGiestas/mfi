module f77_lapack_posvx
    use iso_fortran_env
    implicit none

!> Generic old style interface for POSVX.
!> Supports s, d, c, z.
!> See also: [[mfi_posvx]], [[sposvx]], [[dposvx]], [[cposvx]], [[zposvx]].
interface f77_posvx
!> Original interface for SPOSVX
!> See also: [[mfi_posvx]], [[posvx]].
!> SPOSVX solves a symmetric/Hermitian positive definite linear
!> system \( A X = B \) and also returns the equilibrated Cholesky
!> factorization, a reciprocal condition estimate and forward/backward
!> error bounds.
pure subroutine sposvx(fact, uplo, n, nrhs, a, lda, af, ldaf, equed, s, b, ldb, &
                         x, ldx, rcond, ferr, berr, work, &
                         iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: fact
    character, intent(in) :: uplo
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
    real(REAL32), intent(inout) :: s(*)
    real(REAL32), intent(out) :: rcond
    real(REAL32), intent(out) :: ferr(*)
    real(REAL32), intent(out) :: berr(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DPOSVX
!> See also: [[mfi_posvx]], [[posvx]].
!> DPOSVX solves a symmetric/Hermitian positive definite linear
!> system \( A X = B \) and also returns the equilibrated Cholesky
!> factorization, a reciprocal condition estimate and forward/backward
!> error bounds.
pure subroutine dposvx(fact, uplo, n, nrhs, a, lda, af, ldaf, equed, s, b, ldb, &
                         x, ldx, rcond, ferr, berr, work, &
                         iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: fact
    character, intent(in) :: uplo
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
    real(REAL64), intent(inout) :: s(*)
    real(REAL64), intent(out) :: rcond
    real(REAL64), intent(out) :: ferr(*)
    real(REAL64), intent(out) :: berr(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for CPOSVX
!> See also: [[mfi_posvx]], [[posvx]].
!> CPOSVX solves a symmetric/Hermitian positive definite linear
!> system \( A X = B \) and also returns the equilibrated Cholesky
!> factorization, a reciprocal condition estimate and forward/backward
!> error bounds.
pure subroutine cposvx(fact, uplo, n, nrhs, a, lda, af, ldaf, equed, s, b, ldb, &
                         x, ldx, rcond, ferr, berr, work, &
                         rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: fact
    character, intent(in) :: uplo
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
    real(REAL32), intent(inout) :: s(*)
    real(REAL32), intent(out) :: rcond
    real(REAL32), intent(out) :: ferr(*)
    real(REAL32), intent(out) :: berr(*)
    real(REAL32), intent(out) :: rwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for ZPOSVX
!> See also: [[mfi_posvx]], [[posvx]].
!> ZPOSVX solves a symmetric/Hermitian positive definite linear
!> system \( A X = B \) and also returns the equilibrated Cholesky
!> factorization, a reciprocal condition estimate and forward/backward
!> error bounds.
pure subroutine zposvx(fact, uplo, n, nrhs, a, lda, af, ldaf, equed, s, b, ldb, &
                         x, ldx, rcond, ferr, berr, work, &
                         rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: fact
    character, intent(in) :: uplo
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
    real(REAL64), intent(inout) :: s(*)
    real(REAL64), intent(out) :: rcond
    real(REAL64), intent(out) :: ferr(*)
    real(REAL64), intent(out) :: berr(*)
    real(REAL64), intent(out) :: rwork(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

