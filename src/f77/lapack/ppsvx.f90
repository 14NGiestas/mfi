module f77_lapack_ppsvx
    use iso_fortran_env
    implicit none

!> Generic old style interface for PPSVX.
!> Supports s, d, c, z.
!> See also: [[mfi_ppsvx]], [[sppsvx]], [[dppsvx]], [[cppsvx]], [[zppsvx]].
interface f77_ppsvx
!> Original interface for SPPSVX
!> See also: [[mfi_ppsvx]], [[ppsvx]].
!> SPPSVX solves a positive definite linear system in packed
!> storage \( A X = B \) and also returns the equilibrated Cholesky
!> factorization, a reciprocal condition estimate and forward/backward
!> error bounds.
pure subroutine sppsvx(fact, uplo, n, nrhs, ap, afp, equed, s, b, ldb, &
                         x, ldx, rcond, ferr, berr, work, &
                         iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: fact
    character, intent(in) :: uplo
    character, intent(inout) :: equed
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    real(REAL32), intent(inout) :: ap(*)
    real(REAL32), intent(inout) :: afp(*)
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
!> Original interface for DPPSVX
!> See also: [[mfi_ppsvx]], [[ppsvx]].
!> DPPSVX solves a positive definite linear system in packed
!> storage \( A X = B \) and also returns the equilibrated Cholesky
!> factorization, a reciprocal condition estimate and forward/backward
!> error bounds.
pure subroutine dppsvx(fact, uplo, n, nrhs, ap, afp, equed, s, b, ldb, &
                         x, ldx, rcond, ferr, berr, work, &
                         iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: fact
    character, intent(in) :: uplo
    character, intent(inout) :: equed
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    real(REAL64), intent(inout) :: ap(*)
    real(REAL64), intent(inout) :: afp(*)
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
!> Original interface for CPPSVX
!> See also: [[mfi_ppsvx]], [[ppsvx]].
!> CPPSVX solves a positive definite linear system in packed
!> storage \( A X = B \) and also returns the equilibrated Cholesky
!> factorization, a reciprocal condition estimate and forward/backward
!> error bounds.
pure subroutine cppsvx(fact, uplo, n, nrhs, ap, afp, equed, s, b, ldb, &
                         x, ldx, rcond, ferr, berr, work, &
                         rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: fact
    character, intent(in) :: uplo
    character, intent(inout) :: equed
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    complex(REAL32), intent(inout) :: ap(*)
    complex(REAL32), intent(inout) :: afp(*)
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
!> Original interface for ZPPSVX
!> See also: [[mfi_ppsvx]], [[ppsvx]].
!> ZPPSVX solves a positive definite linear system in packed
!> storage \( A X = B \) and also returns the equilibrated Cholesky
!> factorization, a reciprocal condition estimate and forward/backward
!> error bounds.
pure subroutine zppsvx(fact, uplo, n, nrhs, ap, afp, equed, s, b, ldb, &
                         x, ldx, rcond, ferr, berr, work, &
                         rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: fact
    character, intent(in) :: uplo
    character, intent(inout) :: equed
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    complex(REAL64), intent(inout) :: ap(*)
    complex(REAL64), intent(inout) :: afp(*)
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

