module f77_lapack_spsvx
    use iso_fortran_env
    implicit none

!> Generic old style interface for SPSVX.
!> Supports s, d, c, z.
!> See also: [[mfi_spsvx]], [[sspsvx]], [[dspsvx]], [[cspsvx]], [[zspsvx]].
interface f77_spsvx
!> Original interface for SSPSVX
!> See also: [[mfi_spsvx]], [[spsvx]].
!> SSPSVX solves a symmetric linear system in packed storage
!> \( A X = B \) and also returns the diagonal pivoting factorization, a
!> reciprocal condition estimate and forward/backward error bounds.
pure subroutine sspsvx(fact, uplo, n, nrhs, ap, afp, ipiv, b, ldb, x, ldx, &
                         rcond, ferr, berr, work, &
                         iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: fact
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    real(REAL32), intent(in) :: ap(*)
    real(REAL32), intent(in) :: b(ldb,*)
    real(REAL32), intent(inout) :: afp(*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: x(ldx,*)
    integer, intent(inout) :: ipiv(*)
    real(REAL32), intent(out) :: rcond
    real(REAL32), intent(out) :: ferr(*)
    real(REAL32), intent(out) :: berr(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DSPSVX
!> See also: [[mfi_spsvx]], [[spsvx]].
!> DSPSVX solves a symmetric linear system in packed storage
!> \( A X = B \) and also returns the diagonal pivoting factorization, a
!> reciprocal condition estimate and forward/backward error bounds.
pure subroutine dspsvx(fact, uplo, n, nrhs, ap, afp, ipiv, b, ldb, x, ldx, &
                         rcond, ferr, berr, work, &
                         iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: fact
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    real(REAL64), intent(in) :: ap(*)
    real(REAL64), intent(in) :: b(ldb,*)
    real(REAL64), intent(inout) :: afp(*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: x(ldx,*)
    integer, intent(inout) :: ipiv(*)
    real(REAL64), intent(out) :: rcond
    real(REAL64), intent(out) :: ferr(*)
    real(REAL64), intent(out) :: berr(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for CSPSVX
!> See also: [[mfi_spsvx]], [[spsvx]].
!> CSPSVX solves a symmetric linear system in packed storage
!> \( A X = B \) and also returns the diagonal pivoting factorization, a
!> reciprocal condition estimate and forward/backward error bounds.
pure subroutine cspsvx(fact, uplo, n, nrhs, ap, afp, ipiv, b, ldb, x, ldx, &
                         rcond, ferr, berr, work, &
                         rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: fact
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    complex(REAL32), intent(in) :: ap(*)
    complex(REAL32), intent(in) :: b(ldb,*)
    complex(REAL32), intent(inout) :: afp(*)
    complex(REAL32), intent(inout) :: work(*)
    complex(REAL32), intent(out) :: x(ldx,*)
    integer, intent(inout) :: ipiv(*)
    real(REAL32), intent(out) :: rcond
    real(REAL32), intent(out) :: ferr(*)
    real(REAL32), intent(out) :: berr(*)
    real(REAL32), intent(out) :: rwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for ZSPSVX
!> See also: [[mfi_spsvx]], [[spsvx]].
!> ZSPSVX solves a symmetric linear system in packed storage
!> \( A X = B \) and also returns the diagonal pivoting factorization, a
!> reciprocal condition estimate and forward/backward error bounds.
pure subroutine zspsvx(fact, uplo, n, nrhs, ap, afp, ipiv, b, ldb, x, ldx, &
                         rcond, ferr, berr, work, &
                         rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: fact
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    complex(REAL64), intent(in) :: ap(*)
    complex(REAL64), intent(in) :: b(ldb,*)
    complex(REAL64), intent(inout) :: afp(*)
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

