module f77_lapack_ptsvx
    use iso_fortran_env
    implicit none

!> Generic old style interface for PTSVX.
!> Supports s, d, c, z.
!> See also: [[mfi_ptsvx]], [[sptsvx]], [[dptsvx]], [[cptsvx]], [[zptsvx]].
interface f77_ptsvx
!> Original interface for SPTSVX
!> See also: [[mfi_ptsvx]], [[ptsvx]].
!> SPTSVX solves a positive definite tridiagonal system and also
!> returns the \( L D L^T \) factorization, a reciprocal condition estimate
!> and forward/backward error bounds.
pure subroutine sptsvx(fact, n, nrhs, d, e, df, ef, b, ldb, x, ldx, rcond, &
                         ferr, berr, work, &
                         info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: fact
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    real(REAL32), intent(in) :: d(*)
    real(REAL32), intent(in) :: e(*)
    real(REAL32), intent(in) :: b(ldb,*)
    real(REAL32), intent(inout) :: df(*)
    real(REAL32), intent(inout) :: ef(*)
    real(REAL32), intent(out) :: x(ldx,*)
    real(REAL32), intent(out) :: work(*)
    real(REAL32), intent(out) :: rcond
    real(REAL32), intent(out) :: ferr(*)
    real(REAL32), intent(out) :: berr(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DPTSVX
!> See also: [[mfi_ptsvx]], [[ptsvx]].
!> DPTSVX solves a positive definite tridiagonal system and also
!> returns the \( L D L^T \) factorization, a reciprocal condition estimate
!> and forward/backward error bounds.
pure subroutine dptsvx(fact, n, nrhs, d, e, df, ef, b, ldb, x, ldx, rcond, &
                         ferr, berr, work, &
                         info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: fact
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    real(REAL64), intent(in) :: d(*)
    real(REAL64), intent(in) :: e(*)
    real(REAL64), intent(in) :: b(ldb,*)
    real(REAL64), intent(inout) :: df(*)
    real(REAL64), intent(inout) :: ef(*)
    real(REAL64), intent(out) :: x(ldx,*)
    real(REAL64), intent(out) :: work(*)
    real(REAL64), intent(out) :: rcond
    real(REAL64), intent(out) :: ferr(*)
    real(REAL64), intent(out) :: berr(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for CPTSVX
!> See also: [[mfi_ptsvx]], [[ptsvx]].
!> CPTSVX solves a positive definite tridiagonal system and also
!> returns the \( L D L^T \) factorization, a reciprocal condition estimate
!> and forward/backward error bounds.
pure subroutine cptsvx(fact, n, nrhs, d, e, df, ef, b, ldb, x, ldx, rcond, &
                         ferr, berr, work, &
                         rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: fact
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    real(REAL32), intent(in) :: d(*)
    complex(REAL32), intent(in) :: e(*)
    complex(REAL32), intent(in) :: b(ldb,*)
    real(REAL32), intent(inout) :: df(*)
    complex(REAL32), intent(inout) :: ef(*)
    complex(REAL32), intent(out) :: x(ldx,*)
    complex(REAL32), intent(out) :: work(*)
    real(REAL32), intent(out) :: rcond
    real(REAL32), intent(out) :: ferr(*)
    real(REAL32), intent(out) :: berr(*)
    real(REAL32), intent(out) :: rwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for ZPTSVX
!> See also: [[mfi_ptsvx]], [[ptsvx]].
!> ZPTSVX solves a positive definite tridiagonal system and also
!> returns the \( L D L^T \) factorization, a reciprocal condition estimate
!> and forward/backward error bounds.
pure subroutine zptsvx(fact, n, nrhs, d, e, df, ef, b, ldb, x, ldx, rcond, &
                         ferr, berr, work, &
                         rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: fact
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    real(REAL64), intent(in) :: d(*)
    complex(REAL64), intent(in) :: e(*)
    complex(REAL64), intent(in) :: b(ldb,*)
    real(REAL64), intent(inout) :: df(*)
    complex(REAL64), intent(inout) :: ef(*)
    complex(REAL64), intent(out) :: x(ldx,*)
    complex(REAL64), intent(out) :: work(*)
    real(REAL64), intent(out) :: rcond
    real(REAL64), intent(out) :: ferr(*)
    real(REAL64), intent(out) :: berr(*)
    real(REAL64), intent(out) :: rwork(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

