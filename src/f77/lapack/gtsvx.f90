module f77_lapack_gtsvx
    use iso_fortran_env
    implicit none

!> Generic old style interface for GTSVX.
!> Supports s, d, c, z.
!> See also: [[mfi_gtsvx]], [[sgtsvx]], [[dgtsvx]], [[cgtsvx]], [[zgtsvx]].
interface f77_gtsvx
!> Original interface for SGTSVX
!> See also: [[mfi_gtsvx]], [[gtsvx]].
!> SGTSVX solves a general tridiagonal system and also returns the
!> LU factorization, a reciprocal condition estimate and forward/backward
!> error bounds.
pure subroutine sgtsvx(fact, trans, n, nrhs, dl, d, du, dlf, df, duf, du2, &
                         ipiv, b, ldb, x, ldx, rcond, ferr, berr, work, &
                         iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: fact
    character, intent(in) :: trans
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    real(REAL32), intent(in) :: dl(*)
    real(REAL32), intent(in) :: d(*)
    real(REAL32), intent(in) :: du(*)
    real(REAL32), intent(in) :: b(ldb,*)
    real(REAL32), intent(inout) :: dlf(*)
    real(REAL32), intent(inout) :: df(*)
    real(REAL32), intent(inout) :: duf(*)
    real(REAL32), intent(inout) :: du2(*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: x(ldx,*)
    integer, intent(inout) :: ipiv(*)
    real(REAL32), intent(out) :: rcond
    real(REAL32), intent(out) :: ferr(*)
    real(REAL32), intent(out) :: berr(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DGTSVX
!> See also: [[mfi_gtsvx]], [[gtsvx]].
!> DGTSVX solves a general tridiagonal system and also returns the
!> LU factorization, a reciprocal condition estimate and forward/backward
!> error bounds.
pure subroutine dgtsvx(fact, trans, n, nrhs, dl, d, du, dlf, df, duf, du2, &
                         ipiv, b, ldb, x, ldx, rcond, ferr, berr, work, &
                         iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: fact
    character, intent(in) :: trans
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    real(REAL64), intent(in) :: dl(*)
    real(REAL64), intent(in) :: d(*)
    real(REAL64), intent(in) :: du(*)
    real(REAL64), intent(in) :: b(ldb,*)
    real(REAL64), intent(inout) :: dlf(*)
    real(REAL64), intent(inout) :: df(*)
    real(REAL64), intent(inout) :: duf(*)
    real(REAL64), intent(inout) :: du2(*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: x(ldx,*)
    integer, intent(inout) :: ipiv(*)
    real(REAL64), intent(out) :: rcond
    real(REAL64), intent(out) :: ferr(*)
    real(REAL64), intent(out) :: berr(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for CGTSVX
!> See also: [[mfi_gtsvx]], [[gtsvx]].
!> CGTSVX solves a general tridiagonal system and also returns the
!> LU factorization, a reciprocal condition estimate and forward/backward
!> error bounds.
pure subroutine cgtsvx(fact, trans, n, nrhs, dl, d, du, dlf, df, duf, du2, &
                         ipiv, b, ldb, x, ldx, rcond, ferr, berr, work, &
                         rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: fact
    character, intent(in) :: trans
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    complex(REAL32), intent(in) :: dl(*)
    complex(REAL32), intent(in) :: d(*)
    complex(REAL32), intent(in) :: du(*)
    complex(REAL32), intent(in) :: b(ldb,*)
    complex(REAL32), intent(inout) :: dlf(*)
    complex(REAL32), intent(inout) :: df(*)
    complex(REAL32), intent(inout) :: duf(*)
    complex(REAL32), intent(inout) :: du2(*)
    complex(REAL32), intent(inout) :: work(*)
    complex(REAL32), intent(out) :: x(ldx,*)
    integer, intent(inout) :: ipiv(*)
    real(REAL32), intent(out) :: rcond
    real(REAL32), intent(out) :: ferr(*)
    real(REAL32), intent(out) :: berr(*)
    real(REAL32), intent(out) :: rwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for ZGTSVX
!> See also: [[mfi_gtsvx]], [[gtsvx]].
!> ZGTSVX solves a general tridiagonal system and also returns the
!> LU factorization, a reciprocal condition estimate and forward/backward
!> error bounds.
pure subroutine zgtsvx(fact, trans, n, nrhs, dl, d, du, dlf, df, duf, du2, &
                         ipiv, b, ldb, x, ldx, rcond, ferr, berr, work, &
                         rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: fact
    character, intent(in) :: trans
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    complex(REAL64), intent(in) :: dl(*)
    complex(REAL64), intent(in) :: d(*)
    complex(REAL64), intent(in) :: du(*)
    complex(REAL64), intent(in) :: b(ldb,*)
    complex(REAL64), intent(inout) :: dlf(*)
    complex(REAL64), intent(inout) :: df(*)
    complex(REAL64), intent(inout) :: duf(*)
    complex(REAL64), intent(inout) :: du2(*)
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

