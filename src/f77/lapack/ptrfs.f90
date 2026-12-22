module f77_lapack_ptrfs
    use iso_fortran_env
    implicit none

!> Generic old style interface for PTRFS.
!> Supports s, d, c, z.
!> See also: [[mfi_ptrfs]], [[sptrfs]], [[dptrfs]], [[cptrfs]], [[zptrfs]].
interface f77_ptrfs
!> Original interface for SPTRFS
!> See also: [[mfi_ptrfs]], [[ptrfs]].
!> SPTRFS refines the solution of a positive definite
!> tridiagonal system and computes error bounds.
pure subroutine sptrfs(n, nrhs, d, e, df, ef, b, ldb, x, ldx, ferr, berr, work, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: d(*)
    real(REAL32), intent(in) :: df(*)
    real(REAL32), intent(in) :: e(*)
    real(REAL32), intent(in) :: ef(*)
    real(REAL32), intent(in) :: b(ldb,*)
    real(REAL32), intent(inout) :: x(ldx,*)
    real(REAL32), intent(out) :: work(*)
    real(REAL32), intent(out) :: ferr(*)
    real(REAL32), intent(out) :: berr(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
end subroutine
!> Original interface for DPTRFS
!> See also: [[mfi_ptrfs]], [[ptrfs]].
!> DPTRFS refines the solution of a positive definite
!> tridiagonal system and computes error bounds.
pure subroutine dptrfs(n, nrhs, d, e, df, ef, b, ldb, x, ldx, ferr, berr, work, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: d(*)
    real(REAL64), intent(in) :: df(*)
    real(REAL64), intent(in) :: e(*)
    real(REAL64), intent(in) :: ef(*)
    real(REAL64), intent(in) :: b(ldb,*)
    real(REAL64), intent(inout) :: x(ldx,*)
    real(REAL64), intent(out) :: work(*)
    real(REAL64), intent(out) :: ferr(*)
    real(REAL64), intent(out) :: berr(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
end subroutine
!> Original interface for CPTRFS
!> See also: [[mfi_ptrfs]], [[ptrfs]].
!> CPTRFS refines the solution of a positive definite
!> tridiagonal system and computes error bounds.
pure subroutine cptrfs(uplo, n, nrhs, d, e, df, ef, b, ldb, x, ldx, ferr, berr, work, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    real(REAL32), intent(in) :: d(*)
    real(REAL32), intent(in) :: df(*)
    complex(REAL32), intent(in) :: e(*)
    complex(REAL32), intent(in) :: ef(*)
    complex(REAL32), intent(in) :: b(ldb,*)
    complex(REAL32), intent(inout) :: x(ldx,*)
    complex(REAL32), intent(out) :: work(*)
    real(REAL32), intent(out) :: ferr(*)
    real(REAL32), intent(out) :: berr(*)
    real(REAL32), intent(out) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
end subroutine
!> Original interface for ZPTRFS
!> See also: [[mfi_ptrfs]], [[ptrfs]].
!> ZPTRFS refines the solution of a positive definite
!> tridiagonal system and computes error bounds.
pure subroutine zptrfs(uplo, n, nrhs, d, e, df, ef, b, ldb, x, ldx, ferr, berr, work, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    real(REAL64), intent(in) :: d(*)
    real(REAL64), intent(in) :: df(*)
    complex(REAL64), intent(in) :: e(*)
    complex(REAL64), intent(in) :: ef(*)
    complex(REAL64), intent(in) :: b(ldb,*)
    complex(REAL64), intent(inout) :: x(ldx,*)
    complex(REAL64), intent(out) :: work(*)
    real(REAL64), intent(out) :: ferr(*)
    real(REAL64), intent(out) :: berr(*)
    real(REAL64), intent(out) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
end subroutine
end interface
end module

