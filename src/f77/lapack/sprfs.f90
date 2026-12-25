module f77_lapack_sprfs
    use iso_fortran_env
    implicit none

!> Generic old style interface for SPRFS.
!> Supports s, d.
!> See also: [[mfi_sprfs]], [[ssprfs]], [[dsprfs]].
interface f77_sprfs
!> Original interface for SSPRFS
!> See also: [[mfi_sprfs]], [[sprfs]].
!> SSPRFS refines the solution of a symmetric/Hermitian
!> indefinite system in packed storage and provides error bounds.
pure subroutine ssprfs(uplo, n, nrhs, ap, afp, ipiv, b, ldb, x, ldx, ferr, berr, work, iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    real(REAL32), intent(in) :: ap(*)
    real(REAL32), intent(in) :: afp(*)
    real(REAL32), intent(in) :: b(ldb,*)
    integer, intent(in) :: ipiv(*)
    real(REAL32), intent(inout) :: x(ldx,*)
    real(REAL32), intent(out) :: ferr(*)
    real(REAL32), intent(out) :: berr(*)
    real(REAL32), intent(out) :: work(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DSPRFS
!> See also: [[mfi_sprfs]], [[sprfs]].
!> DSPRFS refines the solution of a symmetric/Hermitian
!> indefinite system in packed storage and provides error bounds.
pure subroutine dsprfs(uplo, n, nrhs, ap, afp, ipiv, b, ldb, x, ldx, ferr, berr, work, iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    real(REAL64), intent(in) :: ap(*)
    real(REAL64), intent(in) :: afp(*)
    real(REAL64), intent(in) :: b(ldb,*)
    integer, intent(in) :: ipiv(*)
    real(REAL64), intent(inout) :: x(ldx,*)
    real(REAL64), intent(out) :: ferr(*)
    real(REAL64), intent(out) :: berr(*)
    real(REAL64), intent(out) :: work(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

