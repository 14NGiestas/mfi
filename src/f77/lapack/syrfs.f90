module f77_lapack_syrfs
    use iso_fortran_env
    implicit none

!> Generic old style interface for SYRFS.
!> Supports s, d.
!> See also: [[mfi_syrfs]], [[ssyrfs]], [[dsyrfs]].
interface f77_syrfs
!> Original interface for SSYRFS
!> See also: [[mfi_syrfs]], [[syrfs]].
!> SSYRFS refines the solution of a Hermitian (symmetric
!> indefinite) linear system and computes error bounds.
pure subroutine ssyrfs(uplo, n, nrhs, a, lda, af, ldaf, ipiv, b, ldb, x, ldx, ferr, berr, &
                         work, iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    real(REAL32), intent(in) :: a(lda,*)
    real(REAL32), intent(in) :: af(ldaf,*)
    real(REAL32), intent(in) :: b(ldb,*)
    real(REAL32), intent(inout) :: x(ldx,*)
    real(REAL32), intent(out) :: work(*)
    integer, intent(in) :: ipiv(*)
    real(REAL32), intent(out) :: ferr(*)
    real(REAL32), intent(out) :: berr(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldaf
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
end subroutine
!> Original interface for DSYRFS
!> See also: [[mfi_syrfs]], [[syrfs]].
!> DSYRFS refines the solution of a Hermitian (symmetric
!> indefinite) linear system and computes error bounds.
pure subroutine dsyrfs(uplo, n, nrhs, a, lda, af, ldaf, ipiv, b, ldb, x, ldx, ferr, berr, &
                         work, iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    real(REAL64), intent(in) :: a(lda,*)
    real(REAL64), intent(in) :: af(ldaf,*)
    real(REAL64), intent(in) :: b(ldb,*)
    real(REAL64), intent(inout) :: x(ldx,*)
    real(REAL64), intent(out) :: work(*)
    integer, intent(in) :: ipiv(*)
    real(REAL64), intent(out) :: ferr(*)
    real(REAL64), intent(out) :: berr(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldaf
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
end subroutine
end interface
end module

