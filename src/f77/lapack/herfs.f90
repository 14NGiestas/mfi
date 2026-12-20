module f77_lapack_herfs
    use iso_fortran_env
    implicit none

!> Generic old style interface for HERFS.
!> Supports c, z.
!> See also: [[mfi_herfs]], [[cherfs]], [[zherfs]].
interface f77_herfs
!> Original interface for CHERFS
!> See also: [[mfi_herfs]], [[herfs]].
!> CHERFS refines the solution of a Hermitian (symmetric
!> indefinite) linear system and computes error bounds.
pure subroutine cherfs(uplo, n, nrhs, a, lda, af, ldaf, ipiv, b, ldb, x, ldx, ferr, berr, &
                         work, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(in) :: a(lda,*)
    complex(REAL32), intent(in) :: af(ldaf,*)
    complex(REAL32), intent(in) :: b(ldb,*)
    complex(REAL32), intent(inout) :: x(ldx,*)
    complex(REAL32), intent(out) :: work(*)
    integer, intent(in) :: ipiv(*)
    real(REAL32), intent(out) :: ferr(*)
    real(REAL32), intent(out) :: berr(*)
    real(REAL32), intent(out) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldaf
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
end subroutine
!> Original interface for ZHERFS
!> See also: [[mfi_herfs]], [[herfs]].
!> ZHERFS refines the solution of a Hermitian (symmetric
!> indefinite) linear system and computes error bounds.
pure subroutine zherfs(uplo, n, nrhs, a, lda, af, ldaf, ipiv, b, ldb, x, ldx, ferr, berr, &
                         work, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    complex(REAL64), intent(in) :: a(lda,*)
    complex(REAL64), intent(in) :: af(ldaf,*)
    complex(REAL64), intent(in) :: b(ldb,*)
    complex(REAL64), intent(inout) :: x(ldx,*)
    complex(REAL64), intent(out) :: work(*)
    integer, intent(in) :: ipiv(*)
    real(REAL64), intent(out) :: ferr(*)
    real(REAL64), intent(out) :: berr(*)
    real(REAL64), intent(out) :: rwork(*)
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

