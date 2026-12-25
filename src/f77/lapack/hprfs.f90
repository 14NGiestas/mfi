module f77_lapack_hprfs
    use iso_fortran_env
    implicit none

!> Generic old style interface for HPRFS.
!> Supports c, z.
!> See also: [[mfi_hprfs]], [[chprfs]], [[zhprfs]].
interface f77_hprfs
!> Original interface for CHPRFS
!> See also: [[mfi_hprfs]], [[hprfs]].
!> CHPRFS refines the solution of a symmetric/Hermitian
!> indefinite system in packed storage and provides error bounds.
pure subroutine chprfs(uplo, n, nrhs, ap, afp, ipiv, b, ldb, x, ldx, ferr, berr, work, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    complex(REAL32), intent(in) :: ap(*)
    complex(REAL32), intent(in) :: afp(*)
    complex(REAL32), intent(in) :: b(ldb,*)
    integer, intent(in) :: ipiv(*)
    complex(REAL32), intent(inout) :: x(ldx,*)
    real(REAL32), intent(out) :: ferr(*)
    real(REAL32), intent(out) :: berr(*)
    complex(REAL32), intent(out) :: work(*)
    real(REAL32), intent(out) :: rwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for ZHPRFS
!> See also: [[mfi_hprfs]], [[hprfs]].
!> ZHPRFS refines the solution of a symmetric/Hermitian
!> indefinite system in packed storage and provides error bounds.
pure subroutine zhprfs(uplo, n, nrhs, ap, afp, ipiv, b, ldb, x, ldx, ferr, berr, work, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    complex(REAL64), intent(in) :: ap(*)
    complex(REAL64), intent(in) :: afp(*)
    complex(REAL64), intent(in) :: b(ldb,*)
    integer, intent(in) :: ipiv(*)
    complex(REAL64), intent(inout) :: x(ldx,*)
    real(REAL64), intent(out) :: ferr(*)
    real(REAL64), intent(out) :: berr(*)
    complex(REAL64), intent(out) :: work(*)
    real(REAL64), intent(out) :: rwork(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

