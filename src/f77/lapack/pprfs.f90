module f77_lapack_pprfs
    use iso_fortran_env
    implicit none

!> Generic old style interface for PPRFS.
!> Supports s, d, c, z.
!> See also: [[mfi_pprfs]], [[spprfs]], [[dpprfs]], [[cpprfs]], [[zpprfs]].
interface f77_pprfs
!> Original interface for SPPRFS
!> See also: [[mfi_pprfs]], [[pprfs]].
!> SPPRFS refines the solution of a symmetric/Hermitian positive
!> definite system in packed storage and provides error bounds.
pure subroutine spprfs(uplo, n, nrhs, ap, afp, b, ldb, x, ldx, ferr, berr, work, iwork, info)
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
    real(REAL32), intent(inout) :: x(ldx,*)
    real(REAL32), intent(out) :: ferr(*)
    real(REAL32), intent(out) :: berr(*)
    real(REAL32), intent(out) :: work(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DPPRFS
!> See also: [[mfi_pprfs]], [[pprfs]].
!> DPPRFS refines the solution of a symmetric/Hermitian positive
!> definite system in packed storage and provides error bounds.
pure subroutine dpprfs(uplo, n, nrhs, ap, afp, b, ldb, x, ldx, ferr, berr, work, iwork, info)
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
    real(REAL64), intent(inout) :: x(ldx,*)
    real(REAL64), intent(out) :: ferr(*)
    real(REAL64), intent(out) :: berr(*)
    real(REAL64), intent(out) :: work(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for CPPRFS
!> See also: [[mfi_pprfs]], [[pprfs]].
!> CPPRFS refines the solution of a symmetric/Hermitian positive
!> definite system in packed storage and provides error bounds.
pure subroutine cpprfs(uplo, n, nrhs, ap, afp, b, ldb, x, ldx, ferr, berr, work, rwork, info)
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
    complex(REAL32), intent(inout) :: x(ldx,*)
    real(REAL32), intent(out) :: ferr(*)
    real(REAL32), intent(out) :: berr(*)
    complex(REAL32), intent(out) :: work(*)
    real(REAL32), intent(out) :: rwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for ZPPRFS
!> See also: [[mfi_pprfs]], [[pprfs]].
!> ZPPRFS refines the solution of a symmetric/Hermitian positive
!> definite system in packed storage and provides error bounds.
pure subroutine zpprfs(uplo, n, nrhs, ap, afp, b, ldb, x, ldx, ferr, berr, work, rwork, info)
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
    complex(REAL64), intent(inout) :: x(ldx,*)
    real(REAL64), intent(out) :: ferr(*)
    real(REAL64), intent(out) :: berr(*)
    complex(REAL64), intent(out) :: work(*)
    real(REAL64), intent(out) :: rwork(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

