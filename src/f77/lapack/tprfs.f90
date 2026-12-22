module f77_lapack_tprfs
    use iso_fortran_env
    implicit none

!> Generic old style interface for TPRFS.
!> Supports s, d, c, z.
!> See also: [[mfi_tprfs]], [[stprfs]], [[dtprfs]], [[ctprfs]], [[ztprfs]].
interface f77_tprfs
!> Original interface for STPRFS
!> See also: [[mfi_tprfs]], [[tprfs]].
!> STPRFS provides error bounds for the solution of a
!> triangular linear system in packed storage.
pure subroutine stprfs(uplo, trans, diag, n, nrhs, ap, b, ldb, x, ldx, ferr, berr, &
                         work, iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    character, intent(in) :: trans
    character, intent(in) :: diag
    real(REAL32), intent(in) :: ap(*)
    real(REAL32), intent(in) :: b(ldb,*)
    real(REAL32), intent(in) :: x(ldx,*)
    real(REAL32), intent(out) :: work(*)
    real(REAL32), intent(out) :: ferr(*)
    real(REAL32), intent(out) :: berr(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
end subroutine
!> Original interface for DTPRFS
!> See also: [[mfi_tprfs]], [[tprfs]].
!> DTPRFS provides error bounds for the solution of a
!> triangular linear system in packed storage.
pure subroutine dtprfs(uplo, trans, diag, n, nrhs, ap, b, ldb, x, ldx, ferr, berr, &
                         work, iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    character, intent(in) :: trans
    character, intent(in) :: diag
    real(REAL64), intent(in) :: ap(*)
    real(REAL64), intent(in) :: b(ldb,*)
    real(REAL64), intent(in) :: x(ldx,*)
    real(REAL64), intent(out) :: work(*)
    real(REAL64), intent(out) :: ferr(*)
    real(REAL64), intent(out) :: berr(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
end subroutine
!> Original interface for CTPRFS
!> See also: [[mfi_tprfs]], [[tprfs]].
!> CTPRFS provides error bounds for the solution of a
!> triangular linear system in packed storage.
pure subroutine ctprfs(uplo, trans, diag, n, nrhs, ap, b, ldb, x, ldx, ferr, berr, &
                         work, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    character, intent(in) :: trans
    character, intent(in) :: diag
    complex(REAL32), intent(in) :: ap(*)
    complex(REAL32), intent(in) :: b(ldb,*)
    complex(REAL32), intent(in) :: x(ldx,*)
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
!> Original interface for ZTPRFS
!> See also: [[mfi_tprfs]], [[tprfs]].
!> ZTPRFS provides error bounds for the solution of a
!> triangular linear system in packed storage.
pure subroutine ztprfs(uplo, trans, diag, n, nrhs, ap, b, ldb, x, ldx, ferr, berr, &
                         work, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    character, intent(in) :: trans
    character, intent(in) :: diag
    complex(REAL64), intent(in) :: ap(*)
    complex(REAL64), intent(in) :: b(ldb,*)
    complex(REAL64), intent(in) :: x(ldx,*)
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

