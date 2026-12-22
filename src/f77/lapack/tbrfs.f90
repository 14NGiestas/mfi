module f77_lapack_tbrfs
    use iso_fortran_env
    implicit none

!> Generic old style interface for TBRFS.
!> Supports s, d, c, z.
!> See also: [[mfi_tbrfs]], [[stbrfs]], [[dtbrfs]], [[ctbrfs]], [[ztbrfs]].
interface f77_tbrfs
!> Original interface for STBRFS
!> See also: [[mfi_tbrfs]], [[tbrfs]].
!> STBRFS provides error bounds for the solution of a
!> triangular banded linear system.
pure subroutine stbrfs(uplo, trans, diag, n, kd, nrhs, ab, ldab, b, ldb, x, ldx, ferr, berr, &
                         work, iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    character, intent(in) :: trans
    character, intent(in) :: diag
    real(REAL32), intent(in) :: ab(ldab,*)
    real(REAL32), intent(in) :: b(ldb,*)
    real(REAL32), intent(in) :: x(ldx,*)
    real(REAL32), intent(out) :: work(*)
    real(REAL32), intent(out) :: ferr(*)
    real(REAL32), intent(out) :: berr(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
end subroutine
!> Original interface for DTBRFS
!> See also: [[mfi_tbrfs]], [[tbrfs]].
!> DTBRFS provides error bounds for the solution of a
!> triangular banded linear system.
pure subroutine dtbrfs(uplo, trans, diag, n, kd, nrhs, ab, ldab, b, ldb, x, ldx, ferr, berr, &
                         work, iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    character, intent(in) :: trans
    character, intent(in) :: diag
    real(REAL64), intent(in) :: ab(ldab,*)
    real(REAL64), intent(in) :: b(ldb,*)
    real(REAL64), intent(in) :: x(ldx,*)
    real(REAL64), intent(out) :: work(*)
    real(REAL64), intent(out) :: ferr(*)
    real(REAL64), intent(out) :: berr(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
end subroutine
!> Original interface for CTBRFS
!> See also: [[mfi_tbrfs]], [[tbrfs]].
!> CTBRFS provides error bounds for the solution of a
!> triangular banded linear system.
pure subroutine ctbrfs(uplo, trans, diag, n, kd, nrhs, ab, ldab, b, ldb, x, ldx, ferr, berr, &
                         work, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    character, intent(in) :: trans
    character, intent(in) :: diag
    complex(REAL32), intent(in) :: ab(ldab,*)
    complex(REAL32), intent(in) :: b(ldb,*)
    complex(REAL32), intent(in) :: x(ldx,*)
    complex(REAL32), intent(out) :: work(*)
    real(REAL32), intent(out) :: ferr(*)
    real(REAL32), intent(out) :: berr(*)
    real(REAL32), intent(out) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
end subroutine
!> Original interface for ZTBRFS
!> See also: [[mfi_tbrfs]], [[tbrfs]].
!> ZTBRFS provides error bounds for the solution of a
!> triangular banded linear system.
pure subroutine ztbrfs(uplo, trans, diag, n, kd, nrhs, ab, ldab, b, ldb, x, ldx, ferr, berr, &
                         work, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    character, intent(in) :: trans
    character, intent(in) :: diag
    complex(REAL64), intent(in) :: ab(ldab,*)
    complex(REAL64), intent(in) :: b(ldb,*)
    complex(REAL64), intent(in) :: x(ldx,*)
    complex(REAL64), intent(out) :: work(*)
    real(REAL64), intent(out) :: ferr(*)
    real(REAL64), intent(out) :: berr(*)
    real(REAL64), intent(out) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
end subroutine
end interface
end module

