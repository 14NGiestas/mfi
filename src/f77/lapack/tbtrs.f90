module f77_lapack_tbtrs
    use iso_fortran_env
    implicit none

!> Generic old style interface for TBTRS.
!> Supports s, d, c, z.
!> See also: [[mfi_tbtrs]], [[stbtrs]], [[dtbtrs]], [[ctbtrs]], [[ztbtrs]].
interface f77_tbtrs
!> Original interface for STBTRS
!> See also: [[mfi_tbtrs]], [[tbtrs]].
!> STBTRS solves a triangular banded system.
pure subroutine stbtrs(uplo, trans, diag, n, kd, nrhs, ab, ldab, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    character, intent(in) :: trans
    character, intent(in) :: diag
    real(REAL32), intent(in) :: ab(ldab,*)
    real(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldb
end subroutine
!> Original interface for DTBTRS
!> See also: [[mfi_tbtrs]], [[tbtrs]].
!> DTBTRS solves a triangular banded system.
pure subroutine dtbtrs(uplo, trans, diag, n, kd, nrhs, ab, ldab, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    character, intent(in) :: trans
    character, intent(in) :: diag
    real(REAL64), intent(in) :: ab(ldab,*)
    real(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldb
end subroutine
!> Original interface for CTBTRS
!> See also: [[mfi_tbtrs]], [[tbtrs]].
!> CTBTRS solves a triangular banded system.
pure subroutine ctbtrs(uplo, trans, diag, n, kd, nrhs, ab, ldab, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    character, intent(in) :: trans
    character, intent(in) :: diag
    complex(REAL32), intent(in) :: ab(ldab,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldb
end subroutine
!> Original interface for ZTBTRS
!> See also: [[mfi_tbtrs]], [[tbtrs]].
!> ZTBTRS solves a triangular banded system.
pure subroutine ztbtrs(uplo, trans, diag, n, kd, nrhs, ab, ldab, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    character, intent(in) :: trans
    character, intent(in) :: diag
    complex(REAL64), intent(in) :: ab(ldab,*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldb
end subroutine
end interface
end module

