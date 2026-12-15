module f77_lapack_tptrs
    use iso_fortran_env
    implicit none

!> Generic old style interface for TPTRS.
!> Supports s, d, c, z.
!> See also: [[mfi_tptrs]], [[stptrs]], [[dtptrs]], [[ctptrs]], [[ztptrs]].
interface f77_tptrs
!> Original interface for STPTRS
!> See also: [[mfi_tptrs]], [[tptrs]].
!> STPTRS solves a triangular system in packed storage.
pure subroutine stptrs(uplo, trans, diag, n, nrhs, ap, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    character, intent(in) :: trans
    character, intent(in) :: diag
    real(REAL32), intent(in) :: ap(*)
    real(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for DTPTRS
!> See also: [[mfi_tptrs]], [[tptrs]].
!> DTPTRS solves a triangular system in packed storage.
pure subroutine dtptrs(uplo, trans, diag, n, nrhs, ap, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    character, intent(in) :: trans
    character, intent(in) :: diag
    real(REAL64), intent(in) :: ap(*)
    real(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for CTPTRS
!> See also: [[mfi_tptrs]], [[tptrs]].
!> CTPTRS solves a triangular system in packed storage.
pure subroutine ctptrs(uplo, trans, diag, n, nrhs, ap, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    character, intent(in) :: trans
    character, intent(in) :: diag
    complex(REAL32), intent(in) :: ap(*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for ZTPTRS
!> See also: [[mfi_tptrs]], [[tptrs]].
!> ZTPTRS solves a triangular system in packed storage.
pure subroutine ztptrs(uplo, trans, diag, n, nrhs, ap, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    character, intent(in) :: trans
    character, intent(in) :: diag
    complex(REAL64), intent(in) :: ap(*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
end interface
end module

