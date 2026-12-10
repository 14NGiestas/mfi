module f77_lapack_pbsv
    use iso_fortran_env
    implicit none

!> Generic old style interface for PBSV.
!> Supports s, d, c, z.
!> See also: [[mfi_pbsv]], [[spbsv]], [[dpbsv]], [[cpbsv]], [[zpbsv]].
interface f77_pbsv
!> Original interface for SPBSV
!> See also: [[mfi_pbsv]], [[pbsv]].
!> SPBSV solves a positive definite banded system of linear
!> equations \( A X = B \).
pure subroutine spbsv(uplo, n, kd, nrhs, ab, ldab, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    real(REAL32), intent(inout) :: ab(ldab,*)
    real(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldb
end subroutine
!> Original interface for DPBSV
!> See also: [[mfi_pbsv]], [[pbsv]].
!> DPBSV solves a positive definite banded system of linear
!> equations \( A X = B \).
pure subroutine dpbsv(uplo, n, kd, nrhs, ab, ldab, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    real(REAL64), intent(inout) :: ab(ldab,*)
    real(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldb
end subroutine
!> Original interface for CPBSV
!> See also: [[mfi_pbsv]], [[pbsv]].
!> CPBSV solves a positive definite banded system of linear
!> equations \( A X = B \).
pure subroutine cpbsv(uplo, n, kd, nrhs, ab, ldab, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(inout) :: ab(ldab,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldb
end subroutine
!> Original interface for ZPBSV
!> See also: [[mfi_pbsv]], [[pbsv]].
!> ZPBSV solves a positive definite banded system of linear
!> equations \( A X = B \).
pure subroutine zpbsv(uplo, n, kd, nrhs, ab, ldab, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    complex(REAL64), intent(inout) :: ab(ldab,*)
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

