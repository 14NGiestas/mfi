module f77_lapack_gbsv
    use iso_fortran_env
    implicit none

!> Generic old style interface for GBSV.
!> Supports s, d, c, z.
!> See also: [[mfi_gbsv]], [[sgbsv]], [[dgbsv]], [[cgbsv]], [[zgbsv]].
interface f77_gbsv
!> Original interface for SGBSV
!> See also: [[mfi_gbsv]], [[gbsv]].
!> SGBSV solves a general banded system of linear equations
!> \( A X = B \).
pure subroutine sgbsv(n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: ab(ldab,*)
    real(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldb
end subroutine
!> Original interface for DGBSV
!> See also: [[mfi_gbsv]], [[gbsv]].
!> DGBSV solves a general banded system of linear equations
!> \( A X = B \).
pure subroutine dgbsv(n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: ab(ldab,*)
    real(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldb
end subroutine
!> Original interface for CGBSV
!> See also: [[mfi_gbsv]], [[gbsv]].
!> CGBSV solves a general banded system of linear equations
!> \( A X = B \).
pure subroutine cgbsv(n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: ab(ldab,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldb
end subroutine
!> Original interface for ZGBSV
!> See also: [[mfi_gbsv]], [[gbsv]].
!> ZGBSV solves a general banded system of linear equations
!> \( A X = B \).
pure subroutine zgbsv(n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: ab(ldab,*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldb
end subroutine
end interface
end module

