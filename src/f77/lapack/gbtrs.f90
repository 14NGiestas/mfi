module f77_lapack_gbtrs
    use iso_fortran_env
    implicit none

!> Generic old style interface for GBTRS.
!> Supports s, d, c, z.
!> See also: [[mfi_gbtrs]], [[sgbtrs]], [[dgbtrs]], [[cgbtrs]], [[zgbtrs]].
interface f77_gbtrs
!> Original interface for SGBTRS
!> See also: [[mfi_gbtrs]], [[gbtrs]].
!> SGBTRS solves a banded system using the LU factorization
!> computed by ?gbtrf.
pure subroutine sgbtrs(trans, n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: trans
    real(REAL32), intent(in) :: ab(ldab,*)
    integer, intent(in) :: ipiv(*)
    real(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldb
end subroutine
!> Original interface for DGBTRS
!> See also: [[mfi_gbtrs]], [[gbtrs]].
!> DGBTRS solves a banded system using the LU factorization
!> computed by ?gbtrf.
pure subroutine dgbtrs(trans, n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: trans
    real(REAL64), intent(in) :: ab(ldab,*)
    integer, intent(in) :: ipiv(*)
    real(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldb
end subroutine
!> Original interface for CGBTRS
!> See also: [[mfi_gbtrs]], [[gbtrs]].
!> CGBTRS solves a banded system using the LU factorization
!> computed by ?gbtrf.
pure subroutine cgbtrs(trans, n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: trans
    complex(REAL32), intent(in) :: ab(ldab,*)
    integer, intent(in) :: ipiv(*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldb
end subroutine
!> Original interface for ZGBTRS
!> See also: [[mfi_gbtrs]], [[gbtrs]].
!> ZGBTRS solves a banded system using the LU factorization
!> computed by ?gbtrf.
pure subroutine zgbtrs(trans, n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: trans
    complex(REAL64), intent(in) :: ab(ldab,*)
    integer, intent(in) :: ipiv(*)
    complex(REAL64), intent(inout) :: b(ldb,*)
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

