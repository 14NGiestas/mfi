module f77_lapack_pbtrs
    use iso_fortran_env
    implicit none

!> Generic old style interface for PBTRS.
!> Supports s, d, c, z.
!> See also: [[mfi_pbtrs]], [[spbtrs]], [[dpbtrs]], [[cpbtrs]], [[zpbtrs]].
interface f77_pbtrs
!> Original interface for SPBTRS
!> See also: [[mfi_pbtrs]], [[pbtrs]].
!> SPBTRS solves a banded system using the Cholesky factorization
!> computed by ?pbtrf.
pure subroutine spbtrs(uplo, n, kd, nrhs, ab, ldab, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    real(REAL32), intent(in) :: ab(ldab,*)
    real(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldb
end subroutine
!> Original interface for DPBTRS
!> See also: [[mfi_pbtrs]], [[pbtrs]].
!> DPBTRS solves a banded system using the Cholesky factorization
!> computed by ?pbtrf.
pure subroutine dpbtrs(uplo, n, kd, nrhs, ab, ldab, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    real(REAL64), intent(in) :: ab(ldab,*)
    real(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldb
end subroutine
!> Original interface for CPBTRS
!> See also: [[mfi_pbtrs]], [[pbtrs]].
!> CPBTRS solves a banded system using the Cholesky factorization
!> computed by ?pbtrf.
pure subroutine cpbtrs(uplo, n, kd, nrhs, ab, ldab, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(in) :: ab(ldab,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldb
end subroutine
!> Original interface for ZPBTRS
!> See also: [[mfi_pbtrs]], [[pbtrs]].
!> ZPBTRS solves a banded system using the Cholesky factorization
!> computed by ?pbtrf.
pure subroutine zpbtrs(uplo, n, kd, nrhs, ab, ldab, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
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

