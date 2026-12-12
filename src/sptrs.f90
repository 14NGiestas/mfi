module f77_lapack_sptrs
    use iso_fortran_env
    implicit none

!> Generic old style interface for SPTRS.
!> Supports s, d, c, z.
!> See also: [[mfi_sptrs]], [[ssptrs]], [[dsptrs]], [[csptrs]], [[zsptrs]].
interface f77_sptrs
!> Original interface for SSPTRS
!> See also: [[mfi_sptrs]], [[sptrs]].
!> SSPTRS solves a symmetric indefinite system in packed storage
!> using the factorization computed by ?sptrf.
pure subroutine ssptrs(uplo, n, nrhs, ap, ipiv, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    real(REAL32), intent(in) :: ap(*)
    integer, intent(in) :: ipiv(*)
    real(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for DSPTRS
!> See also: [[mfi_sptrs]], [[sptrs]].
!> DSPTRS solves a symmetric indefinite system in packed storage
!> using the factorization computed by ?sptrf.
pure subroutine dsptrs(uplo, n, nrhs, ap, ipiv, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    real(REAL64), intent(in) :: ap(*)
    integer, intent(in) :: ipiv(*)
    real(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for CSPTRS
!> See also: [[mfi_sptrs]], [[sptrs]].
!> CSPTRS solves a symmetric indefinite system in packed storage
!> using the factorization computed by ?sptrf.
pure subroutine csptrs(uplo, n, nrhs, ap, ipiv, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(in) :: ap(*)
    integer, intent(in) :: ipiv(*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for ZSPTRS
!> See also: [[mfi_sptrs]], [[sptrs]].
!> ZSPTRS solves a symmetric indefinite system in packed storage
!> using the factorization computed by ?sptrf.
pure subroutine zsptrs(uplo, n, nrhs, ap, ipiv, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    complex(REAL64), intent(in) :: ap(*)
    integer, intent(in) :: ipiv(*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
end interface
end module

