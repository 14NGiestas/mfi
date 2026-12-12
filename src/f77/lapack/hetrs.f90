module f77_lapack_hetrs
    use iso_fortran_env
    implicit none

!> Generic old style interface for HETRS.
!> Supports c, z.
!> See also: [[mfi_hetrs]], [[chetrs]], [[zhetrs]].
interface f77_hetrs
!> Original interface for CHETRS
!> See also: [[mfi_hetrs]], [[hetrs]].
!> CHETRS solves a symmetric/Hermitian indefinite system using the
!> factorization computed by ?sytrf/?hetrf.
pure subroutine chetrs(uplo, n, nrhs, a, lda, ipiv, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(in) :: a(lda,*)
    integer, intent(in) :: ipiv(*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
end subroutine
!> Original interface for ZHETRS
!> See also: [[mfi_hetrs]], [[hetrs]].
!> ZHETRS solves a symmetric/Hermitian indefinite system using the
!> factorization computed by ?sytrf/?hetrf.
pure subroutine zhetrs(uplo, n, nrhs, a, lda, ipiv, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    complex(REAL64), intent(in) :: a(lda,*)
    integer, intent(in) :: ipiv(*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
end subroutine
end interface
end module

