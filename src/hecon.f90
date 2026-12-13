module f77_lapack_hecon
    use iso_fortran_env
    implicit none

!> Generic old style interface for HECON.
!> Supports c, z.
!> See also: [[mfi_hecon]], [[checon]], [[zhecon]].
interface f77_hecon
!> Original interface for CHECON
!> See also: [[mfi_hecon]], [[hecon]].
!> CHECON estimates the reciprocal condition number of a
!> Hermitian matrix using the factorization from ?hetrf.
pure subroutine checon(uplo, n, a, lda, ipiv, anorm, rcond, work, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(in) :: a(lda,*)
    integer, intent(in) :: ipiv(*)
    real(REAL32), intent(in) :: anorm
    real(REAL32), intent(out) :: rcond
    complex(REAL32), intent(inout) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for ZHECON
!> See also: [[mfi_hecon]], [[hecon]].
!> ZHECON estimates the reciprocal condition number of a
!> Hermitian matrix using the factorization from ?hetrf.
pure subroutine zhecon(uplo, n, a, lda, ipiv, anorm, rcond, work, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    complex(REAL64), intent(in) :: a(lda,*)
    integer, intent(in) :: ipiv(*)
    real(REAL64), intent(in) :: anorm
    real(REAL64), intent(out) :: rcond
    complex(REAL64), intent(inout) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
end interface
end module

