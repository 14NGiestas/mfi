module f77_lapack_hetri
    use iso_fortran_env
    implicit none

!> Generic old style interface for HETRI.
!> Supports c, z.
!> See also: [[mfi_hetri]], [[chetri]], [[zhetri]].
interface f77_hetri
!> Original interface for CHETRI
!> See also: [[mfi_hetri]], [[hetri]].
!> CHETRI computes the inverse of a symmetric/Hermitian indefinite
!> matrix using the factorization from ?sytrf/?hetrf.
pure subroutine chetri(uplo, n, a, lda, ipiv, work, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: work(*)
    integer, intent(in) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for ZHETRI
!> See also: [[mfi_hetri]], [[hetri]].
!> ZHETRI computes the inverse of a symmetric/Hermitian indefinite
!> matrix using the factorization from ?sytrf/?hetrf.
pure subroutine zhetri(uplo, n, a, lda, ipiv, work, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: work(*)
    integer, intent(in) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
end interface
end module

