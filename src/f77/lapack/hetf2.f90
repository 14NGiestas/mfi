module f77_lapack_hetf2
    use iso_fortran_env
    implicit none

!> Generic old style interface for HETF2.
!> Supports c, z.
!> See also: [[mfi_hetf2]], [[chetf2]], [[zhetf2]].
interface f77_hetf2
!> Original interface for CHETF2
!> See also: [[mfi_hetf2]], [[hetf2]].
!> CHETF2 computes the Bunch-Kaufman factorization of a
!> symmetric/Hermitian indefinite matrix (unblocked).
pure subroutine chetf2(uplo, n, a, lda, ipiv, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(inout) :: a(lda,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for ZHETF2
!> See also: [[mfi_hetf2]], [[hetf2]].
!> ZHETF2 computes the Bunch-Kaufman factorization of a
!> symmetric/Hermitian indefinite matrix (unblocked).
pure subroutine zhetf2(uplo, n, a, lda, ipiv, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    complex(REAL64), intent(inout) :: a(lda,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
end interface
end module

