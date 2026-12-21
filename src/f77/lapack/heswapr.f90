module f77_lapack_heswapr
    use iso_fortran_env
    implicit none

!> Generic old style interface for HESWAPR.
!> Supports c, z.
!> See also: [[mfi_heswapr]], [[cheswapr]], [[zheswapr]].
interface f77_heswapr
!> Original interface for CHESWAPR
!> See also: [[mfi_heswapr]], [[heswapr]].
!> CHESWAPR applies an elementary permutation to the rows and
!> columns of a Hermitian (symmetric) matrix.
pure subroutine cheswapr(uplo, n, a, lda, i1, i2)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(inout) :: a(lda,*)
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: i1
    integer, intent(in) :: i2
end subroutine
!> Original interface for ZHESWAPR
!> See also: [[mfi_heswapr]], [[heswapr]].
!> ZHESWAPR applies an elementary permutation to the rows and
!> columns of a Hermitian (symmetric) matrix.
pure subroutine zheswapr(uplo, n, a, lda, i1, i2)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    complex(REAL64), intent(inout) :: a(lda,*)
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: i1
    integer, intent(in) :: i2
end subroutine
end interface
end module

