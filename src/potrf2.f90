module f77_lapack_potrf2
    use iso_fortran_env
    implicit none

!> Generic old style interface for POTRF2.
!> Supports s, d, c, z.
!> See also: [[mfi_potrf2]], [[spotrf2]], [[dpotrf2]], [[cpotrf2]], [[zpotrf2]].
interface f77_potrf2
!> Original interface for SPOTRF2
!> See also: [[mfi_potrf2]], [[potrf2]].
pure subroutine spotrf2(uplo, n, a, lda, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(out) :: info
end subroutine
!> Original interface for DPOTRF2
!> See also: [[mfi_potrf2]], [[potrf2]].
pure subroutine dpotrf2(uplo, n, a, lda, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(out) :: info
end subroutine
!> Original interface for CPOTRF2
!> See also: [[mfi_potrf2]], [[potrf2]].
pure subroutine cpotrf2(uplo, n, a, lda, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(out) :: info
end subroutine
!> Original interface for ZPOTRF2
!> See also: [[mfi_potrf2]], [[potrf2]].
pure subroutine zpotrf2(uplo, n, a, lda, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(out) :: info
end subroutine
end interface
end module

