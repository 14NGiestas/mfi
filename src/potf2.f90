module f77_lapack_potf2
    use iso_fortran_env
    implicit none

!> Generic old style interface for POTF2.
!> Supports s, d, c, z.
!> See also: [[mfi_potf2]], [[spotf2]], [[dpotf2]], [[cpotf2]], [[zpotf2]].
interface f77_potf2
!> Original interface for SPOTF2
!> See also: [[mfi_potf2]], [[potf2]].
pure subroutine spotf2(uplo, n, a, lda, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(out) :: info
end subroutine
!> Original interface for DPOTF2
!> See also: [[mfi_potf2]], [[potf2]].
pure subroutine dpotf2(uplo, n, a, lda, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(out) :: info
end subroutine
!> Original interface for CPOTF2
!> See also: [[mfi_potf2]], [[potf2]].
pure subroutine cpotf2(uplo, n, a, lda, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(out) :: info
end subroutine
!> Original interface for ZPOTF2
!> See also: [[mfi_potf2]], [[potf2]].
pure subroutine zpotf2(uplo, n, a, lda, info)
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

