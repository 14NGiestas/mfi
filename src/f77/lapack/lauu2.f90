module f77_lapack_lauu2
    use iso_fortran_env
    implicit none

!> Generic old style interface for LAUU2.
!> Supports s, d, c, z.
!> See also: [[mfi_lauu2]], [[slauu2]], [[dlauu2]], [[clauu2]], [[zlauu2]].
interface f77_lauu2
!> Original interface for SLAUU2
!> See also: [[mfi_lauu2]], [[lauu2]].
!> SLAUU2 computes the product U*U**H or L**H*L (unblocked).
pure subroutine slauu2(uplo, n, a, lda, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: lda
    real(REAL32), intent(inout) :: a(lda,*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DLAUU2
!> See also: [[mfi_lauu2]], [[lauu2]].
!> DLAUU2 computes the product U*U**H or L**H*L (unblocked).
pure subroutine dlauu2(uplo, n, a, lda, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: lda
    real(REAL64), intent(inout) :: a(lda,*)
    integer, intent(out) :: info
end subroutine
!> Original interface for CLAUU2
!> See also: [[mfi_lauu2]], [[lauu2]].
!> CLAUU2 computes the product U*U**H or L**H*L (unblocked).
pure subroutine clauu2(uplo, n, a, lda, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: lda
    complex(REAL32), intent(inout) :: a(lda,*)
    integer, intent(out) :: info
end subroutine
!> Original interface for ZLAUU2
!> See also: [[mfi_lauu2]], [[lauu2]].
!> ZLAUU2 computes the product U*U**H or L**H*L (unblocked).
pure subroutine zlauu2(uplo, n, a, lda, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: lda
    complex(REAL64), intent(inout) :: a(lda,*)
    integer, intent(out) :: info
end subroutine
end interface
end module

