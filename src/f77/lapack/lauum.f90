module f77_lapack_lauum
    use iso_fortran_env
    implicit none

!> Generic old style interface for LAUUM.
!> Supports s, d, c, z.
!> See also: [[mfi_lauum]], [[slauum]], [[dlauum]], [[clauum]], [[zlauum]].
interface f77_lauum
!> Original interface for SLAUUM
!> See also: [[mfi_lauum]], [[lauum]].
!> SLAUUM computes the product U*U**H or L**H*L.
pure subroutine slauum(uplo, n, a, lda, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: lda
    real(REAL32), intent(inout) :: a(lda,*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DLAUUM
!> See also: [[mfi_lauum]], [[lauum]].
!> DLAUUM computes the product U*U**H or L**H*L.
pure subroutine dlauum(uplo, n, a, lda, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: lda
    real(REAL64), intent(inout) :: a(lda,*)
    integer, intent(out) :: info
end subroutine
!> Original interface for CLAUUM
!> See also: [[mfi_lauum]], [[lauum]].
!> CLAUUM computes the product U*U**H or L**H*L.
pure subroutine clauum(uplo, n, a, lda, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: lda
    complex(REAL32), intent(inout) :: a(lda,*)
    integer, intent(out) :: info
end subroutine
!> Original interface for ZLAUUM
!> See also: [[mfi_lauum]], [[lauum]].
!> ZLAUUM computes the product U*U**H or L**H*L.
pure subroutine zlauum(uplo, n, a, lda, info)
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

