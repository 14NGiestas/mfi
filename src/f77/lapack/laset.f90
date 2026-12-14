module f77_lapack_laset
    use iso_fortran_env
    implicit none

!> Generic old style interface for LASET.
!> Supports s, d, c, z.
!> See also: [[mfi_laset]], [[slaset]], [[dlaset]], [[claset]], [[zlaset]].
interface f77_laset
!> Original interface for SLASET
!> See also: [[mfi_laset]], [[laset]].
!> SLASET initializes a matrix (or its upper/lower triangle) to
!> constants.
pure subroutine slaset(uplo, m, n, alpha, beta, a, lda)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    real(REAL32), intent(in) :: alpha
    real(REAL32), intent(in) :: beta
    real(REAL32), intent(inout) :: a(lda,*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for DLASET
!> See also: [[mfi_laset]], [[laset]].
!> DLASET initializes a matrix (or its upper/lower triangle) to
!> constants.
pure subroutine dlaset(uplo, m, n, alpha, beta, a, lda)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    real(REAL64), intent(in) :: alpha
    real(REAL64), intent(in) :: beta
    real(REAL64), intent(inout) :: a(lda,*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for CLASET
!> See also: [[mfi_laset]], [[laset]].
!> CLASET initializes a matrix (or its upper/lower triangle) to
!> constants.
pure subroutine claset(uplo, m, n, alpha, beta, a, lda)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(in) :: alpha
    complex(REAL32), intent(in) :: beta
    complex(REAL32), intent(inout) :: a(lda,*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for ZLASET
!> See also: [[mfi_laset]], [[laset]].
!> ZLASET initializes a matrix (or its upper/lower triangle) to
!> constants.
pure subroutine zlaset(uplo, m, n, alpha, beta, a, lda)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    complex(REAL64), intent(in) :: alpha
    complex(REAL64), intent(in) :: beta
    complex(REAL64), intent(inout) :: a(lda,*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
end interface
end module

