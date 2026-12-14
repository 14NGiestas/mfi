module f77_lapack_lacpy
    use iso_fortran_env
    implicit none

!> Generic old style interface for LACPY.
!> Supports s, d, c, z.
!> See also: [[mfi_lacpy]], [[slacpy]], [[dlacpy]], [[clacpy]], [[zlacpy]].
interface f77_lacpy
!> Original interface for SLACPY
!> See also: [[mfi_lacpy]], [[lacpy]].
!> SLACPY copies all or part of a matrix into another matrix.
pure subroutine slacpy(uplo, m, n, a, lda, b, ldb)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    real(REAL32), intent(in) :: a(lda,*)
    real(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
end subroutine
!> Original interface for DLACPY
!> See also: [[mfi_lacpy]], [[lacpy]].
!> DLACPY copies all or part of a matrix into another matrix.
pure subroutine dlacpy(uplo, m, n, a, lda, b, ldb)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    real(REAL64), intent(in) :: a(lda,*)
    real(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
end subroutine
!> Original interface for CLACPY
!> See also: [[mfi_lacpy]], [[lacpy]].
!> CLACPY copies all or part of a matrix into another matrix.
pure subroutine clacpy(uplo, m, n, a, lda, b, ldb)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(in) :: a(lda,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
end subroutine
!> Original interface for ZLACPY
!> See also: [[mfi_lacpy]], [[lacpy]].
!> ZLACPY copies all or part of a matrix into another matrix.
pure subroutine zlacpy(uplo, m, n, a, lda, b, ldb)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    complex(REAL64), intent(in) :: a(lda,*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
end subroutine
end interface
end module

