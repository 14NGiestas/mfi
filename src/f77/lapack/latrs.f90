module f77_lapack_latrs
    use iso_fortran_env
    implicit none

!> Generic old style interface for LATRS.
!> Supports s, d, c, z.
!> See also: [[mfi_latrs]], [[slatrs]], [[dlatrs]], [[clatrs]], [[zlatrs]].
interface f77_latrs
!> Original interface for SLATRS
!> See also: [[mfi_latrs]], [[latrs]].
!> SLATRS solves a triangular system with scaling to prevent
!> overflow.
pure subroutine slatrs(uplo, trans, diag, normin, n, a, lda, x, scale, cnorm, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    character, intent(in) :: trans
    character, intent(in) :: diag
    character, intent(in) :: normin
    real(REAL32), intent(in) :: a(lda,*)
    real(REAL32), intent(inout) :: x(*)
    real(REAL32), intent(inout) :: cnorm(*)
    real(REAL32), intent(out) :: scale
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for DLATRS
!> See also: [[mfi_latrs]], [[latrs]].
!> DLATRS solves a triangular system with scaling to prevent
!> overflow.
pure subroutine dlatrs(uplo, trans, diag, normin, n, a, lda, x, scale, cnorm, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    character, intent(in) :: trans
    character, intent(in) :: diag
    character, intent(in) :: normin
    real(REAL64), intent(in) :: a(lda,*)
    real(REAL64), intent(inout) :: x(*)
    real(REAL64), intent(inout) :: cnorm(*)
    real(REAL64), intent(out) :: scale
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for CLATRS
!> See also: [[mfi_latrs]], [[latrs]].
!> CLATRS solves a triangular system with scaling to prevent
!> overflow.
pure subroutine clatrs(uplo, trans, diag, normin, n, a, lda, x, scale, cnorm, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    character, intent(in) :: trans
    character, intent(in) :: diag
    character, intent(in) :: normin
    complex(REAL32), intent(in) :: a(lda,*)
    complex(REAL32), intent(inout) :: x(*)
    real(REAL32), intent(inout) :: cnorm(*)
    real(REAL32), intent(out) :: scale
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for ZLATRS
!> See also: [[mfi_latrs]], [[latrs]].
!> ZLATRS solves a triangular system with scaling to prevent
!> overflow.
pure subroutine zlatrs(uplo, trans, diag, normin, n, a, lda, x, scale, cnorm, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    character, intent(in) :: trans
    character, intent(in) :: diag
    character, intent(in) :: normin
    complex(REAL64), intent(in) :: a(lda,*)
    complex(REAL64), intent(inout) :: x(*)
    real(REAL64), intent(inout) :: cnorm(*)
    real(REAL64), intent(out) :: scale
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
end interface
end module

