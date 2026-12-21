module f77_lapack_getc2
    use iso_fortran_env
    implicit none

!> Generic old style interface for GETC2.
!> Supports s, d, c, z.
!> See also: [[mfi_getc2]], [[sgetc2]], [[dgetc2]], [[cgetc2]], [[zgetc2]].
interface f77_getc2
!> Original interface for SGETC2
!> See also: [[mfi_getc2]], [[getc2]].
!> SGETC2 computes the LU factorization with complete pivoting
!> of a square matrix, together with the row and column pivots.
pure subroutine sgetc2(n, a, lda, ipiv, jpiv, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: jpiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for DGETC2
!> See also: [[mfi_getc2]], [[getc2]].
!> DGETC2 computes the LU factorization with complete pivoting
!> of a square matrix, together with the row and column pivots.
pure subroutine dgetc2(n, a, lda, ipiv, jpiv, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: jpiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for CGETC2
!> See also: [[mfi_getc2]], [[getc2]].
!> CGETC2 computes the LU factorization with complete pivoting
!> of a square matrix, together with the row and column pivots.
pure subroutine cgetc2(n, a, lda, ipiv, jpiv, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: jpiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for ZGETC2
!> See also: [[mfi_getc2]], [[getc2]].
!> ZGETC2 computes the LU factorization with complete pivoting
!> of a square matrix, together with the row and column pivots.
pure subroutine zgetc2(n, a, lda, ipiv, jpiv, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: jpiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
end interface
end module

