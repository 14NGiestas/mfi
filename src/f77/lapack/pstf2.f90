module f77_lapack_pstf2
    use iso_fortran_env
    implicit none

!> Generic old style interface for PSTF2.
!> Supports s, d, c, z.
!> See also: [[mfi_pstf2]], [[spstf2]], [[dpstf2]], [[cpstf2]], [[zpstf2]].
interface f77_pstf2
!> Original interface for SPSTF2
!> See also: [[mfi_pstf2]], [[pstf2]].
!> SPSTF2 computes the Cholesky factorization with complete pivoting
!> of a symmetric/Hermitian positive semidefinite matrix.
pure subroutine spstf2(uplo, n, a, lda, piv, rank, tol, work, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(out) :: work(*)
    real(REAL32), intent(in) :: tol
    integer, intent(out) :: piv(*)
    integer, intent(out) :: rank
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for DPSTF2
!> See also: [[mfi_pstf2]], [[pstf2]].
!> DPSTF2 computes the Cholesky factorization with complete pivoting
!> of a symmetric/Hermitian positive semidefinite matrix.
pure subroutine dpstf2(uplo, n, a, lda, piv, rank, tol, work, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(out) :: work(*)
    real(REAL64), intent(in) :: tol
    integer, intent(out) :: piv(*)
    integer, intent(out) :: rank
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for CPSTF2
!> See also: [[mfi_pstf2]], [[pstf2]].
!> CPSTF2 computes the Cholesky factorization with complete pivoting
!> of a symmetric/Hermitian positive semidefinite matrix.
pure subroutine cpstf2(uplo, n, a, lda, piv, rank, tol, work, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(out) :: work(*)
    real(REAL32), intent(in) :: tol
    integer, intent(out) :: piv(*)
    integer, intent(out) :: rank
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for ZPSTF2
!> See also: [[mfi_pstf2]], [[pstf2]].
!> ZPSTF2 computes the Cholesky factorization with complete pivoting
!> of a symmetric/Hermitian positive semidefinite matrix.
pure subroutine zpstf2(uplo, n, a, lda, piv, rank, tol, work, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(out) :: work(*)
    real(REAL64), intent(in) :: tol
    integer, intent(out) :: piv(*)
    integer, intent(out) :: rank
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
end interface
end module

