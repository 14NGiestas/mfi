module f77_lapack_pstrf
    use iso_fortran_env
    implicit none

!> Generic old style interface for PSTRF.
!> Supports s, d, c, z.
!> See also: [[mfi_pstrf]], [[spstrf]], [[dpstrf]], [[cpstrf]], [[zpstrf]].
interface f77_pstrf
!> Original interface for SPSTRF
!> See also: [[mfi_pstrf]], [[pstrf]].
!> SPSTRF computes the Cholesky factorization with complete pivoting
!> of a symmetric/Hermitian positive semidefinite matrix.
pure subroutine spstrf(uplo, n, a, lda, piv, rank, tol, work, info)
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
!> Original interface for DPSTRF
!> See also: [[mfi_pstrf]], [[pstrf]].
!> DPSTRF computes the Cholesky factorization with complete pivoting
!> of a symmetric/Hermitian positive semidefinite matrix.
pure subroutine dpstrf(uplo, n, a, lda, piv, rank, tol, work, info)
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
!> Original interface for CPSTRF
!> See also: [[mfi_pstrf]], [[pstrf]].
!> CPSTRF computes the Cholesky factorization with complete pivoting
!> of a symmetric/Hermitian positive semidefinite matrix.
pure subroutine cpstrf(uplo, n, a, lda, piv, rank, tol, work, info)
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
!> Original interface for ZPSTRF
!> See also: [[mfi_pstrf]], [[pstrf]].
!> ZPSTRF computes the Cholesky factorization with complete pivoting
!> of a symmetric/Hermitian positive semidefinite matrix.
pure subroutine zpstrf(uplo, n, a, lda, piv, rank, tol, work, info)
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

