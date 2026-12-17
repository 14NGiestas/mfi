module f77_lapack_pbstf
    use iso_fortran_env
    implicit none

!> Generic old style interface for PBSTF.
!> Supports s, d, c, z.
!> See also: [[mfi_pbstf]], [[spbstf]], [[dpbstf]], [[cpbstf]], [[zpbstf]].
interface f77_pbstf
!> Original interface for SPBSTF
!> See also: [[mfi_pbstf]], [[pbstf]].
!> SPBSTF computes a split Cholesky factorization of a symmetric
!> (or Hermitian) positive definite band matrix.
pure subroutine spbstf(uplo, n, kd, ab, ldab, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
    real(REAL32), intent(inout) :: ab(ldab,*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DPBSTF
!> See also: [[mfi_pbstf]], [[pbstf]].
!> DPBSTF computes a split Cholesky factorization of a symmetric
!> (or Hermitian) positive definite band matrix.
pure subroutine dpbstf(uplo, n, kd, ab, ldab, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
    real(REAL64), intent(inout) :: ab(ldab,*)
    integer, intent(out) :: info
end subroutine
!> Original interface for CPBSTF
!> See also: [[mfi_pbstf]], [[pbstf]].
!> CPBSTF computes a split Cholesky factorization of a symmetric
!> (or Hermitian) positive definite band matrix.
pure subroutine cpbstf(uplo, n, kd, ab, ldab, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
    complex(REAL32), intent(inout) :: ab(ldab,*)
    integer, intent(out) :: info
end subroutine
!> Original interface for ZPBSTF
!> See also: [[mfi_pbstf]], [[pbstf]].
!> ZPBSTF computes a split Cholesky factorization of a symmetric
!> (or Hermitian) positive definite band matrix.
pure subroutine zpbstf(uplo, n, kd, ab, ldab, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
    complex(REAL64), intent(inout) :: ab(ldab,*)
    integer, intent(out) :: info
end subroutine
end interface
end module

