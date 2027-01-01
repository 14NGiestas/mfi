module f77_lapack_pbtf2
    use iso_fortran_env
    implicit none

!> Generic old style interface for PBTF2.
!> Supports s, d, c, z.
!> See also: [[mfi_pbtf2]], [[spbtf2]], [[dpbtf2]], [[cpbtf2]], [[zpbtf2]].
interface f77_pbtf2
!> Original interface for SPBTF2
!> See also: [[mfi_pbtf2]], [[pbtf2]].
!> SPBTF2 computes the Cholesky factorization of a positive
!> definite band matrix (unblocked algorithm).
pure subroutine spbtf2(uplo, n, kd, ab, ldab, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    real(REAL32), intent(inout) :: ab(ldab,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
end subroutine
!> Original interface for DPBTF2
!> See also: [[mfi_pbtf2]], [[pbtf2]].
!> DPBTF2 computes the Cholesky factorization of a positive
!> definite band matrix (unblocked algorithm).
pure subroutine dpbtf2(uplo, n, kd, ab, ldab, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    real(REAL64), intent(inout) :: ab(ldab,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
end subroutine
!> Original interface for CPBTF2
!> See also: [[mfi_pbtf2]], [[pbtf2]].
!> CPBTF2 computes the Cholesky factorization of a positive
!> definite band matrix (unblocked algorithm).
pure subroutine cpbtf2(uplo, n, kd, ab, ldab, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(inout) :: ab(ldab,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
end subroutine
!> Original interface for ZPBTF2
!> See also: [[mfi_pbtf2]], [[pbtf2]].
!> ZPBTF2 computes the Cholesky factorization of a positive
!> definite band matrix (unblocked algorithm).
pure subroutine zpbtf2(uplo, n, kd, ab, ldab, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    complex(REAL64), intent(inout) :: ab(ldab,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
end subroutine
end interface
end module

