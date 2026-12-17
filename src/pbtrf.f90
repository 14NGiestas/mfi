module f77_lapack_pbtrf
    use iso_fortran_env
    implicit none

!> Generic old style interface for PBTRF.
!> Supports s, d, c, z.
!> See also: [[mfi_pbtrf]], [[spbtrf]], [[dpbtrf]], [[cpbtrf]], [[zpbtrf]].
interface f77_pbtrf
!> Original interface for SPBTRF
!> See also: [[mfi_pbtrf]], [[pbtrf]].
!> SPBTRF computes the Cholesky factorization of a positive
!> definite band matrix.
pure subroutine spbtrf(uplo, n, kd, ab, ldab, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    real(REAL32), intent(inout) :: ab(ldab,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
end subroutine
!> Original interface for DPBTRF
!> See also: [[mfi_pbtrf]], [[pbtrf]].
!> DPBTRF computes the Cholesky factorization of a positive
!> definite band matrix.
pure subroutine dpbtrf(uplo, n, kd, ab, ldab, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    real(REAL64), intent(inout) :: ab(ldab,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
end subroutine
!> Original interface for CPBTRF
!> See also: [[mfi_pbtrf]], [[pbtrf]].
!> CPBTRF computes the Cholesky factorization of a positive
!> definite band matrix.
pure subroutine cpbtrf(uplo, n, kd, ab, ldab, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(inout) :: ab(ldab,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
end subroutine
!> Original interface for ZPBTRF
!> See also: [[mfi_pbtrf]], [[pbtrf]].
!> ZPBTRF computes the Cholesky factorization of a positive
!> definite band matrix.
pure subroutine zpbtrf(uplo, n, kd, ab, ldab, info)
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

