module f77_lapack_pftrf
    use iso_fortran_env
    implicit none

!> Generic old style interface for PFTRF.
!> Supports s, d, c, z.
!> See also: [[mfi_pftrf]], [[spftrf]], [[dpftrf]], [[cpftrf]], [[zpftrf]].
interface f77_pftrf
!> Original interface for SPFTRF
!> See also: [[mfi_pftrf]], [[pftrf]].
!> SPFTRF computes the Cholesky factorization of a positive
!> definite matrix in RFP (rectangular full packed) format.
pure subroutine spftrf(transr, uplo, n, a, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: transr
    character, intent(in) :: uplo
    real(REAL32), intent(inout) :: a(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for DPFTRF
!> See also: [[mfi_pftrf]], [[pftrf]].
!> DPFTRF computes the Cholesky factorization of a positive
!> definite matrix in RFP (rectangular full packed) format.
pure subroutine dpftrf(transr, uplo, n, a, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: transr
    character, intent(in) :: uplo
    real(REAL64), intent(inout) :: a(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for CPFTRF
!> See also: [[mfi_pftrf]], [[pftrf]].
!> CPFTRF computes the Cholesky factorization of a positive
!> definite matrix in RFP (rectangular full packed) format.
pure subroutine cpftrf(transr, uplo, n, a, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: transr
    character, intent(in) :: uplo
    complex(REAL32), intent(inout) :: a(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for ZPFTRF
!> See also: [[mfi_pftrf]], [[pftrf]].
!> ZPFTRF computes the Cholesky factorization of a positive
!> definite matrix in RFP (rectangular full packed) format.
pure subroutine zpftrf(transr, uplo, n, a, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: transr
    character, intent(in) :: uplo
    complex(REAL64), intent(inout) :: a(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
end interface
end module

