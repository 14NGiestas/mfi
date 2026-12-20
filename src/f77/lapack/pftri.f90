module f77_lapack_pftri
    use iso_fortran_env
    implicit none

!> Generic old style interface for PFTRI.
!> Supports s, d, c, z.
!> See also: [[mfi_pftri]], [[spftri]], [[dpftri]], [[cpftri]], [[zpftri]].
interface f77_pftri
!> Original interface for SPFTRI
!> See also: [[mfi_pftri]], [[pftri]].
!> SPFTRI computes the inverse of a positive definite matrix in
!> rectangular full packed (RFP) storage.
pure subroutine spftri(transr, uplo, n, a, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: transr
    character, intent(in) :: uplo
    real(REAL32), intent(inout) :: a(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for DPFTRI
!> See also: [[mfi_pftri]], [[pftri]].
!> DPFTRI computes the inverse of a positive definite matrix in
!> rectangular full packed (RFP) storage.
pure subroutine dpftri(transr, uplo, n, a, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: transr
    character, intent(in) :: uplo
    real(REAL64), intent(inout) :: a(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for CPFTRI
!> See also: [[mfi_pftri]], [[pftri]].
!> CPFTRI computes the inverse of a positive definite matrix in
!> rectangular full packed (RFP) storage.
pure subroutine cpftri(transr, uplo, n, a, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: transr
    character, intent(in) :: uplo
    complex(REAL32), intent(inout) :: a(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for ZPFTRI
!> See also: [[mfi_pftri]], [[pftri]].
!> ZPFTRI computes the inverse of a positive definite matrix in
!> rectangular full packed (RFP) storage.
pure subroutine zpftri(transr, uplo, n, a, info)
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

