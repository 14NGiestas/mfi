module f77_lapack_lansf
    use iso_fortran_env
    implicit none

!> Generic old style interface for LANSF.
!> Supports s, d.
!> See also: [[mfi_lansf]], [[slansf]], [[dlansf]].
interface f77_lansf
!> Original interface for SLANSF
!> See also: [[mfi_lansf]], [[lansf]].
!> SLANSF computes a norm of a symmetric (or Hermitian) matrix in RFP format.
pure function slansf(norm, transr, uplo, n, a, work)
    import :: REAL32
    real(REAL32) :: slansf
    character, intent(in) :: norm, transr, uplo
    integer, intent(in) :: n
    real(REAL32), intent(in) :: a(*)
    real(REAL32), intent(in) :: work(*)
end function
!> Original interface for DLANSF
!> See also: [[mfi_lansf]], [[lansf]].
!> DLANSF computes a norm of a symmetric (or Hermitian) matrix in RFP format.
pure function dlansf(norm, transr, uplo, n, a, work)
    import :: REAL64
    real(REAL64) :: dlansf
    character, intent(in) :: norm, transr, uplo
    integer, intent(in) :: n
    real(REAL64), intent(in) :: a(*)
    real(REAL64), intent(in) :: work(*)
end function
end interface
end module

