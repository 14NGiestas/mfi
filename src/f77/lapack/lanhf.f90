module f77_lapack_lanhf
    use iso_fortran_env
    implicit none

!> Generic old style interface for LANHF.
!> Supports c, z.
!> See also: [[mfi_lanhf]], [[clanhf]], [[zlanhf]].
interface f77_lanhf
!> Original interface for CLANHF
!> See also: [[mfi_lanhf]], [[lanhf]].
!> CLANHF computes a norm of a symmetric (or Hermitian) matrix in RFP format.
pure function clanhf(norm, transr, uplo, n, a, work)
    import :: REAL32
    real(REAL32) :: clanhf
    character, intent(in) :: norm, transr, uplo
    integer, intent(in) :: n
    complex(REAL32), intent(in) :: a(*)
    real(REAL32), intent(in) :: work(*)
end function
!> Original interface for ZLANHF
!> See also: [[mfi_lanhf]], [[lanhf]].
!> ZLANHF computes a norm of a symmetric (or Hermitian) matrix in RFP format.
pure function zlanhf(norm, transr, uplo, n, a, work)
    import :: REAL64
    real(REAL64) :: zlanhf
    character, intent(in) :: norm, transr, uplo
    integer, intent(in) :: n
    complex(REAL64), intent(in) :: a(*)
    real(REAL64), intent(in) :: work(*)
end function
end interface
end module

