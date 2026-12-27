module f77_lapack_lanhp
    use iso_fortran_env
    implicit none

!> Generic old style interface for LANHP.
!> Supports c, z.
!> See also: [[mfi_lanhp]], [[clanhp]], [[zlanhp]].
interface f77_lanhp
!> Original interface for CLANHP
!> See also: [[mfi_lanhp]], [[lanhp]].
!> CLANHP computes a norm of a symmetric (or Hermitian) packed matrix.
pure function clanhp(norm, uplo, n, ap, work)
    import :: REAL32
    real(REAL32) :: clanhp
    character, intent(in) :: norm, uplo
    integer, intent(in) :: n
    complex(REAL32), intent(in) :: ap(*)
    real(REAL32), intent(in) :: work(*)
end function
!> Original interface for ZLANHP
!> See also: [[mfi_lanhp]], [[lanhp]].
!> ZLANHP computes a norm of a symmetric (or Hermitian) packed matrix.
pure function zlanhp(norm, uplo, n, ap, work)
    import :: REAL64
    real(REAL64) :: zlanhp
    character, intent(in) :: norm, uplo
    integer, intent(in) :: n
    complex(REAL64), intent(in) :: ap(*)
    real(REAL64), intent(in) :: work(*)
end function
end interface
end module

