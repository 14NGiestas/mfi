module f77_lapack_lanhb
    use iso_fortran_env
    implicit none

!> Generic old style interface for LANHB.
!> Supports c, z.
!> See also: [[mfi_lanhb]], [[clanhb]], [[zlanhb]].
interface f77_lanhb
!> Original interface for CLANHB
!> See also: [[mfi_lanhb]], [[lanhb]].
!> CLANHB computes a norm of a symmetric (or Hermitian) band matrix.
pure function clanhb(norm, uplo, n, k, ab, ldab, work)
    import :: REAL32
    real(REAL32) :: clanhb
    character, intent(in) :: norm, uplo
    integer, intent(in) :: n, k, ldab
    complex(REAL32), intent(in) :: ab(ldab,*)
    real(REAL32), intent(in) :: work(*)
end function
!> Original interface for ZLANHB
!> See also: [[mfi_lanhb]], [[lanhb]].
!> ZLANHB computes a norm of a symmetric (or Hermitian) band matrix.
pure function zlanhb(norm, uplo, n, k, ab, ldab, work)
    import :: REAL64
    real(REAL64) :: zlanhb
    character, intent(in) :: norm, uplo
    integer, intent(in) :: n, k, ldab
    complex(REAL64), intent(in) :: ab(ldab,*)
    real(REAL64), intent(in) :: work(*)
end function
end interface
end module

