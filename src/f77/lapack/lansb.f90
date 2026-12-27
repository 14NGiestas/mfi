module f77_lapack_lansb
    use iso_fortran_env
    implicit none

!> Generic old style interface for LANSB.
!> Supports s, d, c, z.
!> See also: [[mfi_lansb]], [[slansb]], [[dlansb]], [[clansb]], [[zlansb]].
interface f77_lansb
!> Original interface for SLANSB
!> See also: [[mfi_lansb]], [[lansb]].
!> SLANSB computes a norm of a symmetric (or Hermitian) band matrix.
pure function slansb(norm, uplo, n, k, ab, ldab, work)
    import :: REAL32
    real(REAL32) :: slansb
    character, intent(in) :: norm, uplo
    integer, intent(in) :: n, k, ldab
    real(REAL32), intent(in) :: ab(ldab,*)
    real(REAL32), intent(in) :: work(*)
end function
!> Original interface for DLANSB
!> See also: [[mfi_lansb]], [[lansb]].
!> DLANSB computes a norm of a symmetric (or Hermitian) band matrix.
pure function dlansb(norm, uplo, n, k, ab, ldab, work)
    import :: REAL64
    real(REAL64) :: dlansb
    character, intent(in) :: norm, uplo
    integer, intent(in) :: n, k, ldab
    real(REAL64), intent(in) :: ab(ldab,*)
    real(REAL64), intent(in) :: work(*)
end function
!> Original interface for CLANSB
!> See also: [[mfi_lansb]], [[lansb]].
!> CLANSB computes a norm of a symmetric (or Hermitian) band matrix.
pure function clansb(norm, uplo, n, k, ab, ldab, work)
    import :: REAL32
    real(REAL32) :: clansb
    character, intent(in) :: norm, uplo
    integer, intent(in) :: n, k, ldab
    complex(REAL32), intent(in) :: ab(ldab,*)
    real(REAL32), intent(in) :: work(*)
end function
!> Original interface for ZLANSB
!> See also: [[mfi_lansb]], [[lansb]].
!> ZLANSB computes a norm of a symmetric (or Hermitian) band matrix.
pure function zlansb(norm, uplo, n, k, ab, ldab, work)
    import :: REAL64
    real(REAL64) :: zlansb
    character, intent(in) :: norm, uplo
    integer, intent(in) :: n, k, ldab
    complex(REAL64), intent(in) :: ab(ldab,*)
    real(REAL64), intent(in) :: work(*)
end function
end interface
end module

