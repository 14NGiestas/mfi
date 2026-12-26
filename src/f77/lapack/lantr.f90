module f77_lapack_lantr
    use iso_fortran_env
    implicit none

!> Generic old style interface for LANTR.
!> Supports s, d, c, z.
!> See also: [[mfi_lantr]], [[slantr]], [[dlantr]], [[clantr]], [[zlantr]].
interface f77_lantr
!> Original interface for SLANTR
!> See also: [[mfi_lantr]], [[lantr]].
!> SLANTR computes a norm of a trapezoidal or triangular matrix.
pure function slantr(norm, uplo, diag, m, n, a, lda, work)
    import :: REAL32
    real(REAL32) :: slantr
    character, intent(in) :: norm, uplo, diag
    integer, intent(in) :: m, n, lda
    real(REAL32), intent(in) :: a(lda,*)
    real(REAL32), intent(in) :: work(*)
end function
!> Original interface for DLANTR
!> See also: [[mfi_lantr]], [[lantr]].
!> DLANTR computes a norm of a trapezoidal or triangular matrix.
pure function dlantr(norm, uplo, diag, m, n, a, lda, work)
    import :: REAL64
    real(REAL64) :: dlantr
    character, intent(in) :: norm, uplo, diag
    integer, intent(in) :: m, n, lda
    real(REAL64), intent(in) :: a(lda,*)
    real(REAL64), intent(in) :: work(*)
end function
!> Original interface for CLANTR
!> See also: [[mfi_lantr]], [[lantr]].
!> CLANTR computes a norm of a trapezoidal or triangular matrix.
pure function clantr(norm, uplo, diag, m, n, a, lda, work)
    import :: REAL32
    real(REAL32) :: clantr
    character, intent(in) :: norm, uplo, diag
    integer, intent(in) :: m, n, lda
    complex(REAL32), intent(in) :: a(lda,*)
    real(REAL32), intent(in) :: work(*)
end function
!> Original interface for ZLANTR
!> See also: [[mfi_lantr]], [[lantr]].
!> ZLANTR computes a norm of a trapezoidal or triangular matrix.
pure function zlantr(norm, uplo, diag, m, n, a, lda, work)
    import :: REAL64
    real(REAL64) :: zlantr
    character, intent(in) :: norm, uplo, diag
    integer, intent(in) :: m, n, lda
    complex(REAL64), intent(in) :: a(lda,*)
    real(REAL64), intent(in) :: work(*)
end function
end interface
end module

