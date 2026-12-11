module f77_lapack_orgtr
    use iso_fortran_env
    implicit none

!> Generic old style interface for ORGTR.
!> Supports s, d.
!> See also: [[mfi_orgtr]], [[sorgtr]], [[dorgtr]].
interface f77_orgtr
!> Original interface for SORGTR
!> See also: [[mfi_orgtr]], [[orgtr]].
!> SORGTR generates the orthogonal/unitary matrix Q from the
!> tridiagonal reduction ?sytrd/?hetrd.
pure subroutine sorgtr(uplo, n, a, lda, tau, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(in) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DORGTR
!> See also: [[mfi_orgtr]], [[orgtr]].
!> DORGTR generates the orthogonal/unitary matrix Q from the
!> tridiagonal reduction ?sytrd/?hetrd.
pure subroutine dorgtr(uplo, n, a, lda, tau, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(in) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
end interface
end module

