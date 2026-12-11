module f77_lapack_ormtr
    use iso_fortran_env
    implicit none

!> Generic old style interface for ORMTR.
!> Supports s, d.
!> See also: [[mfi_ormtr]], [[sormtr]], [[dormtr]].
interface f77_ormtr
!> Original interface for SORMTR
!> See also: [[mfi_ormtr]], [[ormtr]].
!> SORMTR multiplies a matrix by the orthogonal/unitary Q from
!> the tridiagonal reduction ?sytrd/?hetrd.
pure subroutine sormtr(side, uplo, trans, m, n, a, lda, tau, c, ldc, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: side
    character, intent(in) :: uplo
    character, intent(in) :: trans
    real(REAL32), intent(in) :: a(lda,*)
    real(REAL32), intent(in) :: tau(*)
    real(REAL32), intent(inout) :: c(ldc,*)
    real(REAL32), intent(inout) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldc
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DORMTR
!> See also: [[mfi_ormtr]], [[ormtr]].
!> DORMTR multiplies a matrix by the orthogonal/unitary Q from
!> the tridiagonal reduction ?sytrd/?hetrd.
pure subroutine dormtr(side, uplo, trans, m, n, a, lda, tau, c, ldc, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: side
    character, intent(in) :: uplo
    character, intent(in) :: trans
    real(REAL64), intent(in) :: a(lda,*)
    real(REAL64), intent(in) :: tau(*)
    real(REAL64), intent(inout) :: c(ldc,*)
    real(REAL64), intent(inout) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldc
    integer, intent(in) :: lwork
end subroutine
end interface
end module

